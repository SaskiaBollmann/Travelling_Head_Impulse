#!/usr/bin/env python3
"""Offline reconstruction of the MGH "NoiseSensitivityMap" coil-QA SNR maps.

Re-implements the SNR-map branch of the Siemens ICE program IceMGHCoilArrayReconUtil
(J. Polimeni / T. Witzel) for a twix ``meas.dat`` acquired with the NoiseSensitivityMap
sequence:

    NoiseBandwidthCalculateFunctor   -> noise "bandwidth" (filter roll-off) factor
    NoiseStatisticsCalculateFunctor  -> channel noise covariance matrix
    OptimalSNRMapCalculateFunctor    -> optimal (Roemer) and root-sum-of-squares SNR maps,
                                        Constantinides magnitude-bias correction,
                                        difference and ratio maps

Two modes:

  scanner    (default) reproduce the online recon, including two known flaws:
             * the noise statistics are normalised by the *protocol* noise-line count
               (sWipMemBlock.alFree[2], typically 384) instead of the number of noise lines
               actually acquired (= number of PE lines, typically 256);
             * the Constantinides bias correction (defined for SNR in units of the per-real-
               component noise std) is applied to SNR expressed in units of the complex
               noise std.
  corrected  fix both of the above (SNR in units of the complex noise std, i.e. the
             Roemer/Kellman definition).

Usage:
    python rfnoisemap.py meas.dat -o outdir [--mode scanner|corrected]
"""

import argparse
import json
import os
import sys

import mpmath
import nibabel as nib
import numpy as np
import twixtools

SCANNER_SNR_RATIO_THRESH = 10.0   # OptimalSNRMapCalculateFunctor: ratio only where rss SNR > 10
SCANNER_BIAS_GRID_POINTS = 100    # OptimalSNRMapCalculateFunctor: Nevaluations


# -----------------------------------------------------------------------------
# raw data

def read_meas(path):
    """Read a NoiseSensitivityMap twix file; return noise lines, k-space and header info."""
    scans = twixtools.read_twix(path, parse_pmu=False, keep_syncdata=False, verbose=False)
    scan = scans[-1]  # the imaging measurement; earlier entries are adjustment scans
    hdr = scan['hdr']
    yaps = hdr['MeasYaps']

    n_col = int(hdr['Meas']['iNoOfFourierColumns'])
    n_lin = int(hdr['Meas']['iNoOfFourierLines'])
    n_cha = int(hdr['Meas']['iMaxNoOfRxChannels'])
    os_factor = float(hdr['Meas'].get('flReadoutOSFactor', 1.0))
    n_slc = int(yaps['sSliceArray']['lSize'])
    alfree = yaps.get('sWipMemBlock', {}).get('alFree', [])
    protocol_noise_lines = alfree[2] if len(alfree) > 2 and isinstance(alfree[2], (int, float)) else None

    if n_slc != 1:
        sys.exit(f"error: {n_slc} slices found; only single-slice NoiseSensitivityMap data is supported")

    noise, image_lines = [], []
    centre_col = None
    for mdb in scan['mdb']:
        if mdb.is_flag_set('NOISEADJSCAN'):
            noise.append(mdb.data)
        elif mdb.is_image_scan():
            image_lines.append(mdb)
            centre_col = mdb.mdh.CenterCol

    if not noise:
        sys.exit("error: no NOISEADJSCAN lines found -- is this a NoiseSensitivityMap acquisition?")
    if not image_lines:
        sys.exit("error: no imaging lines found (noise-only mode acquisition?)")
    if centre_col != n_col // 2:
        sys.exit(f"error: asymmetric echo (k-space centre column {centre_col} of {n_col}) is not supported")

    noise = np.asarray(noise, dtype=np.complex128)  # [line, cha, col]

    # ICE sums the averages; OptimalSNRMapCalculateFunctor then divides the images by lAverages
    n_ave = int(yaps.get('lAverages', 1))
    kspace = np.zeros((n_cha, n_lin, n_col), dtype=np.complex128)
    filled = np.zeros(n_lin, dtype=int)
    for mdb in image_lines:
        kspace[:, mdb.cLin, :] += mdb.data
        filled[mdb.cLin] += 1
    if np.any(filled == 0):
        sys.exit(f"error: {np.sum(filled == 0)} of {n_lin} phase-encode lines missing "
                 "(partial Fourier / acceleration is not supported)")
    kspace /= n_ave

    info = dict(
        n_col=n_col, n_lin=n_lin, n_cha=n_cha, n_ave=n_ave, os_factor=os_factor,
        n_noise_lines_acquired=noise.shape[0], n_noise_lines_protocol=protocol_noise_lines,
        coil_elements=[c.get('sCoilElementID', {}).get('tElement', '')
                       for c in yaps['sCoilSelectMeas']['aRxCoilSelectData'][0]['asList']],
        slice=yaps['sSliceArray']['asSlice'][0],
        protocol=yaps.get('tProtocolName', ''),
    )
    return noise, kspace, info


# -----------------------------------------------------------------------------
# noise statistics

def noise_bandwidth(noise):
    """NoiseBandwidthCalculateFunctor: mean of the channel-averaged noise power spectrum,
    normalised to its value at the k-space centre column (DC)."""
    n_col = noise.shape[2]
    spectrum = np.fft.fftshift(np.fft.fft(noise, axis=2), axes=2)
    power = np.sum(np.abs(spectrum) ** 2, axis=0).mean(axis=0)  # accumulate lines, average channels
    power /= power[n_col // 2]
    return float(power.mean())


def noise_covariance(noise, n_samples):
    """NoiseStatisticsCalculateFunctor: complex noise covariance [cha x cha].

    ``n_samples`` is the normaliser; the scanner uses (protocol noise lines) x (columns)
    regardless of how many noise lines were actually acquired."""
    n_cha = noise.shape[1]
    x = noise.transpose(1, 0, 2).reshape(n_cha, -1)
    mean = x.sum(axis=1) / n_samples
    corr = x @ x.conj().T
    return (corr - np.outer(mean, mean.conj()) * n_samples) / n_samples


# -----------------------------------------------------------------------------
# images and SNR

def reconstruct_channels(kspace, os_factor):
    """Per-channel complex images (unnormalised DFT, readout oversampling removed).
    ICE's ROFT/PEFT filters and FFT channel scaling are disabled by the configurator."""
    n_col = kspace.shape[2]
    n_keep = int(round(n_col / os_factor))
    lo = (n_col - n_keep) // 2
    img = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(kspace, axes=2), axis=2), axes=2)
    img = img[:, :, lo:lo + n_keep]
    return np.fft.fftshift(np.fft.fft(np.fft.ifftshift(img, axes=1), axis=1), axes=1)


def snr_maps(img, psi):
    """Roemer optimal SNR = sqrt(c^H Psi^-1 c); rss SNR = c^H c / sqrt(c^H Psi c)."""
    n_cha = img.shape[0]
    c = img.reshape(n_cha, -1)
    psi_inv = np.linalg.inv(psi)
    opt = np.sqrt(np.abs(np.einsum('ip,ij,jp->p', c.conj(), psi_inv, c, optimize=True)))
    rss = np.sum(np.abs(c) ** 2, axis=0) / np.sqrt(np.abs(np.einsum('ip,ij,jp->p', c.conj(), psi, c, optimize=True)))
    return opt.reshape(img.shape[1:]), rss.reshape(img.shape[1:])


def constantinides_mean(a_true, n_cha):
    """Mean magnitude of an n_cha-channel combination with true SNR a_true, in units of the
    per-real-component noise std (Constantinides et al. 1997, eq. 2)."""
    log_alpha = np.sum(np.log(np.arange(1, 2 * n_cha, 2))) - (n_cha - 1) * np.log(2) \
        - float(mpmath.loggamma(n_cha))
    hyp = np.array([float(mpmath.hyp1f1(-0.5, n_cha, -0.5 * a * a)) for a in a_true])
    return np.exp(log_alpha) * np.sqrt(np.pi / 2) * hyp


def bias_correct_scanner(snr, n_cha):
    """magnitudeNoiseBiasCorrect() as implemented on the scanner: a 100-point lookup over
    [0, min(max SNR, n_cha)); pixels at/above the last grid point are left uncorrected."""
    snr_max = min(float(snr.max()), 1.0 * n_cha)
    a_true = snr_max / SCANNER_BIAS_GRID_POINTS * np.arange(SCANNER_BIAS_GRID_POINTS)
    m_meas = constantinides_mean(a_true, n_cha)
    bias = np.interp(snr, m_meas, m_meas - a_true)
    bias = np.where(snr <= m_meas[0], snr, bias)
    bias = np.where(snr >= m_meas[-1], 0.0, bias)
    return snr - bias, bias


def bias_correct_exact(snr, n_cha):
    """Invert the Constantinides mean relation over the full SNR range.

    ``snr`` is in units of the complex noise std; the relation is defined for the per-real-
    component std, which is smaller by sqrt(2)."""
    snr_pc = np.sqrt(2) * snr
    a_max = float(snr_pc.max()) * 1.01 + 1.0
    a_true = np.linspace(0.0, a_max, 4000)
    m_meas = constantinides_mean(a_true, n_cha)
    corrected_pc = np.where(snr_pc <= m_meas[0], 0.0, np.interp(snr_pc, m_meas, a_true))
    corrected = corrected_pc / np.sqrt(2)
    return corrected, snr - corrected


def derived_maps(opt, rss):
    """Difference (opt - rss)/opt and ratio opt/rss as on the scanner."""
    diff = np.where(opt == 0, 0.0, (opt - rss) / np.where(opt == 0, 1.0, opt))
    ratio = np.where(rss > SCANNER_SNR_RATIO_THRESH, opt / np.where(rss > SCANNER_SNR_RATIO_THRESH, rss, 1.0), 1.0)
    return diff, ratio


# -----------------------------------------------------------------------------
# geometry

def to_scanner_orientation(a):
    """[PE line, RO column] -> voxel grid of the scanner's DICOM/dcm2niix images
    (validated pixel-exact against the online recon output)."""
    return np.roll(a.T[::-1, ::-1], 1, axis=0)


def slice_affine(slc, n_ro, n_pe):
    """NIfTI (RAS) affine for arrays from to_scanner_orientation(), built from the Siemens
    slice normal and in-plane rotation (matches dcm2niix output of the online images)."""
    vec = lambda d: np.array([d.get('dSag', 0.0), d.get('dCor', 0.0), d.get('dTra', 0.0)], dtype=float)
    normal = vec(slc.get('sNormal', {}))
    centre = vec(slc.get('sPosition', {}))
    theta = float(slc.get('dInPlaneRot', 0.0))

    a = np.abs(normal)
    if a[2] >= a[1] and a[2] >= a[0]:    # transversal
        phase = np.array([0.0, normal[2], -normal[1]]) / np.hypot(normal[1], normal[2])
    elif a[1] >= a[0]:                   # coronal
        phase = np.array([normal[1], -normal[0], 0.0]) / np.hypot(normal[0], normal[1])
    else:                                # sagittal
        phase = np.array([-normal[1], normal[0], 0.0]) / np.hypot(normal[0], normal[1])
    read = np.cross(phase, normal)
    col_dir = np.cos(theta) * phase + np.sin(theta) * read    # DICOM column direction (LPS)
    row_dir = -np.sin(theta) * phase + np.cos(theta) * read   # DICOM row direction (LPS)

    dx = slc['dReadoutFOV'] / n_ro
    dy = slc['dPhaseFOV'] / n_pe
    ipp = centre - row_dir * dx * n_ro / 2 - col_dir * dy * n_pe / 2

    aff = np.eye(4)
    aff[:3, 0] = row_dir * dx
    aff[:3, 1] = -col_dir * dy
    aff[:3, 2] = normal * slc['dThickness']
    aff[:3, 3] = ipp + col_dir * dy * (n_pe - 1)
    aff[:2, :] *= -1  # LPS -> RAS
    return aff


# -----------------------------------------------------------------------------
# output

def save_nifti(path, a, affine, description):
    im = nib.Nifti1Image(a[:, :, None].astype(np.float32), affine)
    im.header['descrip'] = description[:79].encode()
    im.header.set_xyzt_units('mm')
    im.set_qform(affine, code=1)
    im.set_sform(affine, code=1)
    nib.save(im, path)


def save_qc_png(path, maps, cov, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    vmax = max(maps['SNR_optimal'].max(), maps['SNR_rss'].max()) * 0.8  # scanner windows at 80% of max
    std = np.sqrt(np.real(np.diag(cov)))
    coef = np.abs(cov) / np.outer(std, std)
    panels = [
        ('SNR_optimal', dict(cmap='inferno', vmin=0, vmax=vmax), 'optimal SNR'),
        ('SNR_rss', dict(cmap='inferno', vmin=0, vmax=vmax), 'root-sum-of-squares SNR'),
        ('SNR_ratio', dict(cmap='viridis', vmin=1, vmax=max(1.01, np.percentile(maps['SNR_ratio'], 99.5))), 'opt / rss'),
    ]
    fig, axes = plt.subplots(1, 4, figsize=(20, 5))
    for ax, (key, kw, label) in zip(axes, panels):
        m = maps[key]
        im = ax.imshow(m.T, origin='lower', **kw)
        ax.set_title(f'{label}\nmean {m.mean():.2f}, max {m.max():.2f}')
        ax.axis('off')
        fig.colorbar(im, ax=ax, fraction=0.046)
    off = coef[~np.eye(len(coef), dtype=bool)]
    im = axes[3].imshow(coef, cmap='viridis', vmin=0, vmax=max(0.3, off.max()))
    axes[3].set_title(f'noise correlation |coef|\nmean off-diag {off.mean():.3f}, max {off.max():.3f}')
    axes[3].set_xlabel('channel')
    axes[3].set_ylabel('channel')
    fig.colorbar(im, ax=axes[3], fraction=0.046)
    fig.suptitle(title)
    fig.tight_layout()
    fig.savefig(path, dpi=100)
    plt.close(fig)


# -----------------------------------------------------------------------------

def run(meas_path, out_dir, mode='scanner', prefix=None):
    noise, kspace, info = read_meas(meas_path)
    n_cha, n_col, n_lin = info['n_cha'], info['n_col'], info['n_lin']
    n_acq = info['n_noise_lines_acquired']
    n_prot = info['n_noise_lines_protocol']

    if mode == 'scanner':
        if n_prot is None:
            sys.exit("error: protocol noise-line count (sWipMemBlock.alFree[2]) missing; use --mode corrected")
        noise_lines_used = n_prot
    else:
        noise_lines_used = n_acq
    if n_prot is not None and n_prot != n_acq:
        print(f"note: {n_acq} noise lines acquired but protocol says {n_prot}; "
              f"{mode} mode normalises by {noise_lines_used}", file=sys.stderr)

    bandwidth = noise_bandwidth(noise)
    cov_kspace = noise_covariance(noise, noise_lines_used * n_col) / bandwidth
    # k-space -> image-space noise: unnormalised FFT sums n_col*n_lin samples per pixel
    psi = cov_kspace * (n_col * n_lin / info['n_ave'])

    img = reconstruct_channels(kspace, info['os_factor'])
    opt_raw, rss_raw = snr_maps(img, psi)

    correct = bias_correct_scanner if mode == 'scanner' else bias_correct_exact
    opt, bias_opt = correct(opt_raw, n_cha)
    rss, bias_rss = correct(rss_raw, n_cha)
    diff, ratio = derived_maps(opt, rss)

    maps = {
        'SNR_optimal': opt, 'SNR_rss': rss, 'SNR_difference': diff, 'SNR_ratio': ratio,
        'bias_optimal': bias_opt, 'bias_rss': bias_rss,
    }
    descriptions = {
        'SNR_optimal': 'opt SNR (Roemer), bias corrected',
        'SNR_rss': 'rss SNR, bias corrected',
        'SNR_difference': '(opt - rss)/opt',
        'SNR_ratio': f'opt/rss (1 where rss SNR <= {SCANNER_SNR_RATIO_THRESH:g})',
        'bias_optimal': 'magnitude bias subtracted from opt SNR',
        'bias_rss': 'magnitude bias subtracted from rss SNR',
    }

    os.makedirs(out_dir, exist_ok=True)
    prefix = prefix or os.path.splitext(os.path.basename(meas_path))[0]
    n_ro, n_pe = img.shape[2], img.shape[1]
    affine = slice_affine(info['slice'], n_ro, n_pe)
    oriented = {k: to_scanner_orientation(v) for k, v in maps.items()}
    for key, a in oriented.items():
        save_nifti(os.path.join(out_dir, f'{prefix}_{key}.nii.gz'), a, affine, f'{mode}: {descriptions[key]}')

    np.save(os.path.join(out_dir, f'{prefix}_noise_covariance.npy'), cov_kspace)
    save_qc_png(os.path.join(out_dir, f'{prefix}_QC.png'), oriented, cov_kspace,
                f'{os.path.basename(meas_path)}  [{mode} mode, {n_cha} channels]')

    std = np.sqrt(np.real(np.diag(cov_kspace)))
    coef = np.abs(cov_kspace) / np.outer(std, std)
    summary = {
        'input': os.path.abspath(meas_path),
        'mode': mode,
        'protocol': info['protocol'],
        'n_channels': n_cha,
        'coil_elements': info['coil_elements'],
        'matrix_readout_x_phase': [n_ro, n_pe],
        'averages': info['n_ave'],
        'noise_lines_acquired': n_acq,
        'noise_lines_protocol': n_prot,
        'noise_lines_used_for_normalisation': noise_lines_used,
        'noise_bandwidth_factor': bandwidth,
        'noise_correlation_mean_offdiag': float(coef[~np.eye(n_cha, dtype=bool)].mean()),
        'noise_correlation_max_offdiag': float(coef[~np.eye(n_cha, dtype=bool)].max()),
        # same definitions as the scanner's ImageComment "[avg=..., max=...]" (mean over full FOV)
        'SNR_optimal_mean': float(opt.mean()), 'SNR_optimal_max': float(opt.max()),
        'SNR_rss_mean': float(rss.mean()), 'SNR_rss_max': float(rss.max()),
        'SNR_ratio_mean': float(ratio.mean()),
    }
    with open(os.path.join(out_dir, f'{prefix}_summary.json'), 'w') as f:
        json.dump(summary, f, indent=2)
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('meas', help='twix meas.dat from the NoiseSensitivityMap sequence')
    p.add_argument('-o', '--out', default='rfnoisemap_out', help='output directory')
    p.add_argument('--mode', choices=['scanner', 'corrected'], default='scanner',
                   help='scanner: reproduce online recon (default); corrected: fix noise '
                        'normalisation and bias-correction units')
    p.add_argument('--prefix', help='output file prefix (default: input file name)')
    args = p.parse_args()

    s = run(args.meas, args.out, args.mode, args.prefix)
    print(f"[{s['mode']}] optimal SNR: mean {s['SNR_optimal_mean']:.2f}, max {s['SNR_optimal_max']:.2f} | "
          f"rss SNR: mean {s['SNR_rss_mean']:.2f}, max {s['SNR_rss_max']:.2f} | "
          f"noise bandwidth {s['noise_bandwidth_factor']:.3f} | "
          f"mean noise correlation {s['noise_correlation_mean_offdiag']:.3f}")
    print(f"outputs written to {os.path.abspath(args.out)}")


if __name__ == '__main__':
    main()
