#!/usr/bin/env python3
"""SNR maps from two separate scans: one with RF (signal) and one with RF off (noise only).

Same computation as rfnoisemap.py --mode corrected, except that the channel noise covariance
comes from every readout of a separate no-RF scan (e.g. gre_FA0) instead of the noise lines
of the NoiseSensitivityMap sequence. Both scans must share matrix, bandwidth and coil setup.

Reported noise-model checks (in <prefix>_summary.json):
  noise_check_FA0_images      measured noise variance of the no-RF *images* / predicted
  noise_check_signal_averages variance of (average_i - average_j) of the signal scan in the
                              image background / predicted; tests whether the separate noise
                              scan represents the noise present during the signal scan
Both should be close to 1.

Usage:
    python rfnoisemap_twoscan.py signal.dat noise.dat -o outdir
Requires rfnoisemap.py in the same directory.
"""

import argparse
import json
import os
import sys

import numpy as np
import twixtools

import rfnoisemap as rnm


def read_scan(path):
    """All image readouts of a single-slice 2D Cartesian scan, per average."""
    scan = twixtools.read_twix(path, parse_pmu=False, keep_syncdata=False, verbose=False)[-1]
    hdr = scan['hdr']
    yaps = hdr['MeasYaps']
    n_col = int(hdr['Meas']['iNoOfFourierColumns'])
    n_lin = int(hdr['Meas']['iNoOfFourierLines'])
    n_cha = int(hdr['Meas']['iMaxNoOfRxChannels'])
    n_ave = int(yaps.get('lAverages', 1))

    if int(yaps['sSliceArray']['lSize']) != 1:
        sys.exit(f"error: {path}: only single-slice scans are supported")

    kspace = np.zeros((n_ave, n_cha, n_lin, n_col), dtype=np.complex64)
    filled = np.zeros((n_ave, n_lin), dtype=int)
    for mdb in scan['mdb']:
        if not mdb.is_image_scan():
            continue
        if mdb.cPar != 0 or mdb.cSlc != 0 or mdb.cEco != 0 or mdb.cRep != 0:
            sys.exit(f"error: {path}: multiple partitions/slices/echoes/repetitions are not supported")
        if mdb.mdh.CenterCol != n_col // 2:
            sys.exit(f"error: {path}: asymmetric echo is not supported")
        kspace[mdb.cAve, :, mdb.cLin, :] = mdb.data
        filled[mdb.cAve, mdb.cLin] += 1
    if np.any(filled != 1):
        sys.exit(f"error: {path}: incomplete or duplicated k-space lines "
                 "(partial Fourier / acceleration is not supported)")

    info = dict(
        path=os.path.abspath(path), protocol=yaps.get('tProtocolName', ''),
        n_col=n_col, n_lin=n_lin, n_cha=n_cha, n_ave=n_ave,
        os_factor=float(hdr['Meas'].get('flReadoutOSFactor', 1.0)),
        dwell_ns=yaps.get('sRXSPEC', {}).get('alDwellTime', [None])[0],
        coil_elements=[c.get('sCoilElementID', {}).get('tElement', '')
                       for c in yaps['sCoilSelectMeas']['aRxCoilSelectData'][0]['asList']],
        slice=yaps['sSliceArray']['asSlice'][0],
    )
    return kspace, info


def check_compatible(sig, noi):
    for key in ['n_col', 'n_lin', 'n_cha', 'os_factor', 'dwell_ns', 'coil_elements']:
        if sig[key] != noi[key]:
            sys.exit(f"error: scans differ in {key}: signal={sig[key]!r}, noise={noi[key]!r}")
    if sig['slice'] != noi['slice']:
        print("warning: slice geometry differs between the scans; using the signal scan's", file=sys.stderr)


def noise_statistics(kspace_noise):
    """Complex channel covariance and noise-bandwidth factor from every readout of the
    no-RF scan, accumulated in double precision one average at a time."""
    n_ave, n_cha, n_lin, n_col = kspace_noise.shape
    total = np.zeros(n_cha, dtype=np.complex128)
    outer = np.zeros((n_cha, n_cha), dtype=np.complex128)
    power = np.zeros(n_col)
    for ave in range(n_ave):
        x = kspace_noise[ave].astype(np.complex128)              # [cha, lin, col]
        flat = x.reshape(n_cha, -1)
        total += flat.sum(axis=1)
        outer += flat @ flat.conj().T
        spectrum = np.fft.fftshift(np.fft.fft(x, axis=2), axes=2)
        power += np.sum(np.abs(spectrum) ** 2, axis=(0, 1))
    n = n_ave * n_lin * n_col
    mean = total / n
    cov = (outer - np.outer(mean, mean.conj()) * n) / (n - 1)
    power /= power[n_col // 2]
    return cov, float(power.mean()), n


def background_mask(rss, frac=0.05, margin=8):
    """Low-intensity pixels away from the image edge (readout filter roll-off)."""
    mask = rss < frac * np.percentile(rss, 99)
    edge = np.zeros_like(mask)
    edge[margin:-margin, margin:-margin] = True
    return mask & edge


def run(signal_path, noise_path, out_dir, prefix=None):
    ks_sig, sig = read_scan(signal_path)
    ks_noi, noi = read_scan(noise_path)
    check_compatible(sig, noi)
    n_cha, n_col, n_lin, n_ave = sig['n_cha'], sig['n_col'], sig['n_lin'], sig['n_ave']

    cov_kspace, bandwidth, n_noise_samples = noise_statistics(ks_noi)
    cov_kspace /= bandwidth
    # image-space noise of the averaged signal image (unnormalised FFT over n_col*n_lin samples)
    psi = cov_kspace * (n_col * n_lin / n_ave)

    img_aves = np.stack([rnm.reconstruct_channels(ks_sig[a].astype(np.complex128), sig['os_factor'])
                         for a in range(n_ave)])           # [ave, cha, pe, ro]
    img = img_aves.mean(axis=0)
    opt_raw, rss_raw = rnm.snr_maps(img, psi)
    opt, bias_opt = rnm.bias_correct_exact(opt_raw, n_cha)
    rss, bias_rss = rnm.bias_correct_exact(rss_raw, n_cha)
    diff, ratio = rnm.derived_maps(opt, rss)

    # --- noise-model checks ------------------------------------------------------------
    psi_single = cov_kspace * (n_col * n_lin)               # one average
    pred_var = np.real(np.diag(psi_single))
    noise_imgs = np.stack([rnm.reconstruct_channels(ks_noi[a].astype(np.complex128), noi['os_factor'])
                           for a in range(noi['n_ave'])])
    n_ro = noise_imgs.shape[-1]
    centre = slice(n_ro // 8, n_ro - n_ro // 8)            # avoid readout filter roll-off at FOV edges
    meas_var_noise = np.mean(np.abs(noise_imgs[..., centre]) ** 2, axis=(0, 2, 3))
    check_noise_scan = meas_var_noise / pred_var

    check_averages = None
    if n_ave >= 2:
        bg = background_mask(np.sqrt(np.sum(np.abs(img) ** 2, axis=0)))
        diffs = [img_aves[i] - img_aves[j] for i in range(n_ave) for j in range(i + 1, n_ave)]
        meas_var_diff = np.mean([np.mean(np.abs(d[:, bg]) ** 2, axis=1) for d in diffs], axis=0) / 2
        check_averages = meas_var_diff / pred_var

    # --- output -------------------------------------------------------------------------
    maps = {
        'SNR_optimal': opt, 'SNR_rss': rss, 'SNR_difference': diff, 'SNR_ratio': ratio,
        'bias_optimal': bias_opt, 'bias_rss': bias_rss,
    }
    os.makedirs(out_dir, exist_ok=True)
    prefix = prefix or os.path.splitext(os.path.basename(signal_path))[0]
    affine = rnm.slice_affine(sig['slice'], img.shape[2], img.shape[1])
    oriented = {k: rnm.to_scanner_orientation(v) for k, v in maps.items()}
    for key, a in oriented.items():
        rnm.save_nifti(os.path.join(out_dir, f'{prefix}_{key}.nii.gz'), a, affine, f'two-scan: {key}')
    np.save(os.path.join(out_dir, f'{prefix}_noise_covariance.npy'), cov_kspace)
    rnm.save_qc_png(os.path.join(out_dir, f'{prefix}_QC.png'), oriented, cov_kspace,
                    f'signal {os.path.basename(signal_path)} | noise {os.path.basename(noise_path)}  '
                    f'[{n_cha} channels, {n_ave} averages]')

    std = np.sqrt(np.real(np.diag(cov_kspace)))
    coef = np.abs(cov_kspace) / np.outer(std, std)
    offdiag = coef[~np.eye(n_cha, dtype=bool)]
    stats = lambda r: None if r is None else {
        'median': float(np.median(r)), 'min': float(np.min(r)), 'max': float(np.max(r))}
    summary = {
        'signal_scan': sig['path'], 'signal_protocol': sig['protocol'],
        'noise_scan': noi['path'], 'noise_protocol': noi['protocol'],
        'n_channels': n_cha,
        'matrix_readout_x_phase': [img.shape[2], img.shape[1]],
        'signal_averages': n_ave,
        'noise_samples_per_channel': n_noise_samples,
        'noise_bandwidth_factor': bandwidth,
        'noise_correlation_mean_offdiag': float(offdiag.mean()),
        'noise_correlation_max_offdiag': float(offdiag.max()),
        'noise_check_FA0_images': stats(check_noise_scan),
        'noise_check_signal_averages': stats(check_averages),
        'SNR_optimal_mean': float(opt.mean()), 'SNR_optimal_max': float(opt.max()),
        'SNR_rss_mean': float(rss.mean()), 'SNR_rss_max': float(rss.max()),
        'SNR_ratio_mean': float(ratio.mean()),
        'units': 'SNR relative to the complex noise std of the averaged image',
    }
    with open(os.path.join(out_dir, f'{prefix}_summary.json'), 'w') as f:
        json.dump(summary, f, indent=2)
    return summary


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('signal', help='twix meas.dat acquired with RF on (e.g. gre_FA10)')
    p.add_argument('noise', help='twix meas.dat of the same protocol with RF off (e.g. gre_FA0)')
    p.add_argument('-o', '--out', default='rfnoisemap_twoscan_out', help='output directory')
    p.add_argument('--prefix', help='output file prefix (default: signal file name)')
    args = p.parse_args()

    s = run(args.signal, args.noise, args.out, args.prefix)
    fmt = lambda c: 'n/a' if c is None else f"{c['median']:.3f} [{c['min']:.3f}-{c['max']:.3f}]"
    print(f"optimal SNR: mean {s['SNR_optimal_mean']:.2f}, max {s['SNR_optimal_max']:.2f} | "
          f"rss SNR: mean {s['SNR_rss_mean']:.2f}, max {s['SNR_rss_max']:.2f}")
    print(f"noise: {s['noise_samples_per_channel']} samples/channel, bandwidth factor "
          f"{s['noise_bandwidth_factor']:.3f}, mean correlation {s['noise_correlation_mean_offdiag']:.3f}")
    print(f"noise-model check (measured/predicted variance, median [min-max] over channels): "
          f"no-RF images {fmt(s['noise_check_FA0_images'])}, "
          f"signal-scan average differences {fmt(s['noise_check_signal_averages'])}")
    print(f"outputs written to {os.path.abspath(args.out)}")


if __name__ == '__main__':
    main()
