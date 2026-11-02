
% jonathan polimeni <jonp@baleada>
% 2026-09-13


addpath(genpath('/home/users/sasbo/code/mrir_toolbox'));

data_dir = '/oak/stanford/groups/polimeni/saskia/data/THS_2026/orig/260602_THS_ses03';

% orig position
% meas_image = read_meas_dat(fullfile(data_dir, 'raw_data', 'meas_MID00321_FID26281_gre_FA10_acpc.dat'));
% meas_noise = read_meas_dat(fullfile(data_dir, 'raw_data', 'meas_MID00324_FID26284_gre_FA0_acpc.dat'));
% UP position
meas_image = read_meas_dat(fullfile(data_dir, 'raw_data', 'meas_MID00329_FID26289_gre_FA10_plus20mm.dat'));
meas_noise = read_meas_dat(fullfile(data_dir, 'raw_data', 'meas_MID00332_FID26292_gre_FA0_up.dat'));

img = mrir_conventional_2d(mean(meas_image.data, mrir_DIM_AVE));
rss = mrir_array_combine_rss(img);

figure('name', meas_image.file); imagesc(rss); title('rss'); axis image; colormap(gray); cax = caxis; caxis([0, 0.9*cax(end)]);


% confirm that noise acquisition is really noise
noise = mrir_array_combine_rss(mrir_conventional_2d(mean(meas_noise.data, mrir_DIM_AVE)));

figure('name', meas_noise.file); imagesc(noise); title('rss'); axis image; colormap(gray); cax = caxis; caxis([0, 0.9*cax(end)]);



noisecof = mrir_array_stats_matrix(meas_noise.data, 'cof');
noisecov = mrir_array_stats_matrix(meas_noise.data, 'cov');

figure('name', meas_image.file); imagesc(abs(noisecof)); title('cof'); set(gca, 'XTick', 8:8:64, 'YTick', 8:8:64); axis image; caxis([0,1]); colorbar;

figure('name', meas_image.file); imagesc(abs(noisecov)); title('cov'); set(gca, 'XTick', 8:8:64, 'YTick', 8:8:64); axis image; colorbar;

% assume that, since image is PD weighted, uncombined images are a decent approximation of coil sensitivities
sens = img;

snr_opt = mrir_array_SNR_opt(sens, noisecov);
snr_rss = mrir_array_SNR_rss(sens, noisecov);


figure('name', meas_image.file);
subplot(1,2,1);
imagesc(snr_opt); title('snr opt'); axis image; caxis([0, 8]); colorbar;
subplot(1,2,2);
imagesc(snr_rss); title('snr rss'); axis image; caxis([0, 8]); colorbar;


fields = fieldnames(meas_image.prot);

for ind = 1:length(fields),
    if ( ~isequal(getfield(meas_image.prot, fields{ind}), getfield(meas_noise.prot, fields{ind}) )),
    fprintf('non-matching field: %s\n', fields{ind});
    end;
end;
