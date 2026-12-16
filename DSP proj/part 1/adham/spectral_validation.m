% spectral validation
clear; clc; close all;
addpath('..'); % allow MATLAB to see shared files in parent 'part 1' folder

load('ecg_dataset.mat');
load('ecg_fir_result.mat');

% use only the steady state middle portion
valid_idx = (delay + 1) : (length(ecg_noisy) - delay);
x_noisy   = ecg_noisy(valid_idx);
x_clean   = ecg_fir_aligned(valid_idx);
N_valid   = length(x_noisy);


% power spectral density (welch method)
% splits signal into overlapping 2 second hamming segments, runs my_dft
% and averages the power across all segments for a smooth spectrum

L_w    = 720; % segment length = 2 seconds
step_w = L_w / 2; % 50% overlap (360 samples)
w_welch = (0.54 - 0.46 * cos(2 * pi * (0:L_w-1) / (L_w - 1)))'; % hamming window
U_w    = sum(w_welch .^ 2); % window power normalization factor

num_segs = floor((N_valid - L_w) / step_w) + 1;
half_w   = L_w / 2 + 1; % one sided spectrum: 0 Hz to Fs/2 (180 Hz)
f_welch  = (0:(half_w - 1)) * (Fs / L_w);

psd_noisy = zeros(half_w, 1);
psd_fir   = zeros(half_w, 1);

for s = 1:num_segs
    i1 = (s - 1) * step_w + 1;
    i2 = i1 + L_w - 1;

    % calc DFT of windowed noisy and filtered segments
    Xn = my_dft(x_noisy(i1:i2) .* w_welch);
    Xf = my_dft(x_clean(i1:i2) .* w_welch);

    % one sided power spectral density for this segment
    Pn = (abs(Xn(1:half_w)).^2) / (Fs * U_w);
    Pf = (abs(Xf(1:half_w)).^2) / (Fs * U_w);
    Pn(2:end-1) = 2 * Pn(2:end-1);
    Pf(2:end-1) = 2 * Pf(2:end-1);

    psd_noisy = psd_noisy + Pn;
    psd_fir   = psd_fir   + Pf;
end

% average over all segments and convert to db
psd_noisy_dB = 10 * log10((psd_noisy / num_segs) + 1e-12);
psd_fir_dB   = 10 * log10((psd_fir   / num_segs) + 1e-12);

% plots
figure('Name', 'Welch Power Spectral Density (Before vs After FIR)');
plot(f_welch, psd_noisy_dB, 'r', 'LineWidth', 1.2); hold on;
plot(f_welch, psd_fir_dB,   'b', 'LineWidth', 1.2); hold off;
grid on;
title('Power Spectral Density (Welch Method) - Before vs. After FIR Filtering');
xlabel('Frequency (Hz)');
ylabel('Power/Frequency (dB/Hz)');
legend('Noisy ECG (Before)', 'FIR Denoised ECG (After)');
xlim([0 180]);

% spectogram / stft
% slides a short 256 sample window across time to see how frequencies
% change over time horizontal bright line at 50 Hz disappears

L_stft = 256; % window length
step_stft = 128; % 50% overlap
w_stft = (0.54 - 0.46 * cos(2 * pi * (0:L_stft-1) / (L_stft - 1)))';

num_frames = floor((N_valid - L_stft) / step_stft) + 1;
half_stft = L_stft / 2 + 1;
f_stft = (0:(half_stft - 1)) * (Fs / L_stft);
t_stft = ((0:(num_frames - 1)) * step_stft + L_stft/2) / Fs;

S_noisy = zeros(half_stft, num_frames);
S_fir   = zeros(half_stft, num_frames);

for m = 1:num_frames
    i1 = (m - 1) * step_stft + 1;
    i2 = i1 + L_stft - 1;

    Xn = my_dft(x_noisy(i1:i2) .* w_stft);
    Xf = my_dft(x_clean(i1:i2) .* w_stft);

    S_noisy(:, m) = 20 * log10(abs(Xn(1:half_stft)) + 1e-12);
    S_fir(:, m)   = 20 * log10(abs(Xf(1:half_stft)) + 1e-12);
end

% plots
c_max = max(S_noisy(:));
c_lim = [c_max - 70, c_max];

figure('Name', 'Spectrogram (STFT) - Before vs After FIR');

subplot(2, 1, 1);
imagesc(t_stft, f_stft, S_noisy);
axis xy; colorbar; clim(c_lim);
title('Spectrogram (STFT) - Noisy ECG (Before Filtering)');
xlabel('Time (s)'); ylabel('Frequency (Hz)');

subplot(2, 1, 2);
imagesc(t_stft, f_stft, S_fir);
axis xy; colorbar; clim(c_lim);
title('Spectrogram (STFT) - FIR Denoised ECG (After Filtering)');
xlabel('Time (s)'); ylabel('Frequency (Hz)');