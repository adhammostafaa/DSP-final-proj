clear;
clc;

load('ecg_noisy_data.mat');
load('ecg_filters.mat');

y_fir_causal = filter(b_fir_lp, a_fir_lp, filter(b_fir_bs, a_fir_bs, filter(b_fir_hp, a_fir_hp, x_noisy)));
y_fir_aligned = [y_fir_causal(fir_delay+1:end); zeros(fir_delay, 1)];

y_but_causal = filter(b_but_lp, a_but_lp, filter(b_but_bs, a_but_bs, filter(b_but_hp, a_but_hp, x_noisy)));

y_tmp = filter(b_but_hp, a_but_hp, x_noisy);
y_tmp = flipud(filter(b_but_hp, a_but_hp, flipud(y_tmp)));
y_tmp = filter(b_but_bs, a_but_bs, y_tmp);
y_tmp = flipud(filter(b_but_bs, a_but_bs, flipud(y_tmp)));
y_tmp = filter(b_but_lp, a_but_lp, y_tmp);
y_but_zp = flipud(filter(b_but_lp, a_but_lp, flipud(y_tmp)));

y_ch1_causal = filter(b_ch1_lp, a_ch1_lp, filter(b_ch1_bs, a_ch1_bs, filter(b_ch1_hp, a_ch1_hp, x_noisy)));

y_tmp = filter(b_ch1_hp, a_ch1_hp, x_noisy);
y_tmp = flipud(filter(b_ch1_hp, a_ch1_hp, flipud(y_tmp)));
y_tmp = filter(b_ch1_bs, a_ch1_bs, y_tmp);
y_tmp = flipud(filter(b_ch1_bs, a_ch1_bs, flipud(y_tmp)));
y_tmp = filter(b_ch1_lp, a_ch1_lp, y_tmp);
y_ch1_zp = flipud(filter(b_ch1_lp, a_ch1_lp, flipud(y_tmp)));

margin = max(2*Fs, fir_delay + 50);
idx = (margin + 1) : (N_sig - margin);
ref = x_clean(idx);

snr_in         = 10 * log10(sum(ref.^2) / sum((x_noisy(idx) - ref).^2));
snr_fir        = 10 * log10(sum(ref.^2) / sum((y_fir_aligned(idx) - ref).^2));
snr_but_causal = 10 * log10(sum(ref.^2) / sum((y_but_causal(idx) - ref).^2));
snr_but_zp     = 10 * log10(sum(ref.^2) / sum((y_but_zp(idx) - ref).^2));
snr_ch1_causal = 10 * log10(sum(ref.^2) / sum((y_ch1_causal(idx) - ref).^2));
snr_ch1_zp     = 10 * log10(sum(ref.^2) / sum((y_ch1_zp(idx) - ref).^2));

disp('Input SNR (dB):'); disp(snr_in);
disp('FIR Hamming SNR & Improvement (dB):'); disp([snr_fir, snr_fir - snr_in]);
disp('Butterworth Causal SNR & Improvement (dB):'); disp([snr_but_causal, snr_but_causal - snr_in]);
disp('Butterworth Zero-Phase SNR & Improvement (dB):'); disp([snr_but_zp, snr_but_zp - snr_in]);
disp('Chebyshev-I Causal SNR & Improvement (dB):'); disp([snr_ch1_causal, snr_ch1_causal - snr_in]);
disp('Chebyshev-I Zero-Phase SNR & Improvement (dB):'); disp([snr_ch1_zp, snr_ch1_zp - snr_in]);

figure;
subplot(4,1,1);
plot(t, x_noisy, 'r'); hold on; plot(t, x_clean, 'k--'); grid;
title('Noisy ECG vs Clean Reference');
ylabel('mV'); xlim([5 9]); legend('Noisy', 'Clean');

subplot(4,1,2);
plot(t, y_fir_aligned, 'b'); hold on; plot(t, x_clean, 'k--'); grid;
title('FIR Hamming Filtered (Delay-Compensated)');
ylabel('mV'); xlim([5 9]); legend('FIR', 'Clean');

subplot(4,1,3);
plot(t, y_but_zp, 'g'); hold on;
plot(t, y_but_causal, 'm:');
plot(t, x_clean, 'k--'); grid;
title('IIR Butterworth Filtered');
ylabel('mV'); xlim([5 9]); legend('Zero-Phase', 'Causal', 'Clean');

subplot(4,1,4);
plot(t, y_ch1_zp, 'r'); hold on; plot(t, x_clean, 'k--'); grid;
title('IIR Chebyshev-I Filtered (Zero-Phase)');
xlabel('Time (s)'); ylabel('mV'); xlim([5 9]); legend('Chebyshev-I', 'Clean');

win_len = 1024;
noverlap = 512;
nfft = 1024;
step = win_len - noverlap;
win = hamming(win_len);
U = sum(win.^2);
L_ss = length(idx);
num_seg = floor((L_ss - noverlap) / step);
half_idx = nfft/2 + 1;
f_psd = (0:half_idx-1)' * (Fs / nfft);

x_n_ss   = x_noisy(idx);
x_fir_ss = y_fir_aligned(idx);
x_but_ss = y_but_zp(idx);
x_ch1_ss = y_ch1_zp(idx);

P_n = zeros(nfft, 1);
P_fir = zeros(nfft, 1);
P_but = zeros(nfft, 1);
P_ch1 = zeros(nfft, 1);

for k = 0:(num_seg - 1)
    s1 = k*step + 1;
    s2 = k*step + win_len;
    P_n   = P_n   + (abs(fft(x_n_ss(s1:s2)   .* win, nfft)).^2) / (Fs * U);
    P_fir = P_fir + (abs(fft(x_fir_ss(s1:s2) .* win, nfft)).^2) / (Fs * U);
    P_but = P_but + (abs(fft(x_but_ss(s1:s2) .* win, nfft)).^2) / (Fs * U);
    P_ch1 = P_ch1 + (abs(fft(x_ch1_ss(s1:s2) .* win, nfft)).^2) / (Fs * U);
end

Pxx_n   = P_n(1:half_idx)   / num_seg; Pxx_n(2:end-1)   = 2 * Pxx_n(2:end-1);
Pxx_fir = P_fir(1:half_idx) / num_seg; Pxx_fir(2:end-1) = 2 * Pxx_fir(2:end-1);
Pxx_but = P_but(1:half_idx) / num_seg; Pxx_but(2:end-1) = 2 * Pxx_but(2:end-1);
Pxx_ch1 = P_ch1(1:half_idx) / num_seg; Pxx_ch1(2:end-1) = 2 * Pxx_ch1(2:end-1);

figure;
plot(f_psd, 10*log10(Pxx_n   + eps), 'r'); hold on;
plot(f_psd, 10*log10(Pxx_fir + eps), 'b');
plot(f_psd, 10*log10(Pxx_but + eps), 'g');
plot(f_psd, 10*log10(Pxx_ch1 + eps), 'k--');
grid; xlim([0 180]); ylim([-110 0]);
title('Welch Power Spectral Density: Before vs After Filtering');
xlabel('Frequency (Hz)'); ylabel('PSD (dB/Hz)');
legend('Noisy ECG', 'FIR Hamming', 'IIR Butterworth', 'IIR Chebyshev-I');

w_stft = 256;
ov_stft = 192;
nfft_stft = 512;
step_stft = w_stft - ov_stft;
win_stft = hamming(w_stft);
num_frames = floor((N_sig - ov_stft) / step_stft);
half_stft = nfft_stft/2 + 1;
f_stft = (0:half_stft-1)' * (Fs / nfft_stft);
t_stft = zeros(1, num_frames);

S_noisy = zeros(half_stft, num_frames);
S_fir   = zeros(half_stft, num_frames);
S_but   = zeros(half_stft, num_frames);

for k = 0:(num_frames - 1)
    idx_start = k*step_stft + 1;
    idx_end   = idx_start + w_stft - 1;
    
    X1 = fft(x_noisy(idx_start:idx_end)       .* win_stft, nfft_stft);
    X2 = fft(y_fir_aligned(idx_start:idx_end) .* win_stft, nfft_stft);
    X3 = fft(y_but_zp(idx_start:idx_end)      .* win_stft, nfft_stft);
    
    S_noisy(:, k+1) = X1(1:half_stft);
    S_fir(:, k+1)   = X2(1:half_stft);
    S_but(:, k+1)   = X3(1:half_stft);
    t_stft(k+1)     = (idx_start + w_stft/2 - 1) / Fs;
end

figure;
subplot(3,1,1);
imagesc(t_stft, f_stft, 10*log10(abs(S_noisy).^2 + eps));
axis xy; colorbar; colormap jet; caxis([-80 10]);
title('Spectrogram: Noisy ECG (Before Filtering)');
ylabel('Freq (Hz)'); ylim([0 180]);

subplot(3,1,2);
imagesc(t_stft, f_stft, 10*log10(abs(S_fir).^2 + eps));
axis xy; colorbar; colormap jet; caxis([-80 10]);
title('Spectrogram: After FIR Hamming Cascade');
ylabel('Freq (Hz)'); ylim([0 180]);

subplot(3,1,3);
imagesc(t_stft, f_stft, 10*log10(abs(S_but).^2 + eps));
axis xy; colorbar; colormap jet; caxis([-80 10]);
title('Spectrogram: After IIR Butterworth Cascade (Zero-Phase)');
xlabel('Time (s)'); ylabel('Freq (Hz)'); ylim([0 180]);

save('ecg_filtered_results.mat', 't', 'Fs', 'x_clean', 'x_noisy', ...
     'y_fir_causal', 'y_fir_aligned', 'y_but_causal', 'y_but_zp', ...
     'y_ch1_causal', 'y_ch1_zp');