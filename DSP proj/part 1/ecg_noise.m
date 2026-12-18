clear;
clc;

data = readtable('ecg_record100_360hz.csv');
t = data.time_sec(:);
x_clean = data.MLII_mV(:);
x_clean = x_clean - mean(x_clean);

Fs = 360;
Fn = Fs / 2;
N_sig = length(x_clean);

rng(42);

noise_bw = 0.25 * sin(2*pi*0.20*t) + 0.15 * sin(2*pi*0.35*t);

noise_50hz = 0.20 * sin(2*pi*50*t);

[b_emg1, a_emg1] = butter(4, [105 155]/Fn);
emg_hf = filter(b_emg1, a_emg1, randn(N_sig, 1));
emg_hf = 0.12 * (emg_hf / std(emg_hf));

[b_emg2, a_emg2] = butter(4, [25 150]/Fn);
emg_wb = filter(b_emg2, a_emg2, randn(N_sig, 1));
emg_wb = 0.03 * (emg_wb / std(emg_wb));

noise_emg = emg_hf + emg_wb;

noise_total = noise_bw + noise_50hz + noise_emg;
x_noisy = x_clean + noise_total;

snr_in = 10 * log10(sum(x_clean.^2) / sum((x_noisy - x_clean).^2));
disp('Input SNR (dB):');
disp(snr_in);

win_len = 1024;
noverlap = 512;
nfft = 1024;
step = win_len - noverlap;
win = hamming(win_len);
U = sum(win.^2);
num_seg = floor((N_sig - noverlap) / step);
half_idx = nfft/2 + 1;
f_psd = (0:half_idx-1)' * (Fs / nfft);

P_clean_acc = zeros(nfft, 1);
P_noisy_acc = zeros(nfft, 1);
for k = 0:(num_seg - 1)
    seg_c = x_clean(k*step + 1 : k*step + win_len) .* win;
    seg_n = x_noisy(k*step + 1 : k*step + win_len) .* win;
    P_clean_acc = P_clean_acc + (abs(fft(seg_c, nfft)).^2) / (Fs * U);
    P_noisy_acc = P_noisy_acc + (abs(fft(seg_n, nfft)).^2) / (Fs * U);
end

Pxx_clean = P_clean_acc(1:half_idx) / num_seg;
Pxx_clean(2:end-1) = 2 * Pxx_clean(2:end-1);

Pxx_noisy = P_noisy_acc(1:half_idx) / num_seg;
Pxx_noisy(2:end-1) = 2 * Pxx_noisy(2:end-1);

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

for k = 0:(num_frames - 1)
    idx_start = k*step_stft + 1;
    frame = x_noisy(idx_start : idx_start + w_stft - 1) .* win_stft;
    X_k = fft(frame, nfft_stft);
    S_noisy(:, k+1) = X_k(1:half_stft);
    t_stft(k+1) = (idx_start + w_stft/2 - 1) / Fs;
end

figure;
subplot(3,2,1);
plot(t, x_clean, 'b'); grid;
title('Clean ECG Reference (MLII)');
xlabel('Time (s)'); ylabel('Amplitude (mV)'); xlim([0 20]);

subplot(3,2,2);
plot(t, x_noisy, 'r'); grid;
title('Noisy ECG (BW + 50 Hz + EMG)');
xlabel('Time (s)'); ylabel('Amplitude (mV)'); xlim([0 20]);

subplot(3,2,3);
plot(t, x_clean, 'b'); hold on;
plot(t, x_noisy, 'r'); grid;
title('Zoomed Time Domain (5 s - 9 s)');
xlabel('Time (s)'); ylabel('Amplitude (mV)'); xlim([5 9]);
legend('Clean ECG', 'Noisy ECG');

subplot(3,2,4);
plot(f_psd, 10*log10(Pxx_clean + eps), 'b'); hold on;
plot(f_psd, 10*log10(Pxx_noisy + eps), 'r'); grid;
title('Welch Power Spectral Density');
xlabel('Frequency (Hz)'); ylabel('PSD (dB/Hz)'); xlim([0 180]);
legend('Clean ECG', 'Noisy ECG');

subplot(3,2,[5 6]);
imagesc(t_stft, f_stft, 10*log10(abs(S_noisy).^2 + eps));
axis xy; colorbar; colormap jet;
title('Spectrogram (STFT) of Noisy ECG');
xlabel('Time (s)'); ylabel('Frequency (Hz)'); ylim([0 180]);

save('ecg_noisy_data.mat', 't', 'Fs', 'Fn', 'N_sig', ...
     'x_clean', 'x_noisy', 'noise_bw', 'noise_50hz', 'noise_emg', 'noise_total');