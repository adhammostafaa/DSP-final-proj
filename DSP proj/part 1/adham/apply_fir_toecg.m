% apply the 3 FIR filters to the noisy ECG
clear; clc; close all;
addpath('..'); % allow MATLAB to see shared files in parent 'part 1' folder

load('ecg_dataset.mat'); % load Fs, t, ecg_clean, ecg_noisy
load('fir_filters.mat'); % load b_lp, b_notch, b_hp

% pass the noisy ECG through all 3 filters
sig1    = my_filter(b_hp,    1, ecg_noisy); % remove slow baseline wander
sig2    = my_filter(b_notch, 1, sig1); % remove 50 Hz electrical hum
ecg_fir = my_filter(b_lp,    1, sig2); % reduce >100 Hz muscle noise

% compensate for the exact fir group delay (840 samples = 2.33 s) so heartbeats align
delay = (length(b_hp)-1)/2 + (length(b_notch)-1)/2 + (length(b_lp)-1)/2;
ecg_fir_aligned = [ecg_fir(delay+1 : end); zeros(delay, 1)];

% save filtered ecg for spectral validation and for SNR comparison
save('../ecg_fir_result.mat', 'ecg_fir', 'ecg_fir_aligned', 'delay');

% plot before vs after
figure('Name', 'ECG Before vs After FIR Filtering');

subplot(2, 1, 1);
plot(t, ecg_noisy, 'r');
xlim([3 13]); grid on;
title('Noisy ECG (Before Filtering)');
xlabel('Time (s)'); ylabel('Amplitude (mV)');

subplot(2, 1, 2);
plot(t, ecg_fir_aligned, 'b');
xlim([3 13]); grid on;
title('Denoised ECG (After FIR High-Pass + 50 Hz Notch + Low-Pass)');
xlabel('Time (s)'); ylabel('Amplitude (mV)');