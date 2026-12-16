clear; clc; close all;
addpath('..'); % allow MATLAB to see shared files in parent 'part 1' folder

Fs = 360; % sampling freq
data = readmatrix('ecg_record100_360hz.csv'); % read csv into a matrix
t = data(:, 1); % column 1, time
ecg_clean = data(:, 2); % column 2, heartbeat voltage (mv)
N = length(ecg_clean); % number of samples

rng(42); % random seed

baseline_wander = 0.3 * sin(2 * pi * 0.25 * t); % 0.25hz from breathing
powerline_noise = 0.15 * sin(2 * pi * 50 * t); % 50hz from electric hum
emg_noise = 0.06 * randn(N, 1); % high freq random muscle noise
ecg_noisy = ecg_clean + baseline_wander + powerline_noise + emg_noise;

save('../ecg_dataset.mat', 'Fs', 't', 'ecg_clean', 'ecg_noisy');
figure('name', 'clean vs noisy ecg');

subplot(2, 1, 1);
plot(t, ecg_clean, 'b');
xlim([0,10]);
title('clean ecg signal');
xlabel('time (s)');
ylabel('amplitude (mv)');
grid on;

subplot(2, 1, 2);
plot(t, ecg_noisy, 'r');
xlim([0 10]);
title('noisy ecg signal');
xlabel('time (s)');
ylabel('amplitude (mv)');
grid on;