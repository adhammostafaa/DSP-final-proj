clear; clc; close all;
addpath('..'); % allow MATLAB to see shared files in parent 'part 1' folder
load ('ecg_dataset.mat');

fc_lp = 100; % cutoff freq
N_lp = 80; % filter order
n_lp = 0:N_lp; % sample indices 0 to 80
m_lp = n_lp - (N_lp / 2); % shifted index centered at 0 (-40 to 40)

fn_lp = fc_lp / Fs; % normalized fc (0 to 0.5)

% ideal lp impulse response
h_lp = sin(2 * pi * fn_lp * m_lp) ./ (pi * m_lp);
h_lp(m_lp == 0) = 2 * fn_lp;

% apply hamming window
w_lp = 0.54 - 0.46 * cos(2 * pi * n_lp / N_lp);
b_lp = h_lp .* w_lp; % multiply ideal response by hamming window
b_lp = b_lp / sum(b_lp); % normalize so 0 Hz (dc) gain equals 1

% plot
analyze_filter(b_lp, 1, Fs, 'FIR lp (100 hz)');

% fir notch (bandstop) filter (removes 50 Hz powerline hum)

fc1_notch = 48; % lower cutoff frequency
fc2_notch = 52; % upper cutoff frequency
N_notch   = 600; % even filter order
n_notch   = 0:N_notch;
m_notch   = n_notch - (N_notch / 2);

fn1 = fc1_notch / Fs; % normalized lower cutoff
fn2 = fc2_notch / Fs; % normalized upper cutoff

% ideal bandstop impulse response
h_notch = -(sin(2 * pi * fn2 * m_notch) - sin(2 * pi * fn1 * m_notch)) ./ (pi * m_notch);
h_notch(m_notch == 0) = 1 - 2 * (fn2 - fn1);   % exact center value at m = 0

% apply hamming window
w_notch = 0.54 - 0.46 * cos(2 * pi * n_notch / N_notch);
b_notch = h_notch .* w_notch;
b_notch = b_notch / sum(b_notch); % normalize so 0 Hz (passband) gain = 1

% plots
analyze_filter(b_notch, 1, Fs, 'FIR 50 hz notch');


% FIR high pass filter (removes < 0.5 Hz baseline wander)

fc_hp = 0.7; % cutoff frequency so 0.25 Hz drift is reduced
N_hp  = 1000; % even filter order (high order needed for low freq)
n_hp  = 0:N_hp;
m_hp  = n_hp - (N_hp / 2);

fn_hp = fc_hp / Fs; % normalized cutoff frequency

% ideal high pass impulse response:
h_hp = -sin(2 * pi * fn_hp * m_hp) ./ (pi * m_hp);
h_hp(m_hp == 0) = 1 - 2 * fn_hp; % exact center value at m = 0

% apply hamming window
w_hp = 0.54 - 0.46 * cos(2 * pi * n_hp / N_hp);
b_hp = h_hp .* w_hp;

% plots
analyze_filter(b_hp, 1, Fs, 'FIR high pass (Baseline Removal)');

% save the 3 FIR filters so we can apply them to the ECG
save('fir_filters.mat', 'b_lp', 'b_notch', 'b_hp');