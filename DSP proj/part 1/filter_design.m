clear;
clc;

Fs = 360;
Fn = Fs / 2;

N_fir_hp = 1000;
N_fir_bs = 400;
N_fir_lp = 60;

b_fir_hp = fir1(N_fir_hp, 0.6/Fn, 'high', hamming(N_fir_hp + 1));
a_fir_hp = 1;

b_fir_bs = fir1(N_fir_bs, [48 52]/Fn, 'stop', hamming(N_fir_bs + 1));
a_fir_bs = 1;

b_fir_lp = fir1(N_fir_lp, 100/Fn, 'low', hamming(N_fir_lp + 1));
a_fir_lp = 1;

fir_delay = (N_fir_hp + N_fir_bs + N_fir_lp) / 2;

[H1, f] = freqz(b_fir_hp, a_fir_hp, 4096, Fs);
[H2, ~] = freqz(b_fir_bs, a_fir_bs, 4096, Fs);
[H3, ~] = freqz(b_fir_lp, a_fir_lp, 4096, Fs);
H_fir = H1 .* H2 .* H3;

mag_fir = 20 * log10(abs(H_fir) + eps);
phase_fir = unwrap(angle(H_fir)) * 180 / pi;

imp = [1 zeros(1, 1499)];
stp = ones(1, 1500);

h_fir = filter(b_fir_lp, a_fir_lp, filter(b_fir_bs, a_fir_bs, filter(b_fir_hp, a_fir_hp, imp)));
s_fir = filter(b_fir_lp, a_fir_lp, filter(b_fir_bs, a_fir_bs, filter(b_fir_hp, a_fir_hp, stp)));

figure;
subplot(2,2,1);
plot(f, mag_fir); grid;
title('FIR Hamming - Magnitude Response');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
xlim([0 180]); ylim([-90 5]);

subplot(2,2,2);
plot(f, phase_fir); grid;
title('FIR Hamming - Phase Response');
xlabel('Frequency (Hz)'); ylabel('Phase (Degrees)');
xlim([0 180]);

subplot(2,2,3);
plot(0:1499, h_fir); grid;
title('FIR Hamming - Impulse Response');
xlabel('n'); ylabel('h[n]');

subplot(2,2,4);
plot(0:1499, s_fir); grid;
title('FIR Hamming - Step Response');
xlabel('n'); ylabel('s[n]');

figure;
subplot(1,3,1); zplane(b_fir_hp, a_fir_hp); title('FIR HPF Pole-Zero');
subplot(1,3,2); zplane(b_fir_bs, a_fir_bs); title('FIR Notch Pole-Zero');
subplot(1,3,3); zplane(b_fir_lp, a_fir_lp); title('FIR LPF Pole-Zero');


[b_but_hp, a_but_hp] = butter(2, 0.5/Fn, 'high');
[b_but_bs, a_but_bs] = butter(2, [48 52]/Fn, 'stop');
[b_but_lp, a_but_lp] = butter(4, 100/Fn, 'low');

disp('Butterworth HPF poles:'); disp(abs(roots(a_but_hp)));
disp('Butterworth Notch poles:'); disp(abs(roots(a_but_bs)));
disp('Butterworth LPF poles:'); disp(abs(roots(a_but_lp)));

[H1, f] = freqz(b_but_hp, a_but_hp, 4096, Fs);
[H2, ~] = freqz(b_but_bs, a_but_bs, 4096, Fs);
[H3, ~] = freqz(b_but_lp, a_but_lp, 4096, Fs);
H_but = H1 .* H2 .* H3;

mag_but = 20 * log10(abs(H_but) + eps);
phase_but = unwrap(angle(H_but)) * 180 / pi;

h_but = filter(b_but_lp, a_but_lp, filter(b_but_bs, a_but_bs, filter(b_but_hp, a_but_hp, imp)));
s_but = filter(b_but_lp, a_but_lp, filter(b_but_bs, a_but_bs, filter(b_but_hp, a_but_hp, stp)));

figure;
subplot(2,2,1);
plot(f, mag_but); grid;
title('Butterworth - Magnitude Response');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
xlim([0 180]); ylim([-90 5]);

subplot(2,2,2);
plot(f, phase_but); grid;
title('Butterworth - Phase Response');
xlabel('Frequency (Hz)'); ylabel('Phase (Degrees)');
xlim([0 180]);

subplot(2,2,3);
plot(0:1499, h_but); grid;
title('Butterworth - Impulse Response');
xlabel('n'); ylabel('h[n]');

subplot(2,2,4);
plot(0:1499, s_but); grid;
title('Butterworth - Step Response');
xlabel('n'); ylabel('s[n]');

figure;
subplot(1,3,1); zplane(b_but_hp, a_but_hp); title('Butterworth HPF Pole-Zero');
subplot(1,3,2); zplane(b_but_bs, a_but_bs); title('Butterworth Notch Pole-Zero');
subplot(1,3,3); zplane(b_but_lp, a_but_lp); title('Butterworth LPF Pole-Zero');


Rp = 0.5;
[b_ch1_hp, a_ch1_hp] = cheby1(2, Rp, 0.5/Fn, 'high');
[b_ch1_bs, a_ch1_bs] = cheby1(2, Rp, [48 52]/Fn, 'stop');
[b_ch1_lp, a_ch1_lp] = cheby1(4, Rp, 100/Fn, 'low');

disp('Chebyshev-I HPF poles:'); disp(abs(roots(a_ch1_hp)));
disp('Chebyshev-I Notch poles:'); disp(abs(roots(a_ch1_bs)));
disp('Chebyshev-I LPF poles:'); disp(abs(roots(a_ch1_lp)));

[H1, f] = freqz(b_ch1_hp, a_ch1_hp, 4096, Fs);
[H2, ~] = freqz(b_ch1_bs, a_ch1_bs, 4096, Fs);
[H3, ~] = freqz(b_ch1_lp, a_ch1_lp, 4096, Fs);
H_ch1 = H1 .* H2 .* H3;

mag_ch1 = 20 * log10(abs(H_ch1) + eps);
phase_ch1 = unwrap(angle(H_ch1)) * 180 / pi;

h_ch1 = filter(b_ch1_lp, a_ch1_lp, filter(b_ch1_bs, a_ch1_bs, filter(b_ch1_hp, a_ch1_hp, imp)));
s_ch1 = filter(b_ch1_lp, a_ch1_lp, filter(b_ch1_bs, a_ch1_bs, filter(b_ch1_hp, a_ch1_hp, stp)));

figure;
subplot(2,2,1);
plot(f, mag_ch1); grid;
title('Chebyshev-I - Magnitude Response');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
xlim([0 180]); ylim([-90 5]);

subplot(2,2,2);
plot(f, phase_ch1); grid;
title('Chebyshev-I - Phase Response');
xlabel('Frequency (Hz)'); ylabel('Phase (Degrees)');
xlim([0 180]);

subplot(2,2,3);
plot(0:1499, h_ch1); grid;
title('Chebyshev-I - Impulse Response');
xlabel('n'); ylabel('h[n]');

subplot(2,2,4);
plot(0:1499, s_ch1); grid;
title('Chebyshev-I - Step Response');
xlabel('n'); ylabel('s[n]');

figure;
subplot(1,3,1); zplane(b_ch1_hp, a_ch1_hp); title('Chebyshev-I HPF Pole-Zero');
subplot(1,3,2); zplane(b_ch1_bs, a_ch1_bs); title('Chebyshev-I Notch Pole-Zero');
subplot(1,3,3); zplane(b_ch1_lp, a_ch1_lp); title('Chebyshev-I LPF Pole-Zero');


disp('=== Filter Coefficients ===');
disp('FIR Hamming Orders (HPF, Notch, LPF):'); disp([N_fir_hp, N_fir_bs, N_fir_lp]);
disp('FIR LPF first 10 taps:'); disp(b_fir_lp(1:10));
disp('Butterworth HPF b, a:'); disp(b_but_hp); disp(a_but_hp);
disp('Butterworth Notch b, a:'); disp(b_but_bs); disp(a_but_bs);
disp('Butterworth LPF b, a:'); disp(b_but_lp); disp(a_but_lp);
disp('Chebyshev-I HPF b, a:'); disp(b_ch1_hp); disp(a_ch1_hp);
disp('Chebyshev-I Notch b, a:'); disp(b_ch1_bs); disp(a_ch1_bs);
disp('Chebyshev-I LPF b, a:'); disp(b_ch1_lp); disp(a_ch1_lp);

[~, i_bw] = min(abs(f - 0.20));
[~, i_50] = min(abs(f - 50));
[~, i_lp] = min(abs(f - 120));
pb_idx = (f >= 2 & f <= 45) | (f >= 55 & f <= 90);

disp('=== Specification Compliance Check (dB) ===');
fprintf('FIR Hamming  | PB Ripple: %.2f dB | @0.2Hz: %.2f dB | @50Hz: %.2f dB | @120Hz: %.2f dB\n', ...
        max(mag_fir(pb_idx)) - min(mag_fir(pb_idx)), mag_fir(i_bw), mag_fir(i_50), mag_fir(i_lp));
fprintf('Butterworth  | PB Ripple: %.2f dB | @0.2Hz: %.2f dB | @50Hz: %.2f dB | @120Hz: %.2f dB\n', ...
        max(mag_but(pb_idx)) - min(mag_but(pb_idx)), mag_but(i_bw), mag_but(i_50), mag_but(i_lp));
fprintf('Chebyshev-I  | PB Ripple: %.2f dB | @0.2Hz: %.2f dB | @50Hz: %.2f dB | @120Hz: %.2f dB\n', ...
        max(mag_ch1(pb_idx)) - min(mag_ch1(pb_idx)), mag_ch1(i_bw), mag_ch1(i_50), mag_ch1(i_lp));

save('ecg_filters.mat', 'Fs', 'Fn', 'fir_delay', ...
     'b_fir_hp', 'a_fir_hp', 'b_fir_bs', 'a_fir_bs', 'b_fir_lp', 'a_fir_lp', ...
     'b_but_hp', 'a_but_hp', 'b_but_bs', 'a_but_bs', 'b_but_lp', 'a_but_lp', ...
     'b_ch1_hp', 'a_ch1_hp', 'b_ch1_bs', 'a_ch1_bs', 'b_ch1_lp', 'a_ch1_lp');