function analyze_filter(b, a, Fs, filter_name)
    % plots magnitude, phase, impulse, step and pole zero for any filter
    % inputs: b, a = filter coeff, Fs = sampling rate, filter_name = title
    % text

    % calc freq response
    [H, f] = my_freqz(b, a, 1024, Fs);
    mag_dB = 20 * log10(abs(H) + 1e-12); % convert magnitude to db
    phase_deg = angle(H) * (180 / pi); % convert phase to degrees

    % plot magnitude and phase
    figure('name', [filter_name ' - frequency response']);
    subplot(2, 1, 1);
    plot(f, mag_dB, 'b', 'LineWidth', 1.2);
    title([filter_name ' - magnitude response']);
    xlabel('frequency (hz)');
    ylabel('magnitude (db)');
    ylim([-100 10]);
    grid on;
    subplot(2, 1, 2);
    plot(f, phase_deg, 'r', 'LineWidth', 1.2);
    title([filter_name ' - phase response']);
    xlabel('frequency (hz)');
    ylabel('phase (degrees)');
    grid on;

    % calc impulse and step response
    L = max(length(b) + 20, 100); % number of samples to display
    n = 0:(L-1); % sample index axis
    impulse_in = [1, zeros(1, L-1)]; % delta
    step_in = ones(1, L); % unit step

    h = my_filter(b, a, impulse_in); % filter impulse response
    s = my_filter(b, a, step_in); % filter step response

    % plot impulse and step response
    figure('Name', [filter_name ' - time responses']);
    subplot(2, 1, 1);
    stem(n, h, 'b', 'filled', 'MarkerSize', 3);
    title([filter_name ' - impulse response']);
    xlabel('sample (n)');
    ylabel('amplitude');
    grid on;
    subplot(2, 1, 2);
    plot(n, s, 'g', 'LineWidth', 1.2);
    title([filter_name ' - step response']);
    xlabel('sample (n)');
    ylabel('amplitude');
    grid on;

    % unit circle diagram
    max_len = max(length(b), length(a));
    b_pad = [b(:).' , zeros(1, max_len - length(b))]; % match lengths by padding zeros
    a_pad = [a(:).' , zeros(1, max_len - length(a))];

    z = roots(b_pad); % zeros
    p = roots(a_pad); % poles
    theta = linspace(0, 2*pi, 300); % angles to draw unit circle

    figure('Name', [filter_name ' - unit circle plot']);
    plot(cos(theta), sin(theta), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1.2); hold on; % draw unit circle
    plot(real(z), imag(z), 'bo', 'MarkerSize', 7, 'LineWidth', 1.2); % zeros as blue
    plot(real(p), imag(p), 'rx', 'MarkerSize', 8, 'LineWidth', 1.2); % poles as red 'x'
    hold off;
    axis equal; grid on;
    title([filter_name ' - unit circle diagram']);
    xlabel('real part');
    ylabel('imaginary part');
    legend('unit circle', 'zeros (o)', 'poles (x)');
end