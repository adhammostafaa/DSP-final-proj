function [H, f] = my_freqz(b, a, num_points, Fs)
    % calculates the H(f) of a filter
    % inputs: b, a = filter coeff, num_points = number of freq steps, Fs =
    % sampling rate
    % outputs: H = freq response, f = freq vector

    f = linspace(0, Fs/2, num_points); % create freqs from 0 to Fs/2
    w = 2 * pi * f / Fs; % convert hz to angular freq
    H = zeros(1, num_points); % reserve space for complex freq response

    M = length(b); % number of numerator coeff
    P = length(a); % number of denominator coeff

    % evalute H(F) at every freq point
    for i = 1:num_points
        num = 0; % start numerator sum at 0
        for k = 1:M
            num = num + b(k) * exp(-1j * w(i) * (k - 1));
        end
        den = 0; % start denominator sum at 0
        for m = 1:P
            den = den + a(m) * exp(-1j * w(i) * (m-1));
        end
        H(i) = num / den;
    end
end
