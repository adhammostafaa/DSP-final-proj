function X = my_dft(x)
% calculate the DFT
% input:  x = time domain signal segment
% output: X = complex frequency domain spectrum

    x = x(:); % force x to be a column vector
    L = length(x); % segment length
    n = 0:(L - 1); % time indices (row vector)
    k = (0:(L - 1))'; % frequency indices (column vector)

    W = exp(-1j * 2 * pi * (k * n) / L); % dft complex exponential matrix
    X = W * x; % exact DFT sum
end