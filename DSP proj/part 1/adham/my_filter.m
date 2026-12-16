function y = my_filter(b, a, x)
    % applies FIR or IIR to a signal
    % calculates each output sample y(n) as a weighted sum of current/past
    % inputs (b) minus a weighted sum of past outputs (a)
    % inputs: b = input weights, a = feedback weights (1 for FIR), x =
    % input signal
    % output: y = filtered signal

    b = b / a(1); % normalize b so a(1) is 1
    a = a / a(1); % normalize a " " " "

    N = length(x); % number of sample in the input
    M = length(b); % number of input coeff
    P = length(a); % number of feedback coeff
    y = zeros(size(x)); % empty output vector

    % loop through every signal sample
    for n = 1:N
        acc = 0; % total for current output y(n)
        % add weighted current and past inputs 
        % multiplies each b(k) by the matching input sample (b * x)
        for k = 1:M
            if (n - k + 1) >= 1 % make sure not to look before sample 1
                acc = acc + b(k) * x(n-k +1);
            end
        end
    
        % subtract weighted past outputs (a * y)
        % start at j = 2 because a(1) already = 1
        for j = 2:P
            if (n-j+1) >= 1
                acc = acc - a(j) * y(n - j + 1);
            end
        end
        y(n) = acc; % store finished output sample
    end
end
    