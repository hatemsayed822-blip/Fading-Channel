function p = ber_theory(chan, K_dB, L, EbN0_dB)
% Coherent BPSK/QPSK (per-bit) BER. gamma = average Eb/N0 per branch.
g = 10.^(EbN0_dB/10);
p = zeros(size(g));
switch chan
    case 'awgn'
        p = 0.5*erfc(sqrt(g));
    otherwise
        if strcmp(chan,'rayleigh'), K = 0; else, K = 10^(K_dB/10); end
        for i = 1:numel(g)
            f = @(th) ( (1+K)*sin(th).^2 ./ ((1+K)*sin(th).^2 + g(i)) ...
                .* exp(-K*g(i) ./ ((1+K)*sin(th).^2 + g(i))) ).^L;
            p(i) = integral(f, 0, pi/2)/pi;
        end
end
end