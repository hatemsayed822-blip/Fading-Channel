function ber = ber_link(mod, chan, K_dB, L, EbN0_dB, nsym, fc, v)
% Monte-Carlo BER with coherent detection and L-branch MRC.
% Channel samples come from our emulator, spaced 1/fm apart (nearly
% uncorrelated = ideal interleaving). Each block uses new random paths.
N    = 64;
bps  = 1 + strcmp(mod,'QPSK');             % bits per symbol
M    = 2e4;                                % symbols per block
nblk = ceil(nsym/M);
fm   = v/3.6*fc/3e8;
fs   = fm;                                 % sample spacing = 1/fm
T    = M/fs;
nS   = numel(EbN0_dB);
N0   = 1./(bps*10.^(EbN0_dB/10));          % Es = 1  ->  Es/N0 = bps*Eb/N0
err  = zeros(1,nS);

for b = 1:nblk
    bits = randi([0 1], M, bps);
    if bps == 1
        s = 1 - 2*bits;
    else
        s = ((1-2*bits(:,1)) + 1j*(1-2*bits(:,2)))/sqrt(2);
    end

    H = ones(M, L);                        % AWGN: h = 1
    if ~strcmp(chan,'awgn')
        for l = 1:L
            if strcmp(chan,'rayleigh')
                H(:,l) = rayleigh_sos(fc, v, fs, T, N);
            else
                H(:,l) = rician_sos(fc, v, fs, T, N, K_dB);
            end
        end
    end

    for i = 1:nS
        n = sqrt(N0(i)/2)*(randn(M,L) + 1j*randn(M,L));
        z = sum(conj(H).*(H.*s + n), 2);                 % MRC combiner
        err(i) = err(i) + sum((real(z) < 0) ~= (bits(:,1) == 1));
        if bps == 2
            err(i) = err(i) + sum((imag(z) < 0) ~= (bits(:,2) == 1));
        end
    end
end
ber = err/(nblk*M*bps);
end