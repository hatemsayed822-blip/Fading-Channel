function [h, tau, P, fm] = tdl_channel(fc, v_kmh, fs, T, N, Ts, L, tau_d)
% h  : (time x L) complex tap gains, already scaled by sqrt(P)
% Ts : tap spacing (s), L : number of taps, tau_d : PDP decay constant (s)
tau = (0:L-1)*Ts;
P   = exp(-tau/tau_d);
P   = P/sum(P);                      % total power = 1

nt = round(T*fs);
h  = zeros(nt, L);
for l = 1:L
    [hl, fm] = rayleigh_sos(fc, v_kmh, fs, T, N);   % independent random angles per tap
    h(:,l) = sqrt(P(l))*hl;
end
end