function F = c1_features(R)
% R: (windows x W) envelope samples. Returns scale-free features per window.
W  = size(R,2);
r  = R ./ sqrt(mean(R.^2,2));               % normalise to unit RMS
m1 = mean(r,2);
c  = r - m1;
s  = sqrt(mean(c.^2,2));
sk = mean(c.^3,2) ./ s.^3;                  % skewness
ku = mean(c.^4,2) ./ s.^4;                  % kurtosis
af = mean((r.^2 - 1).^2, 2);                % amount of fading (1 for Rayleigh)
rs = sort(r,2);
p10 = rs(:, max(1,round(0.10*W)));
p90 = rs(:, max(1,round(0.90*W)));
mn  = rs(:,1);
ac1 = mean(c(:,1:end-1).*c(:,2:end),2) ./ s.^2;
lcr = sum(diff(sign(c),[],2) ~= 0, 2) / W;  % crossings of the mean level
F = [m1 s sk ku af 20*log10(p10+eps) p90 20*log10(mn+eps) ac1 lcr moment_K(R)];
end