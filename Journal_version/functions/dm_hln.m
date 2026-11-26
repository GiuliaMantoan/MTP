function [stat, pval, dbar, T] = dm_hln(d, h)
%DM_HLN Diebold-Mariano test: Newey-West variance with h lags,
%   Harvey-Leybourne-Newbold small-sample correction. d = loss differential.
d = d(~isnan(d)); d = d(:); T = numel(d);
if T < 10, stat = NaN; pval = NaN; dbar = NaN; return; end
dbar = mean(d); e = d - dbar;
s = (e'*e)/T;
for k = 1:h
    s = s + 2*(1 - k/(h+1))*(e(k+1:end)'*e(1:end-k))/T;
end
H    = h + 1;
hln  = sqrt((T + 1 - 2*H + H*(H-1)/T) / T);
stat = hln * dbar / sqrt(max(s,1e-12)/T);
pval = 2 * (1 - tcdf(abs(stat), T-1));
end