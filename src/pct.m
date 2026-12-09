function q = pct(x, p)
%PCT Percentiles of x (linear interpolation between order statistics).
%   q = pct(x, [2.5 97.5]) gives the 95% bounds as a row vector. Written out
%   so that no Statistics Toolbox is needed (prctile).
x = x(:);
x = sort(x(~isnan(x)));
n = numel(x);
p = p(:)';
if n == 0, q = nan(size(p)); return; end
r  = 1 + (n - 1)*p/100;             % fractional ranks
lo = floor(r);
hi = min(lo + 1, n);
w  = r - lo;
q  = x(lo)'.*(1 - w) + x(hi)'.*w;
end
