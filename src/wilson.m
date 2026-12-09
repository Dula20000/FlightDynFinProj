function [p, lo, hi] = wilson(k, n)
%WILSON Binomial proportion k/n with its 95% Wilson score interval.
z = 1.959964;
p = k/n;
den = 1 + z^2/n;
mid = (p + z^2/(2*n))/den;
hw = z*sqrt(p*(1 - p)/n + z^2/(4*n^2))/den;
lo = max(mid - hw, 0); hi = min(mid + hw, 1);
end
