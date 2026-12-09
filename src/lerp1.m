function y = lerp1(xv, yv, x)
%LERP1 Fast scalar linear interpolation on a sorted grid, clamped at the ends.
%   Same result as interp1(xv, yv, x, 'linear') inside the grid, without the
%   overhead of interp1 (this is called several times per integration step).
n = numel(xv);
if x <= xv(1), y = yv(1); return; end
if x >= xv(n), y = yv(n); return; end
i = 1;
while xv(i+1) < x, i = i + 1; end
y = yv(i) + (yv(i+1) - yv(i)) * (x - xv(i)) / (xv(i+1) - xv(i));
end
