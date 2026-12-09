function ellipse95(x, y, c)
%ELLIPSE95 Plot the 95% error ellipse of scattered points (x, y) in colour c.
mu = [mean(x); mean(y)];
S = cov([x(:) y(:)]);                   % 2x2 in both MATLAB and Octave
[E, L] = eig(S);
th = linspace(0, 2*pi, 100);
k = sqrt(5.991);                       % chi-square 95%, 2 dof
pts = E*sqrt(max(L, 0))*k*[cos(th); sin(th)] + mu;
plot(pts(1,:), pts(2,:), '-', 'Color', c, 'LineWidth', 1.5);
end
