function [f, G] = welch_psd(x, fs, nseg)
%WELCH_PSD One-sided power spectral density by Welch's method (Hann window).
%   [f, G] = welch_psd(x, fs, nseg) splits x into segments of nseg samples
%   with 50% overlap. G has units of x^2/Hz, so trapz(f, G) ~ var(x).
%   Written out here so no Signal Processing Toolbox is needed.
x = x(:) - mean(x);
w = 0.5 - 0.5*cos(2*pi*(0:nseg-1)'/(nseg - 1));
U = sum(w.^2);
step = floor(nseg/2);
nk = floor((numel(x) - nseg)/step) + 1;
G = zeros(floor(nseg/2) + 1, 1);
for k = 1:nk
    seg = x((k-1)*step + (1:nseg)) .* w;
    X = fft(seg);
    G = G + abs(X(1:floor(nseg/2) + 1)).^2;
end
G = G / (nk * fs * U);
G(2:end-1) = 2*G(2:end-1);
f = (0:floor(nseg/2))' * fs / nseg;
end
