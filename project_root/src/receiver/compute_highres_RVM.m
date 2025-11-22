function RVM = compute_highres_RVM(Y, eps_phi, eps_theta)
% Simple high-resolution RVM by zero-padding and 2D FFT magnitude
% eps_phi, eps_theta are oversampling factors for rows/cols respectively.

if nargin < 2, eps_phi = 4; end
if nargin < 3, eps_theta = 4; end

[N, M] = size(Y);
zpN = max(2^nextpow2(eps_phi*N), N);
zpM = max(2^nextpow2(eps_theta*M), M);

F = fft2(Y, zpN, zpM);
RVM = abs(fftshift(F));
% normalize
RVM = RVM / max(RVM(:) + eps);
end
