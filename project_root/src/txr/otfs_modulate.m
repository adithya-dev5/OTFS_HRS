function tx = otfs_modulate(X, N, M)
% OTFS modulate: IFFT across rows then reshape to time-domain vector.
[Na, Ma] = size(X);
assert(Na==N && Ma==M,'X size mismatch with (N,M)');
% IFFT across rows (dimension 1)
timeCols = ifft(X, [], 1);
% reshape columns into N*M vector (column-major)
tx = reshape(timeCols, [], 1);
% normalize to unit average power
p = mean(abs(tx).^2);
if p>0; tx = tx / sqrt(p); end
end
