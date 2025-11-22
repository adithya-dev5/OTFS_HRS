function X = build_dd_grid(M, N, lp, kp, lTau, kNu, DataSymbols, Xp)
%% BUILD_DD_GRID Construct N×M delay-Doppler grid with pilot + guards + data.
%  X = build_dd_grid(M,N,lp,kp,lTau,kNu,DataSymbols,Xp)

% convert to doubles
M=double(M); N=double(N); lp=double(lp); kp=double(kp); lTau=double(lTau); kNu=double(kNu);
% heuristically accept 1-based indices: if lp in 1..M assume 1-based
if lp>=1 && lp<=M && lp==floor(lp) && lp~=0; lp = lp-1; end
if kp>=1 && kp<=N && kp==floor(kp) && kp~=0; kp = kp-1; end
% initialize
X = zeros(N, M);
[dd_L, dd_K] = meshgrid(0:M-1, 0:N-1);
maskPilot = (dd_L == lp) & (dd_K == kp);
maskGuard = ( abs(dd_L - lp) <= lTau ) | ( abs(dd_K - kp) <= 2*kNu );
maskGuard = maskGuard & ~maskPilot;
maskData = ~(maskGuard | maskPilot);
numData = nnz(maskData);
if numel(DataSymbols) ~= numData
    error('DataSymbols length (%d) does not match available data slots (%d).', numel(DataSymbols), numData);
end
% place pilot
X(kp+1, lp+1) = Xp;
% place data in column-major order consistent with MATLAB linear indexing
dataIdx = find(maskData);
X(dataIdx) = DataSymbols(:);
end
