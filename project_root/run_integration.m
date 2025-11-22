% run_integration.m  (UPDATED)
% Person-B receiver integration script (robust): preserves raw Y, keeps Xhat_unmasked,
% auto-corrects simple transpose mismatches vs TX X, and saves diagnostic outputs.
%
% Place this file in your project root and run it in MATLAB:
%   addpath('src/receiver'); run_integration;

clear; close all; clc;

% ensure receiver functions are on path
if exist('src/receiver','dir')
    addpath('src/receiver');
end

% -------------------------
% Load waveform package (from Person A)
% -------------------------
pkgFilename = 'waveform_package.mat';
if ~isfile(pkgFilename)
    error('Cannot find %s in current folder. Put waveform_package.mat produced by Person A here.', pkgFilename);
end
S = load(pkgFilename);

% Required items: tx_signal (or tx), params, X optional
if isfield(S,'tx_signal'), tx = S.tx_signal(:); elseif isfield(S,'tx'), tx = S.tx(:); else tx = []; end
if isfield(S,'X'), X = S.X; else X = []; end
if isfield(S,'params'), params = S.params; else params = struct(); end

% Basic parameter inference and defaults
if ~isfield(params,'M') || ~isfield(params,'N')
    if ~isempty(X)
        [r,c] = size(X);
        % prefer N x M (rows = N, cols = M) convention used by this receiver
        if r <= c
            params.N = r; params.M = c;
        else
            params.M = r; params.N = c;
        end
        warning('Inferred params.M=%d params.N=%d from X.', params.M, params.N);
    else
        error('params.M and params.N not provided and X not available to infer them.');
    end
end
if ~isfield(params,'Mcp'), params.Mcp = 0; end
if ~isfield(params,'Lfft'), params.Lfft = max(1024, numel(tx)); end

% -------------------------
% Build / obtain received time-domain signal rx
% Acceptable sources (in order):
%  1) apply_channel(tx, params.targets, params) function on path
%  2) params.txch_rx_map (linear operator)
%  3) params.targets -> synth_channel_from_targets (fallback)
% -------------------------
if isempty(tx)
    error('No tx time-domain signal found in waveform_package.mat (tx_signal or tx).');
end

% Try apply_channel (Person A may have provided it)
if exist('apply_channel','file')
    try
        rx = apply_channel(tx, params.targets, params);
        fprintf('Used apply_channel(tx, params.targets, params) to obtain rx.\n');
    catch ME
        warning('apply_channel exists but failed: %s. Falling back to next option.', ME.message);
        rx = [];
    end
else
    rx = [];
end

% Try params.txch_rx_map
if isempty(rx) && isfield(params,'txch_rx_map')
    Hmap = params.txch_rx_map;
    txv = tx(:);
    if size(Hmap,2) ~= numel(txv)
        warning('txch_rx_map columns (%d) ~= length(tx) (%d). Attempt fallback reshape.', size(Hmap,2), numel(txv));
        % attempt to truncate/pad txv
        if size(Hmap,2) > numel(txv)
            txv = [txv; zeros(size(Hmap,2)-numel(txv),1)];
        else
            txv = txv(1:size(Hmap,2));
        end
    end
    y = Hmap * txv;
    rx = y(:);
    fprintf('Used params.txch_rx_map to obtain rx.\n');
end

% Fallback: synthesize channel from params.targets (simple narrowband model)
if isempty(rx)
    if isfield(params,'targets')
        rx = synth_channel_from_targets(tx, params);
        fprintf('Synthesized rx from params.targets using synth_channel_from_targets.\n');
    else
        error('No channel available: please provide apply_channel, params.txch_rx_map, or params.targets in waveform_package.mat');
    end
end

% Add CP if Person A expects transmitted tx with CP (so rx_cp contains CP at head)
% Usually tx already had CP appended by Person A; we expect rx to be same shape.
if params.Mcp > 0
    % For demod we will prepend CP to rx to match previous code that expected rx_cp = [rx_tail; rx]
    rx_cp = [rx(end-params.Mcp+1:end); rx(:)];
else
    rx_cp = rx(:);
end

% -------------------------
% Demodulate -> raw DD map Y
% -------------------------
Y = otfs_demodulate(rx_cp, params.Mcp, params.N, params.M);

% -------------------------
% Auto-alignment safety check (transpose if that aligns pilot)
% -------------------------
if ~isempty(X)
    % ensure X_dd matches N x M convention
    [rX,cX] = size(X);
    if rX==params.N && cX==params.M
        X_dd = X;
    elseif rX==params.M && cX==params.N
        X_dd = X.';
    else
        X_dd = reshape(X, [params.N, params.M]);
    end

    % find strongest locations (likely pilot/peak) to compare
    [~, idxX] = max(abs(X_dd(:)));
    [rXc, cXc] = ind2sub(size(X_dd), idxX);
    [~, idxY] = max(abs(Y(:)));
    [rYc, cYc] = ind2sub(size(Y), idxY);

    if ~(rXc==rYc && cXc==cYc)
        % try transpose Y
        Yt = Y.';
        [~, idxYt] = max(abs(Yt(:)));
        [rYt, cYt] = ind2sub(size(Yt), idxYt);
        if (rXc==rYt && cXc==cYt)
            Y = Yt;
            fprintf('Auto-correct: transposed Y so pilot aligns with X.\n');
        else
            fprintf('Warning: pilot center mismatch (TX:(%d,%d) vs RX:(%d,%d)). Proceeding with Y as-is.\n', rXc, cXc, rYc, cYc);
        end
    end
end

% Plot the raw received DD map (this is the canonical sensing input)
try
    visualization_tools.plot_Y(Y);
catch
    figure; imagesc(abs(Y)); axis xy; colorbar; title('Y (raw demodulated)'); xlabel('Delay'); ylabel('Doppler');
end

% -------------------------
% Compute high-resolution RVM and find peaks (sensing)
% -------------------------
RVM = compute_highres_RVM(Y, 4, 4);
try
    visualization_tools.plot_RVM(RVM);
catch
    figure; imagesc(RVM); axis xy; colorbar; title('RVM');
end

Ltargets = max(1, numel(params.targets));
peaks = find_RVM_peaks(RVM, Ltargets);
try
    visualization_tools.plot_peaks(RVM, peaks);
catch
    figure; imagesc(RVM); axis xy; colorbar; hold on; plot(peaks(:,2), peaks(:,1), 'rx'); hold off;
end

% -------------------------
% Build Heff (effective channel) - function handles fallbacks internally
% -------------------------
Heff = build_Heff(params.N, params.M, params, tx);
fprintf('Heff size: %d x %d\n', size(Heff,1), size(Heff,2));

% -------------------------
% MMSE equalize: keep unmasked copy for visualization
% -------------------------
noise_var = 1e-4;
if isfield(params,'noise_var'), noise_var = params.noise_var; end

% compute dense MMSE equalization (may be slow for large MN)
Xhat_vec = mmse_equalize(Y, Heff, noise_var); % returns N x M shaped
Xhat_unmasked = Xhat_vec;   % keep unmasked copy (for visualization and debug)
Xhat = Xhat_unmasked;       % the canonical name used below (but do not overwrite when applying mask)

% -------------------------
% Optional: create a masked copy for SER evaluation (do not overwrite Xhat_unmasked)
% If a mask is available in params, use it; otherwise derive mask from X
% -------------------------
if isfield(params,'maskPilot') && ~isempty(params.maskPilot)
    maskPilot = params.maskPilot;
elseif ~isempty(X)
    % derive mask: non-zero entries in X are pilot/guard
    [rX,cX] = size(X_dd);
    maskPilot = abs(X_dd) > 0;
else
    maskPilot = false(params.N, params.M);
end

% create masked version for SER (use for SER calculations only)
Xhat_for_ser = Xhat_unmasked;
Xhat_for_ser(maskPilot) = 0;

% -------------------------
% Evaluate ISAC (metrics) - use Y for sensing and Xhat_for_ser for SER if needed
% -------------------------
metrics = evaluate_ISAC(X, Xhat_for_ser, params, peaks);

% -------------------------
% Save results (include raw Y and both Xhat variants)
% -------------------------
save('receiver_results.mat', 'Y', 'RVM', 'peaks', 'Heff', 'Xhat', 'Xhat_unmasked', 'Xhat_for_ser', 'metrics');

fprintf('Run complete. Results saved to receiver_results.mat\n');
