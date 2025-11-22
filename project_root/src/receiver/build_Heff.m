function Heff = build_Heff(N, M, params, tx_signal)
% Heff = build_Heff(N, M, params, tx_signal)
% Builds the effective OTFS MN x MN matrix mapping DD-vectorized X to Y.
% Preferred sources (in order): params.txch_rx_map, apply_channel; else uses params.targets to synthesize.

NM = N*M;
Heff = zeros(NM, NM);

% 1) direct mapping if available
if isfield(params,'txch_rx_map')
    Hmap = params.txch_rx_map;
    if size(Hmap,1)==NM && size(Hmap,2)==NM
        Heff = Hmap;
        return;
    else
        warning('params.txch_rx_map exists but size mismatch; attempting fallback.');
    end
end

% 2) If apply_channel function exists, use it as linear operator by sending delta basis
if exist('apply_channel','file')
    fprintf('Building Heff by calling apply_channel for each basis vector (this may be slow)...\n');
    for col=1:NM
        e = zeros(NM,1); e(col)=1;
        % convert e (DD) -> time-domain tx using an OTFS modulation convention
        tx = otfs_modulate_local(reshape(e,[N,M])); % below helper
        y = apply_channel(tx, params.targets, params); % must return column vector
        % demodulate y -> DD
        if isfield(params,'Mcp') && params.Mcp>0
            y_noCP = y(params.Mcp+1:end);
        else
            y_noCP = y;
        end
        % ensure length
        y_noCP = y_noCP(:);
        if numel(y_noCP) < NM
            y_noCP = [y_noCP; zeros(NM - numel(y_noCP),1)];
        elseif numel(y_noCP) > NM
            y_noCP = y_noCP(1:NM);
        end
        Ytf = reshape(y_noCP, [N,M]);
        Ydd = fft(fft(Ytf,[],1),[],2); % same as otfs_demodulate chain
        Heff(:,col) = Ydd(:);
    end
    return;
end

% 3) Synthesize Heff from params.targets if possible (narrowband simple model)
if isfield(params,'targets')
    fprintf('Synthesizing Heff from params.targets (delay+Doppler taps)...\n');
    % build time-domain impulse response for each DD basis by shifting & modulating tx_signal
    tlen = length(tx_signal);
    % For each basis vector column
    for col=1:NM
        e = zeros(NM,1); e(col)=1;
        tx = otfs_modulate_local(reshape(e,[N,M]));
        y = synth_channel_from_targets(tx, params);
        if isfield(params,'Mcp') && params.Mcp>0
            y_noCP = y(params.Mcp+1:end);
        else
            y_noCP = y;
        end
        y_noCP = y_noCP(:);
        if numel(y_noCP) < NM
            y_noCP = [y_noCP; zeros(NM - numel(y_noCP),1)];
        elseif numel(y_noCP) > NM
            y_noCP = y_noCP(1:NM);
        end
        Ytf = reshape(y_noCP, [N,M]);
        Ydd = fft(fft(Ytf,[],1),[],2);
        Heff(:,col) = Ydd(:);
    end
    return;
end

error('Unable to build Heff: provide params.txch_rx_map or apply_channel or params.targets.');
end


%%% helper: OTFS modulation local small implementation
function tx = otfs_modulate_local(X)
% simple ISFFT->time ordering: ifft along Doppler (dim1), then column-major vectorize
[N,M] = size(X);
% Inverse SFFT: ifft across rows (or columns depending on conv). Adopt ifft along dim1 then dim2
x_tf = ifft(ifftshift(X,1), [], 1);
% Put into time-domain by column stacking
tx = x_tf(:);
end
