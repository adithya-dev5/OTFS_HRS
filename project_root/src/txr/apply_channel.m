function rx = apply_channel(tx, targets, params)
% APPLY_CHANNEL: fractional-delay (freq-domain) + time-domain Doppler per path.
tx = tx(:);
if ~isfield(params,'fs'), error('params.fs is required'); end
fs = params.fs;
if ~isfield(params,'Lfft') || isempty(params.Lfft)
    Lfft = 2^nextpow2(max(4*length(tx), length(tx)));
else
    Lfft = max(params.Lfft, length(tx));
end
t0 = 0; if isfield(params,'t0'), t0 = params.t0; end
tvec = t0 + (0:length(tx)-1).' / fs;
fvec = (0:Lfft-1).' * (fs / Lfft);
TX_F = fft(tx, Lfft);
rx = zeros(size(tx));
for p = 1:numel(targets)
    tg = targets(p);
    if ~isfield(tg,'tau') || ~isfield(tg,'nu') || ~isfield(tg,'gain'), error('target missing fields'); end
    tau = tg.tau; nu = tg.nu; gain = tg.gain;
    phase_delay = exp(-1j*2*pi * fvec * tau);
    X_shifted = TX_F .* phase_delay;
    x_delayed_full = ifft(X_shifted, Lfft);
    x_delayed = x_delayed_full(1:length(tx));
    doppler_phasor = exp(1j*2*pi * nu * tvec);
    x_doppler = x_delayed .* doppler_phasor;
    rx = rx + gain * x_doppler;
end
end
