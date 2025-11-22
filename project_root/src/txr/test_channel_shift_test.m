%% test_channel_shift_test.m
clear; close all; clc;

% build tx
cfg = struct('M',32,'N',32,'lp',floor(32/2)-1,'kp',floor(32/2)-1,'lTau',2,'kNu',2,'Xp',1+0j,'fs',15.36e6);
[X, tx, params, ~] = waveform_and_channel(cfg);
fs = params.fs;
L = length(tx);

% choose integer-sample delay (tau = d_samples / fs)
d_samples = 10; % integer delay
tau = d_samples / fs;

% choose small integer Doppler that aligns with DD-grid doppler bin
% Doppler bin width = 1/(N * Tsym) but for our simple check we pick nu = k * (1/(N*Tsym))
% For simplicity compute effective TF symbol duration: Tsym = 1/fs * N (since each OTFS column yields N samples)
Tsym = N / fs;
k_bin = 2; % integer doppler index
nu = k_bin * (1 / (N * (1/fs))); % simplifies to k_bin * fs / N  <-- but be pragmatic: choose small nu
% better: choose nu that creates phase rotation per sample = 2*pi*k_bin/N
nu = k_bin / (N*(1/fs)); % = k_bin*fs/N

% single target
targets = struct('tau',tau,'nu',nu,'gain',1.0+0j);

rx = apply_channel(tx, targets, struct('fs',fs,'Lfft',params.Lfft,'t0',0));

% Now perform coarse SFFT-style mapping to DD: (naive) reshape rx to N x M then fft across columns/rows as needed
rx_tf_cols = reshape(rx, N, []); % N rows x M cols (same as modulation reshape)
% Do FFT across rows to go to Doppler domain (inverse of transmitter ops)
RX_dd = fft(rx_tf_cols, [], 1); % row-FFT
% Find max location in RX_dd magnitude
[~, linidx] = max(abs(RX_dd(:)));
[rowIdx, colIdx] = ind2sub(size(RX_dd), linidx);
fprintf('Peak in coarse DD at row (doppler index)=%d, col (delay index)=%d (0-based: %d,%d)\n', rowIdx, colIdx, colIdx-1, rowIdx-1);

% Expected: delay index should be lp + d_samples (mod M) approximately (wrap-around)
lp = cfg.lp; kp = cfg.kp;
expected_delay_idx = mod(lp + d_samples, cfg.M);
expected_doppler_idx = mod(kp + k_bin, cfg.N);

fprintf('Expected approx DD peak at delay=%d (0-based), doppler=%d (0-based)\n', expected_delay_idx, expected_doppler_idx);

% compute closeness
meas_delay = colIdx-1; meas_doppler = rowIdx-1;
if meas_delay == expected_delay_idx && meas_doppler == expected_doppler_idx
    fprintf('PASS: Channel integer-shift produced peak at expected DD bin.\n');
else
    fprintf('WARN/FAIL: Measured DD peak (%d,%d) differs from expected (%d,%d). Inspect RX_dd magnitude image.\n', meas_delay, meas_doppler, expected_delay_idx, expected_doppler_idx);
    figure; imagesc(abs(RX_dd)); axis xy; colorbar; xlabel('Delay bins'); ylabel('Doppler bins'); title('Coarse RX DD magnitude');
end
