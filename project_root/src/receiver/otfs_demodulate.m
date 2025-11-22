function Y = otfs_demodulate(rx_cp, Mcp, N, M)
% Y = otfs_demodulate(rx_cp, Mcp, N, M)
% Remove cyclic prefix, reshape and perform SFFT (TF->DD) similarly to Receiver.txt.

rx_cp = rx_cp(:);
if Mcp > 0
    if numel(rx_cp) <= Mcp
        error('rx_cp length <= Mcp');
    end
    rx_noCP = rx_cp(Mcp+1:end);
else
    rx_noCP = rx_cp;
end

% Expect the transmit waveform to be N*M long; if different, attempt to truncate/pad
len = N*M;
if numel(rx_noCP) < len
    % zero-pad
    rx_noCP = [rx_noCP; zeros(len - numel(rx_noCP),1)];
elseif numel(rx_noCP) > len
    rx_noCP = rx_noCP(1:len);
end

% reshape to N x M assuming row-major time-frequency packing used by Person A
% Common OTFS mapping: x_tf (M subcarriers by N symbols) but here we keep as N x M to match previous code.
Y_tf = reshape(rx_noCP, [N, M]);

% SFFT: FFT along columns or rows depending on convention. Using fft along columns (dimension 1)
% But earlier code used fft along rows; to be robust, try fft along dim 2 (Doppler->freq) then along dim1
% We'll follow the simple approach: fft along columns (N) then along rows (M)
Y = fft(Y_tf, [], 1);
Y = fft(Y, [], 2);

% Return DD-domain representation (magnitude-phase)
end
