clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q23 (b)
mu = [2 3];
nRB = 52;
fprintf('%-4s %-9s %-10s %-10s %-12s %-10s\n', 'mu', 'SCS(kHz)', 'Slot(ms)', 'Slots/sf', 'Slots/frame', 'Tsym(us)');
for m = mu
    scs = 15*2^m;
    carrier = nrCarrierConfig;
    carrier.SubcarrierSpacing = scs;
    carrier.NSizeGrid = nRB;
    rg = nrResourceGrid(carrier);
    b = randi([0 1], 2*numel(rg), 1);
    rg(:) = ((1-2*b(1:2:end)) + 1j*(1-2*b(2:2:end)))/sqrt(2);
    [wave, info] = nrOFDMModulate(carrier, rg);
    Fs = info.SampleRate;
    t = (0:numel(wave)-1).'/Fs*1e3;
    slot = numel(wave)/Fs*1e3;
    fprintf('%-4d %-9d %-10.4f %-10d %-12d %-10.3f\n', m, scs, slot, 2^m, 10*2^m, 1e3/scs);

    figure;
    subplot(2,1,1); plot(t, abs(wave), 'b'); grid on;
    xlabel('Time (ms)'); ylabel('|x(t)|');
    title(sprintf('Time-domain signal | \\mu = %d, SCS = %d kHz, slot = %.4f ms', m, scs, slot));
    subplot(2,1,2); imagesc(abs(rg)); axis xy; colorbar; clim([0 2]);
    xlabel('OFDM symbol'); ylabel('Subcarrier');
    title(sprintf('Resource grid magnitude | \\mu = %d', m));
end
