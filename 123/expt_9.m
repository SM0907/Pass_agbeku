clear; clc; close all;
muList = 0:3;
nRB = 52;

for mu = muList
    scs = 15*2^mu;
    slot = 1/2^mu;
    carrier = nrCarrierConfig;
    carrier.SubcarrierSpacing = scs;
    carrier.NSizeGrid = nRB;

    G = nrResourceGrid(carrier);
    G(:) = nrSymbolModulate(randi([0 1], 2*numel(G), 1), 'QPSK');
    [waveform, ofdmInfo] = nrOFDMModulate(carrier, G);

    t = (0:numel(waveform)-1)/(ofdmInfo.SampleRate*1e3);

    figure('Name', sprintf('mu = %d', mu));
    subplot(2,1,1); plot(t, abs(waveform)); grid on;
    xlabel('Time (ms)'); ylabel('|x(t)|');
    title(sprintf('Time-domain signal | \\mu = %d, SCS = %d kHz, slot = %.4g ms', mu, scs, slot));
    subplot(2,1,2); imagesc(abs(G)); axis xy; colorbar;
    xlabel('OFDM symbol index'); ylabel('Subcarrier index');
    title(sprintf('Resource grid magnitude | \\mu = %d', mu));
end