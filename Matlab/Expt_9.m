%% EXPERIMENT 9: 5G NR numerologies (mu = 0..4) and frame structure
clear; clc; close all;
muList = 0:4; nRB = 52; nSymSlot = 14;

fprintf('\n mu | SCS (kHz) | Slot (ms) | Slots/subframe | Slots/frame\n');
fprintf('----+-----------+-----------+----------------+------------\n');
for mu = muList
    scs = 15*2^mu; tSlot = 1/2^mu;
    fprintf(' %d  |   %4d    |  %7.4f  |      %2d        |    %3d\n', mu, scs, tSlot, 2^mu, 10*2^mu);

    carrier = nrCarrierConfig; carrier.SubcarrierSpacing = scs; carrier.NSizeGrid = nRB;
    grid = nrResourceGrid(carrier);                       % random QPSK on every RE
    grid(:) = nrSymbolModulate(randi([0 1],2*numel(grid),1),'QPSK');
    [wave,info] = nrOFDMModulate(carrier,grid);

    figure('Name',sprintf('mu = %d',mu),'Position',[100 100 900 600]);
    subplot(2,1,1); plot((0:numel(wave)-1)/info.SampleRate*1e3, abs(wave),'LineWidth',1); grid on;
    xlabel('Time (ms)'); ylabel('|x(t)|');
    title(sprintf('Time-domain Signal | \\mu = %d, SCS = %d kHz, slot = %.4g ms',mu,scs,tSlot));
    subplot(2,1,2); imagesc(1:nSymSlot,1:size(grid,1),abs(grid)); axis xy; colorbar;
    xlabel('OFDM symbol index'); ylabel('Subcarrier index');
    title(sprintf('Resource Grid Magnitude | \\mu = %d, SCS = %d kHz',mu,scs));
end


