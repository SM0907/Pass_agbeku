clear; clc; close all;
nSC=72; nSym =14;
ulGrid = zeros(nSC, nSym);
ulGrid(25:36, 1:6) = 1;
ulGrid([1:12 61:72], :) = 2;

imagesc(ulGrid); axis xy;
colormap([ 0.2 0.8 0.2; 1 0.3 0.3; 0.2 0.4 0.1]);
caxis([-0.5 2.5]);
cb = colorbar; cb.Ticks = 0:2; cb.TickLabels = {'PUSCH','PRACH','PUCCH'};
xlabel('OFDM symbol'); ylabel('Subcarrier'); grid on;
title('5G NR Uplink Grid: PRACH and PUCCH Mapping');