%% EXPERIMENT 11: Mapping of PRACH, PUCCH and PUSCH in the 5G NR uplink grid
clear; clc; close all; rng(7);
nSC = 72; nSym = 14; snrdB = 15;

% Channel map: 0 = PUSCH, 1 = PRACH, 2 = PUCCH
map = zeros(nSC,nSym);
map(25:36,1:6) = 1;                 % PRACH: 12 subcarriers x 6 symbols
map([1:12 61:72],:) = 2;            % PUCCH: both band edges, all symbols
iPUSCH = find(map==0); iPRACH = find(map==1); iPUCCH = find(map==2);

%% Transmit grid
bitsTx   = randi([0 1],2*numel(iPUSCH),1);
symPUSCH = pskmod(reshape(bitsTx,2,[]).'*[2;1],4,pi/4,'gray');       % QPSK data
Nzc = numel(iPRACH); u = 25; n = (0:Nzc-1).';
TxGrid = zeros(nSC,nSym);
TxGrid(iPUSCH) = symPUSCH;
TxGrid(iPRACH) = exp(-1j*pi*u*n.*(n+1)/Nzc);                         % Zadoff-Chu
TxGrid(iPUCCH) = pskmod(randi([0 1],numel(iPUCCH),1),2);             % BPSK control

%% AWGN channel + PUSCH demodulation
RxGrid = awgn(TxGrid,snrdB,'measured');
rxSym  = RxGrid(iPUSCH);
si     = pskdemod(rxSym,4,pi/4,'gray');
bitsRx = reshape([floor(si/2) mod(si,2)].',[],1);
nErr = sum(bitsRx ~= bitsTx); BER = nErr/numel(bitsTx);
fprintf('PUSCH BER at %d dB SNR = %.4g  (%d errors / %d bits)\n',snrdB,BER,nErr,numel(bitsTx));

%% Plots
figure('Name','Resource Allocation');
imagesc(1:nSym,1:nSC,map); axis xy; caxis([-0.5 2.5]);
cb = colorbar; cb.Ticks = [0 1 2]; cb.TickLabels = {'PUSCH','PRACH','PUCCH'};
xlabel('OFDM symbol'); ylabel('Subcarrier'); title('Fig 11.1: 5G NR Uplink Resource Allocation');
grid on;

ref = pskmod(0:3,4,pi/4);
figure('Name','Tx Constellation');
plot(real(symPUSCH),imag(symPUSCH),'.'); title('Fig 11.2: Transmitted Constellation (QPSK)');
figure('Name','Rx Constellation');
plot(real(rxSym),imag(rxSym),'.'); hold on;
plot(real(ref),imag(ref),'x');
title(sprintf('Fig 11.3: Received Constellation (SNR = %d dB, BER = %.3g)',snrdB,BER));
for f = 2:3
    figure(f); grid on; axis equal; xlim([-1.5 1.5]); ylim([-1.5 1.5]); xlabel('In-phase'); ylabel('Quadrature');
end

figure('Name','Rx Magnitude');
imagesc(1:nSym,1:nSC,abs(RxGrid)); axis xy; colorbar;
xlabel('OFDM symbol'); ylabel('Subcarrier'); title('Fig 11.4: Received Signal Magnitude at gNB');