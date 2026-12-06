clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q19 (b)
rng(11);
nSC = 72; nSym = 14; snrDB = 15;
map = 3*ones(nSC, nSym);
map(25:48, 1:6) = 1;
map(1:12, 1:7) = 2;
map(61:72, 8:14) = 2;

rg = zeros(nSC, nSym);
n = (0:138).';
zc = exp(-1j*pi*25*n.*(n+1)/139);
nP = nnz(map==1); nC = nnz(map==2); nD = nnz(map==3);
rg(map==1) = zc(mod(0:nP-1, 139)+1);
ctrlBits = randi([0 1], nC, 1);
rg(map==2) = pskmod(ctrlBits, 2);
dataBits = randi([0 1], 2*nD, 1);
txData = pskmod(dataBits, 4, pi/4, 'gray', 'InputType','bit');
rg(map==3) = txData;

figure;
imagesc(map, [1 3]); axis xy; colormap(gca, [0.9 0.25 0.25; 0.2 0.35 0.9; 0.25 0.7 0.35]);
xlabel('OFDM symbol (time)'); ylabel('Subcarrier (frequency)');
title('5G NR Uplink Resource Allocation: Red = PRACH, Blue = PUCCH, Green = PUSCH');

figure;
plot(real(txData), imag(txData), 'bo', 'MarkerFaceColor','b'); grid on; axis square;
xlim([-1.5 1.5]); ylim([-1.5 1.5]); xlabel('In-phase'); ylabel('Quadrature');
title('Transmitted Constellation (QPSK, PUSCH)');

rx = awgn(rg, snrDB, 'measured');
rxData = rx(map==3);
berData = mean(pskdemod(rxData, 4, pi/4, 'gray', 'OutputType','bit') ~= dataBits);
berCtrl = mean(pskdemod(rx(map==2), 2) ~= ctrlBits);

figure;
plot(real(rxData), imag(rxData), 'r.'); hold on; plot(real(txData), imag(txData), 'ko'); grid on; axis square;
xlim([-1.5 1.5]); ylim([-1.5 1.5]); xlabel('In-phase'); ylabel('Quadrature');
title(sprintf('Received Constellation (PUSCH, SNR = %d dB)', snrDB));

figure;
imagesc(abs(rx)); axis xy; colormap(gca, parula); colorbar;
xlabel('OFDM symbol (time)'); ylabel('Subcarrier (frequency)');
title(sprintf('Received Signal Magnitude at gNB (SNR = %d dB)', snrDB));

fprintf('Grid: %d subcarriers x %d OFDM symbols\n', nSC, nSym);
fprintf('PRACH : %d REs (subcarriers 25-48, symbols 1-6)\n', nP);
fprintf('PUCCH : %d REs (subcarriers 1-12 in symbols 1-7, subcarriers 61-72 in symbols 8-14) -> uplink control information\n', nC);
fprintf('PUSCH : %d REs\n', nD);
fprintf('SNR = %d dB: PUSCH BER = %g, PUCCH BER = %g\n', snrDB, berData, berCtrl);
