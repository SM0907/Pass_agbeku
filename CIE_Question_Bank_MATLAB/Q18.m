clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q18 (b)
nSC = 72; nSym = 14; snr = 15;
map = 3*ones(nSC,nSym);
map(25:48,1:6) = 1;
map(1:12,1:7) = 2;
map(61:72,8:14) = 2;

rg = zeros(nSC,nSym);
n = (0:138)';
zc = exp(-1j*pi*25*n.*(n+1)/139);
nP = nnz(map==1);
rg(map==1) = zc(mod(0:nP-1,139)+1);
cb = randi([0 1],nnz(map==2),1);
rg(map==2) = pskmod(cb,2);
db = randi([0 1],2*nnz(map==3),1);
tx = pskmod(db,4,pi/4,'gray','InputType','bit');
rg(map==3) = tx;

figure; imagesc(map); axis xy;
colormap([1 0 0; 0 0 1; 0 1 0]);
xlabel('OFDM symbol'); ylabel('Subcarrier');
title('Uplink resource allocation: Red = PRACH, Blue = PUCCH, Green = PUSCH');

rx = awgn(rg,snr,'measured');
rd = rx(map==3);
bh = pskdemod(rd,4,pi/4,'gray','OutputType','bit');
ber = mean(bh~=db)

figure; plot(tx,'bo'); grid on; axis square; xlabel('In-phase'); ylabel('Quadrature'); title('Transmitted constellation (QPSK)');
figure; plot(rd,'r.'); hold on; plot(tx,'ko'); grid on; axis square;
xlabel('In-phase'); ylabel('Quadrature'); title('Received PUSCH constellation (SNR = 15 dB)');
figure; imagesc(abs(rx)); axis xy; colorbar; xlabel('OFDM symbol'); ylabel('Subcarrier'); title('Received signal magnitude at gNB');

fprintf('PRACH : %d REs (subcarriers 25-48, symbols 1-6)\n', nnz(map==1));
fprintf('PUCCH : %d REs (subcarriers 1-12 symbols 1-7 and subcarriers 61-72 symbols 8-14)\n', nnz(map==2));
fprintf('PUSCH : %d REs\n', nnz(map==3));
