clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

%% Q26 (a)
rng(1);
N = 1e5;
EbN0dB = 0:2:20;
bits = randi([0 1], N, 1);
x = 10.^(EbN0dB/10);
Ms = [4 16 64];

sps = 8;
m = repelem(2*bits-1, sps);
t = (0:N*sps-1).';
sAM = (1 + 0.5*m) .* cos(2*pi*0.25*t);
sFM = exp(1j*2*pi*0.0625*cumsum(m));
gmod = comm.GMSKModulator('BitInput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps);
gdemod = comm.GMSKDemodulator('BitOutput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps,'TracebackDepth',16);
sG = gmod(bits);
EbAM = sum(sAM.^2)/N;
EbFM = sum(abs(sFM).^2)/N;
EbG = sum(abs(sG).^2)/N;

berAM = zeros(size(EbN0dB)); berFM = zeros(size(EbN0dB)); berGMSK = zeros(size(EbN0dB));
for k = 1:numel(EbN0dB)
    EbN0 = 10^(EbN0dB(k)/10);

    N0 = EbAM/EbN0;
    r = sAM + sqrt(N0/2)*randn(size(sAM));
    env = mean(reshape(abs(hilbert(r)), sps, []), 1).';
    berAM(k) = mean((env > 1) ~= bits);

    N0 = EbFM/EbN0;
    r = sFM + sqrt(N0/2)*(randn(size(sFM)) + 1j*randn(size(sFM)));
    dph = angle(r(2:end) .* conj(r(1:end-1)));
    dph = [dph; dph(end)];
    berFM(k) = mean((mean(reshape(dph, sps, []), 1).' > 0) ~= bits);

    N0 = EbG/EbN0;
    r = sG + sqrt(N0/2)*(randn(size(sG)) + 1j*randn(size(sG)));
    bh = gdemod(r); release(gdemod);
    berGMSK(k) = mean(bh(17:end) ~= bits(1:end-16));
end

berQAM = zeros(numel(Ms), numel(EbN0dB));
for i = 1:numel(Ms)
    M = Ms(i); k = log2(M);
    b = bits(1:floor(N/k)*k);
    tx = qammod(b, M, 'gray', 'InputType','bit', 'UnitAveragePower',true);
    for j = 1:numel(EbN0dB)
        N0 = 1/(k*x(j));
        rx = tx + sqrt(N0/2)*(randn(size(tx)) + 1j*randn(size(tx)));
        bh = qamdemod(rx, M, 'gray', 'OutputType','bit', 'UnitAveragePower',true);
        berQAM(i,j) = mean(bh ~= b);
    end
end
thQPSK = 0.5*erfc(sqrt(x));
th16 = (3/8)*erfc(sqrt(0.4*x));
th64 = (7/24)*erfc(sqrt(x/7));

figure;
semilogy(EbN0dB, max(berAM,5e-6), '-o', EbN0dB, max(berFM,5e-6), '-s', EbN0dB, max(berGMSK,5e-6), '-d', ...
         EbN0dB, max(berQAM(1,:),5e-6), '-^', EbN0dB, max(berQAM(2,:),5e-6), '-v', EbN0dB, max(berQAM(3,:),5e-6), '-p', 'LineWidth',1.5);
hold on;
semilogy(EbN0dB, thQPSK, 'k--', EbN0dB, th16, 'k--', EbN0dB, th64, 'k--', 'HandleVisibility','off');
grid on; ylim([1e-6 1]);
xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BER vs SNR for 1G-5G modulation schemes (AWGN)');
legend('1G AM','1G FM','2G GMSK','3G QPSK','4G 16-QAM','5G 64-QAM','Location','southwest');

T = table(EbN0dB.', berAM.', berFM.', berGMSK.', berQAM(1,:).', berQAM(2,:).', berQAM(3,:).', ...
    'VariableNames', {'EbN0_dB','AM','FM','GMSK','QPSK','QAM16','QAM64'});
disp(T);

%% Q26 (b)
cCU = [0.80 0.88 1.00]; cDU = [1.00 0.88 0.75]; cLTE = [0.85 1.00 0.85]; cNAS = [0.95 0.80 0.95];
figure('Position',[100 100 1200 650], 'Color','w');
for mode = 1:2
    subplot(1,2,mode); hold on; axis([0 10 0 12]); axis off;
    if mode == 1
        title('Standalone (SA): 5G NR + 5GC', 'Color','k');
        boxes = {1,9.6,'SDAP',cCU; 1,8.2,'PDCP',cCU; 1,5.0,'RLC',cDU; 1,3.7,'MAC',cDU; 1,2.4,'PHY',cDU; ...
                 5.6,9.6,'NAS (UE - 5GC)',cNAS; 5.6,8.2,'RRC',cCU; 5.6,6.8,'PDCP',cCU; 5.6,5.0,'RLC',cDU; 5.6,3.7,'MAC',cDU; 5.6,2.4,'PHY',cDU};
    else
        title('Non-Standalone (NSA): LTE anchor + NR', 'Color','k');
        boxes = {1,9.6,'SDAP',cCU; 1,8.2,'PDCP',cCU; 1,5.0,'RLC',cDU; 1,3.7,'MAC',cDU; 1,2.4,'PHY',cDU; ...
                 5.6,9.6,'NAS (via LTE core)',cLTE; 5.6,8.2,'LTE RRC (anchor)',cLTE};
    end
    for i = 1:size(boxes,1)
        rectangle('Position',[boxes{i,1} boxes{i,2} 3.4 1.1], 'FaceColor',boxes{i,4}, 'EdgeColor','k', 'LineWidth',1.2);
        text(boxes{i,1}+1.7, boxes{i,2}+0.55, boxes{i,3}, 'HorizontalAlignment','center', 'Color','k');
    end
    if mode == 2
        rectangle('Position',[5.6 2.4 3.4 3.7], 'FaceColor',cLTE, 'EdgeColor','k', 'LineWidth',1.2);
        text(7.3, 4.25, {'LTE eNB anchor:','PDCP, RLC,','MAC, PHY'}, 'HorizontalAlignment','center', 'Color','k');
    end
    text(2.7, 11.4, 'User Plane', 'HorizontalAlignment','center', 'FontWeight','bold', 'Color','k');
    text(7.3, 11.4, 'Control Plane', 'HorizontalAlignment','center', 'FontWeight','bold', 'Color','k');
    plot([0.3 9.7], [6.55 6.55], 'r--', 'LineWidth',2);
    text(0.1, 6.95, 'CU', 'Color','r', 'FontWeight','bold');
    text(0.1, 6.15, 'DU', 'Color','r', 'FontWeight','bold');
    text(4.85, 6.55, 'F1 / fronthaul', 'Color','r', 'HorizontalAlignment','center', 'BackgroundColor','w');
    text(5, 1.6, 'Radio interface (UE)', 'HorizontalAlignment','center', 'Color','k');
end
sgtitle('5G Base Station Protocol Stack: CU-DU Split in SA vs NSA Modes');
disp('SA : CU = SDAP, PDCP, RRC | DU = RLC, MAC, PHY | NAS runs between UE and 5G core');
disp('NSA: NR user plane is split between CU and DU; control plane is anchored at the LTE eNB (LTE RRC, NAS via LTE core)');
