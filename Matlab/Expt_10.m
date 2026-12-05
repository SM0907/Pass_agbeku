%% EXPERIMENT 10: CSI-RS transmission and MIMO beamforming (No BF, MRT, EGT)
clear; clc; close all; rng(1);
Ntx = 4; M = 4; nSymShow = 64; snrDemo = 10; snrRange = 0:2:20; nTrials = 5000; nSymMC = 100;
rc = @(a,b) (randn(a,b) + 1j*randn(a,b))/sqrt(2);          % CN(0,1) generator

% weights (H is 1 x Ntx) and effective scalar gains (rows of Hall)
wNoBF = @(H) ones(Ntx,1)/sqrt(Ntx);
wMRT  = @(H) H'/norm(H);
wEGT  = @(H) exp(1j*angle(H'))/sqrt(Ntx);
G = {@(H) sum(H,2)/sqrt(Ntx), @(H) sqrt(sum(abs(H).^2,2)), @(H) sum(abs(H),2)/sqrt(Ntx)};  % NoBF, MRT, EGT

%% Single-realization demo
H = rc(1,Ntx);
s = pskmod(randi([0 M-1],1,nSymShow),M,pi/4);
n = sqrt(10^(-snrDemo/10)/2)*(randn(1,nSymShow)+1j*randn(1,nSymShow));
yNo = (H*wNoBF(H))*s + n; yMRT = (H*wMRT(H))*s + n; yEGT = (H*wEGT(H))*s + n; yRaw = s + n;

k = 1:nSymShow;
Y = {s,n,yRaw,yNo,yMRT,yEGT};
T = {'Fig 10.1: Transmitted CSI-RS (real part)','Fig 10.2: Noise Signal (real part)', ...
     'Fig 10.3: Received Signal (s + n)','Fig 10.4: Received - No Beamforming', ...
     'Fig 10.5: Received - MRT Beamforming','Fig 10.6: Received - EGT Beamforming'};
figure('Name','Signals','Position',[80 80 1000 700]);
for i = 1:6
    subplot(3,2,i);
    if i == 2, plot(k,real(Y{i})); else, stem(k,real(Y{i}),'filled'); end
    grid on; title(T{i}); xlabel('Symbol'); if i == 1, ylabel('Amplitude'); end
end

figure('Name','Constellations','Position',[100 100 1000 330]);
ref = pskmod(0:M-1,M,pi/4);
yy = {yNo/(H*wNoBF(H)), yEGT/(H*wEGT(H)), yMRT/(H*wMRT(H))}; tt = {'No Beamforming','EGT','MRT'};
for i = 1:3
    subplot(1,3,i); plot(real(yy{i}),imag(yy{i}),'.','MarkerSize',12); hold on;
    plot(real(ref),imag(ref),'rx','MarkerSize',10,'LineWidth',2);
    grid on; axis equal; xlim([-2 2]); ylim([-2 2]); title(tt{i}); xlabel('In-phase'); ylabel('Quadrature');
end
sgtitle('Fig 10.7: Received Signal Constellation Diagram');

%% Monte Carlo: SER vs SNR   (rows of ser: NoBF, MRT, EGT)
ser = zeros(3,numel(snrRange));
for ii = 1:numel(snrRange)
    sigma2 = 10^(-snrRange(ii)/10);
    Hall = rc(nTrials,Ntx);
    idx  = randi([0 M-1],nTrials,nSymMC);
    sym  = pskmod(idx,M,pi/4);
    nz   = sqrt(sigma2/2)*(randn(nTrials,nSymMC)+1j*randn(nTrials,nSymMC));
    for j = 1:3
        g = G{j}(Hall);
        ser(j,ii) = mean(mean(pskdemod((g.*sym+nz)./g,M,pi/4) ~= idx));
    end
end
figure('Name','SER vs SNR'); hold on;
sty = {'k-o','r-^','b-s'}; for j = [1 3 2], semilogy(snrRange,ser(j,:),sty{j},'LineWidth',1.5); end
set(gca,'YScale','log'); grid on; xlabel('Transmit SNR (dB)'); ylabel('Symbol Error Rate');
title('Fig 10.8: SER vs SNR with CSI-RS Based Beamforming');
legend('No Beamforming','EGT','MRT','Location','southwest'); ylim([1e-4 1]);

%% Average received SNR comparison (NoBF, EGT, MRT)
Hall = rc(nTrials,Ntx);
avgSNR = 10*log10(mean(abs([G{1}(Hall) G{3}(Hall) G{2}(Hall)]).^2,1)/10^(-10/10));
figure('Name','Average SNR');
bar(avgSNR); grid on; set(gca,'XTickLabel',{'No BF','EGT','MRT'}); ylabel('Average Received SNR (dB)');
title('Fig 10.9: Average SNR Comparison (Tx SNR = 10 dB)');
text(1:3,avgSNR,compose('%.2f dB',avgSNR),'HorizontalAlignment','center','VerticalAlignment','bottom');
fprintf('Average SNR: NoBF = %.2f dB, EGT = %.2f dB, MRT = %.2f dB\n',avgSNR);
