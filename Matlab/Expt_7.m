%% EXPERIMENT 7: OFDM with QPSK, 16-QAM, 64-QAM over AWGN
clear; clc; close all; rng(1);
N = 64; cpLen = 16; nSym = 200; snrdB = 0:2:40; nTrial = 20;
Ms = [4 16 64]; names = {'QPSK','16-QAM','64-QAM'}; snrConst = 20;

%% Transmit constellations
figure('Name','Transmit constellations');
for m = 1:3
    s = mapSym(randi([0 1],N*nSym*log2(Ms(m)),1), Ms(m));
    subplot(1,3,m); plot(real(s),imag(s),'b.'); grid on; axis equal;
    title(['Transmit ' names{m}]); xlabel('I'); ylabel('Q');
end

%% Time-domain waveform (16-QAM, 3 symbols) with / without CP
x   = ifft(reshape(mapSym(randi([0 1],N*3*4,1),16),N,3),N);
xcp = [x(end-cpLen+1:end,:); x];
figure('Name','OFDM time-domain waveforms');
subplot(2,1,1); plot(abs(x(:)),'LineWidth',1.1); grid on;
title('OFDM waveform without CP'); xlabel('Sample'); ylabel('|x[n]|');
subplot(2,1,2); plot(abs(xcp(:)),'r','LineWidth',1.1); grid on; hold on;
title(sprintf('OFDM waveform with CP (%d samples)',cpLen)); xlabel('Sample'); ylabel('|x[n]|');
for q = 0:3, xline(q*(N+cpLen)+0.5,'k--'); end

%% Received constellations
figure('Name','Received constellations');
for m = 1:3
    rx = ofdmLink(randi([0 1],N*nSym*log2(Ms(m)),1), Ms(m), N, cpLen, snrConst);
    subplot(1,3,m); plot(real(rx),imag(rx),'r.'); grid on; axis equal;
    title(sprintf('Rx %s @ %d dB',names{m},snrConst)); xlabel('I'); ylabel('Q');
end

%% BER vs SNR (Monte Carlo)
ber = zeros(3,numel(snrdB));
for m = 1:3
    for i = 1:numel(snrdB)
        e = 0;
        for t = 1:nTrial
            b = randi([0 1],N*nSym*log2(Ms(m)),1);
            [~,bh] = ofdmLink(b,Ms(m),N,cpLen,snrdB(i));
            e = e + mean(b ~= bh);
        end
        ber(m,i) = e/nTrial;
    end
    fprintf('%s done\n',names{m});
end
ber(ber==0) = NaN;
figure('Name','BER vs SNR');
semilogy(snrdB,ber(1,:),'-o',snrdB,ber(2,:),'-s',snrdB,ber(3,:),'-^','LineWidth',1.5);
grid on; ylim([1e-6 1]); xlabel('SNR (dB)'); ylabel('BER');
title('BER vs SNR for OFDM with different modulation schemes'); legend(names,'Location','southwest');

%% Effect of CP over multipath (16-QAM, one-tap equalizer)
h = [1 0 0.5 0.3]; M = 16; snr = 30; nS = 500;
b = randi([0 1],N*nS*4,1);
x = ifft(reshape(mapSym(b,M),N,nS),N);
H = fft(h(:),N);
xc = [x(end-cpLen+1:end,:); x];
y  = reshape(awgn(filter(h,1,xc(:)),snr,'measured'),N+cpLen,nS);
Yc = fft(y(cpLen+1:end,:),N)./H;                                   % with CP
Yn = fft(reshape(awgn(filter(h,1,x(:)),snr,'measured'),N,nS),N)./H; % without CP
fprintf('\nMultipath (16-QAM, %d dB): BER with CP = %.4g, without CP = %.4g\n', snr, ...
        mean(demapSym(Yc(:),M)~=b), mean(demapSym(Yn(:),M)~=b));
figure('Name','CP effect over multipath');
Y = {Yc,Yn}; c = 'br'; tt = {'With CP','Without CP (ISI/ICI)'};
for i = 1:2
    subplot(1,2,i); plot(real(Y{i}(:)),imag(Y{i}(:)),[c(i) '.']); axis equal; grid on; title(tt{i});
end

%% ---------------- Local functions ----------------
function s = mapSym(b,M)
    if M == 4, s = pskmod(b,4,pi/4,'gray','InputType','bit');
    else,      s = qammod(b,M,'gray','InputType','bit','UnitAveragePower',true); end
end
function b = demapSym(s,M)
    if M == 4, b = pskdemod(s,4,pi/4,'gray','OutputType','bit');
    else,      b = qamdemod(s,M,'gray','OutputType','bit','UnitAveragePower',true); end
end
function [rxSym,bitsHat] = ofdmLink(bits,M,N,cp,snr)
    x   = ifft(reshape(mapSym(bits,M),N,[]),N);
    xcp = [x(end-cp+1:end,:); x];
    r   = reshape(awgn(xcp(:),snr,'measured'),N+cp,[]);
    Y   = fft(r(cp+1:end,:),N);
    rxSym = Y(:); bitsHat = demapSym(rxSym,M);
end
