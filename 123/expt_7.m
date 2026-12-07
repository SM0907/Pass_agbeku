
%% EXPERIMENT 7: OFDM with QPSK, 16-QAM, 64-QAM over AWGN
clear; clc; close all;
rng(1);

N = 64;
cp = 16;
ns = 200;
SNR = 0:2:40;
nT = 20;

M = [4 16 64];
names = {'QPSK','16-QAM','64-QAM'};

ber = zeros(3,length(SNR));

%% 1. Transmitted and received constellations
figure;

for k = 1:3

    bits = randi([0 1],N*ns*log2(M(k)),1);

    tx = qammod(bits,M(k),'gray', ...
        'InputType','bit','UnitAveragePower',true);

    rx = ofdmLink(bits,M(k),N,cp,20);

    subplot(2,3,k);
    plot(tx,'b.');
    title(['Transmit ' names{k}]);
    grid on; axis equal;
    xlabel('I'); ylabel('Q');

    subplot(2,3,k+3);
    plot(rx,'r.');
    title(['Receive ' names{k}]);
    grid on; axis equal;
    xlabel('I'); ylabel('Q');

end

%% 2. OFDM time-domain waveform with and without CP
bits = randi([0 1],N*12,1);

tx = qammod(bits,16,'gray','InputType','bit', ...
    'UnitAveragePower',true);

x = ifft(reshape(tx,N,3),N);

xcp = [x(end-cp+1:end,:); x];

figure;

subplot(2,1,1);
plot(abs(x(:)));
grid on;
title('OFDM without Cyclic Prefix');
xlabel('Sample');
ylabel('Amplitude');

subplot(2,1,2);
plot(abs(xcp(:)));
grid on;
title('OFDM with Cyclic Prefix');
xlabel('Sample');
ylabel('Amplitude');

%% 3. BER vs SNR
for k = 1:3

    for i = 1:length(SNR)

        for j = 1:nT

            bits = randi([0 1],N*ns*log2(M(k)),1);

            [rx,detected] = ofdmLink(bits,M(k),N,cp,SNR(i));

            ber(k,i) = ber(k,i) + mean(bits~=detected)/nT;

        end
    end
end

ber(ber==0) = NaN;

figure;
semilogy(SNR,ber','LineWidth',1.5);
grid on;
ylim([1e-6 1]);
xlabel('SNR (dB)');
ylabel('BER');
title('BER vs SNR for OFDM');
legend(names,'Location','southwest');

%% 4. Effect of CP in multipath channel
h = [1 0 0.5 0.3];
M = 16;
ns = 500;

bits = randi([0 1],N*ns*4,1);

tx = qammod(bits,M,'gray','InputType','bit', ...
    'UnitAveragePower',true);

x = ifft(reshape(tx,N,ns),N);

% Channel frequency response (N x 1 column vector)
H = fft(h,N).';

% With CP
xcp = [x(end-cp+1:end,:); x];

y1 = filter(h,1,xcp(:));
y1 = awgn(y1,30,'measured');
y1 = reshape(y1,N+cp,ns);

% Remove CP and perform FFT
Y1 = fft(y1(cp+1:end,:),N,1);
Y1 = Y1 ./ H;

% Without CP
y2 = filter(h,1,x(:));
y2 = awgn(y2,30,'measured');
y2 = reshape(y2,N,ns);

% Perform FFT and equalization
Y2 = fft(y2,N,1);
Y2 = Y2 ./ H;

% QAM demodulation
b1 = qamdemod(Y1(:),M,'gray','OutputType','bit', ...
    'UnitAveragePower',true);

b2 = qamdemod(Y2(:),M,'gray','OutputType','bit', ...
    'UnitAveragePower',true);

fprintf('\nBER with CP = %g\n',mean(bits~=b1));
fprintf('BER without CP = %g\n',mean(bits~=b2));

%% 5. Constellation comparison in multipath
figure;

subplot(1,2,1);
plot(Y1(:),'b.');
grid on; axis equal;
title('With CP');
xlabel('I'); ylabel('Q');

subplot(1,2,2);
plot(Y2(:),'r.');
grid on; axis equal;
title('Without CP');
xlabel('I'); ylabel('Q');

%% OFDM function
function [rx,bitsOut] = ofdmLink(bits,M,N,cp,SNR)

    % QAM modulation
    tx = qammod(bits,M,'gray','InputType','bit', ...
        'UnitAveragePower',true);

    % IFFT and CP addition
    x = ifft(reshape(tx,N,[]),N);
    xcp = [x(end-cp+1:end,:); x];

    % AWGN channel
    y = awgn(xcp(:),SNR,'measured');
    y = reshape(y,N+cp,[]);

    % CP removal and FFT
    y = y(cp+1:end,:);
    rx = fft(y,N);
    rx = rx(:);

    % QAM demodulation
    bitsOut = qamdemod(rx,M,'gray','OutputType','bit', ...
        'UnitAveragePower',true);

end
