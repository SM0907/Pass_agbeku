
%% EXPERIMENT 6: BER vs Eb/N0 for 1G-5G
clear; clc; close all;
rng(1);

N = 12000;
EbN0 = 0:2:20;
ber = zeros(6,length(EbN0));

names = {'AM','FM','GMSK','QPSK','16-QAM','64-QAM'};

sps = 32;
fs = 32000;
fc = 8000;
dev = 2000;

bits = randi([0 1],N,1);
x = repelem(2*bits-1,sps);

t = (0:length(x)-1)'/fs;
c = cos(2*pi*fc*t);

% GMSK initialization
gm = comm.GMSKModulator('BitInput',true);
gd = comm.GMSKDemodulator('BitOutput',true);

for i = 1:length(EbN0)

    snr = EbN0(i)-10*log10(sps/2);

    % 1. AM
    tx = (1+0.8*x).*c;
    rx = awgn(tx,snr,'measured');
    rx = reshape(rx,sps,[]);
    detected = mean(rx.*reshape(c,sps,[]),1)>0.5;
    ber(1,i) = mean(detected'~=bits);

    % 2. FM
    tx = fmmod(x,fc,fs,dev);
    rx = awgn(tx,snr,'measured');
    y = fmdemod(rx,fc,fs,dev);
    detected = mean(reshape(y,sps,[]),1)>0;
    ber(2,i) = mean(detected'~=bits);

    % 3. GMSK
    reset(gm);
    reset(gd);
    tx = gm(bits);
    rx = awgn(tx,EbN0(i)-10*log10(8),'measured');
    detected = gd(rx);
    ber(3,i) = mean(detected(17:end)~=bits(1:end-16));

    % 4. QPSK, 5. 16-QAM, 6. 64-QAM
    M = [4 16 64];

    for k = 1:3
        tx = qammod(bits,M(k),'gray', ...
            'InputType','bit','UnitAveragePower',true);

        rx = awgn(tx,EbN0(i)+10*log10(log2(M(k))),'measured');

        detected = qamdemod(rx,M(k),'gray', ...
            'OutputType','bit','UnitAveragePower',true);

        ber(k+3,i) = mean(detected~=bits);
    end
end

% Plot BER
ber(ber==0)=NaN;

semilogy(EbN0,ber','LineWidth',1.5);
grid on;
xlabel('E_b/N_0 (dB)');
ylabel('Bit Error Rate');
title('BER Comparison of 1G to 5G Modulation');
legend(names,'Location','southwest');
ylim([1e-5 1]);
