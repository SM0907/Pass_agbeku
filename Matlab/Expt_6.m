%% EXPERIMENT 6: BER vs Eb/N0 for 1G-5G modulation schemes over AWGN
clear; clc; close all; rng(1);
Nbits = 1e5; Nbits = Nbits - mod(Nbits,12);
EbN0dB = 0:2:20; nS = numel(EbN0dB);
bits = randi([0 1],Nbits,1);
ber = zeros(6,nS);
names = {'AM (1G)','FM (1G)','GMSK (2G)','QPSK (3G)','16-QAM (4G)','64-QAM (5G)'};

sps = 32; fs = sps*1e3; fc = 8e3; mAM = 0.8; dev = 2e3; Ms = [4 16 64];
t = (0:Nbits*sps-1).'/fs; x = repelem(2*bits-1,sps);
cosc = cos(2*pi*fc*t); sinc_ = sin(2*pi*fc*t);

BT = 0.3; gsps = 8; tb = 16;
gp = {'BandwidthTimeProduct',BT,'PulseLength',4,'SamplesPerSymbol',gsps};
gmod   = comm.GMSKModulator('BitInput',true,gp{:});
gdemod = comm.GMSKDemodulator('BitOutput',true,gp{:},'TracebackDepth',tb);

for i = 1:nS
    EbN0 = EbN0dB(i); snr = EbN0 - 10*log10(sps/2);
    % 1G AM: DSB with carrier, noncoherent envelope detection
    r   = awgn((1+mAM*x).*cosc, snr, 'measured');
    env = hypot(sum(reshape(r.*cosc,sps,[]),1).', sum(reshape(r.*sinc_,sps,[]),1).');
    ber(1,i) = mean((env > sps/2) ~= bits);
    % 1G FM
    r = awgn(fmmod(x,fc,fs,dev), snr, 'measured');
    ber(2,i) = mean((sum(reshape(fmdemod(r,fc,fs,dev),sps,[]),1).' > 0) ~= bits);
    % 2G GMSK
    reset(gmod); reset(gdemod);
    d = gdemod(awgn(gmod(bits), EbN0-10*log10(gsps), 'measured'));
    ber(3,i) = mean(d(tb+1:end) ~= bits(1:end-tb));
    % 3G-5G QPSK / 16-QAM / 64-QAM
    for m = 1:3
        M = Ms(m); k = log2(M);
        rx = awgn(qammod(bits,M,'gray','InputType','bit','UnitAveragePower',true), EbN0+10*log10(k), 'measured');
        d  = qamdemod(rx,M,'gray','OutputType','bit','UnitAveragePower',true);
        ber(3+m,i) = mean(d ~= bits);
    end
end

%% Theory (AWGN, Gray coded)
EbN0 = 10.^(EbN0dB/10);
th = [qfunc(sqrt(2*EbN0)); (3/8)*erfc(sqrt(0.4*EbN0)); (7/24)*erfc(sqrt(EbN0/7))];

%% Plot
ber(ber==0) = NaN;
figure; hold on; grid on;
st = {'-o','-s','-^','-d','-v','-p'};
for k = 1:6, semilogy(EbN0dB, ber(k,:), st{k}, 'LineWidth',1.5); end
for k = 1:3, semilogy(EbN0dB, th(k,:), 'k--'); end
set(gca,'YScale','log'); ylim([1e-5 1]);
xlabel('SNR, E_b/N_0 (dB)'); ylabel('Bit Error Rate');
title('BER vs SNR: 1G (AM, FM) to 5G (64-QAM) over AWGN');
legend([names, {'Theory QPSK/16QAM/64QAM'}], 'Location','southwest');

%% Table: spectral efficiency and Eb/N0 needed for BER = 1e-3
se = [NaN NaN 1 2 4 6]; req = nan(1,6);
for k = 1:6
    ok = find(ber(k,:) <= 1e-3, 1);
    if ~isempty(ok), req(k) = EbN0dB(ok); end
end
disp(table(names(:), se(:), req(:), 'VariableNames', ...
    {'Scheme','Spectral_eff_bps_per_Hz','EbN0_dB_for_BER_1e3'}));
