clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q1 (b)
rng(1);
N = 1e5;
EbN0dB = 0:2:20;
bits = randi([0 1], N, 1);
x = 10.^(EbN0dB/10);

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

figure;
semilogy(EbN0dB, max(berAM,5e-6), '-o', EbN0dB, max(berFM,5e-6), '-s', EbN0dB, max(berGMSK,5e-6), '-d', 'LineWidth',1.5);
grid on; ylim([1e-6 1]);
xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BER vs SNR: 1G (AM, FM) and 2G (GMSK)');
legend('1G AM','1G FM','2G GMSK','Location','southwest');

T = table(EbN0dB.', berAM.', berFM.', berGMSK.', 'VariableNames', {'EbN0_dB','AM','FM','GMSK'});
disp(T);
