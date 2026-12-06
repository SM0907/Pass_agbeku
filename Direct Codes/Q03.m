clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q3 (b)
rng(1);
N = 1e5;
EbN0dB = 0:2:20;
bits = randi([0 1], N, 1);
x = 10.^(EbN0dB/10);
Ms = [4 16];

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
semilogy(EbN0dB, max(berQAM(1,:),5e-6), '-o', EbN0dB, max(berQAM(2,:),5e-6), '-s', 'LineWidth',1.5); hold on;
semilogy(EbN0dB, thQPSK, 'k--', EbN0dB, th16, 'k:');
grid on; ylim([1e-6 1]);
xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BER vs SNR: 3G (QPSK) and 4G (16-QAM)');
legend('3G QPSK','4G 16-QAM','QPSK theory','16-QAM theory','Location','southwest');

T = table(EbN0dB.', berQAM(1,:).', thQPSK.', berQAM(2,:).', th16.', ...
    'VariableNames', {'EbN0_dB','QPSK','QPSK_theory','QAM16','QAM16_theory'});
disp(T);
