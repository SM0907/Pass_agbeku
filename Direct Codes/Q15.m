clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q15 (b)
rng(7);
Nfft = 64; cpLen = 16; nSym = 100; nTrials = 10;
snrDB = 0:2:30;
Ms = [4 16 64];
names = {'QPSK','16-QAM','64-QAM'};
ber = zeros(numel(Ms), numel(snrDB));

for m = 1:numel(Ms)
    M = Ms(m); k = log2(M);
    for s = 1:numel(snrDB)
        nErr = 0; nBits = 0;
        for t = 1:nTrials
            bits = randi([0 1], nSym*Nfft*k, 1);
            if M == 4
                sym = pskmod(bits, 4, pi/4, 'gray', 'InputType','bit');
            else
                sym = qammod(bits, M, 'gray', 'InputType','bit', 'UnitAveragePower',true);
            end
            X = reshape(sym, Nfft, nSym);
            x = ifft(X, Nfft)*sqrt(Nfft);
            xcp = [x(end-cpLen+1:end,:); x];
            rx = awgn(xcp(:), snrDB(s), 'measured');
            R = reshape(rx, Nfft+cpLen, nSym);
            R = R(cpLen+1:end,:);
            Y = fft(R, Nfft)/sqrt(Nfft);
            if M == 4
                bh = pskdemod(Y(:), 4, pi/4, 'gray', 'OutputType','bit');
            else
                bh = qamdemod(Y(:), M, 'gray', 'OutputType','bit', 'UnitAveragePower',true);
            end
            nErr = nErr + sum(bh ~= bits);
            nBits = nBits + numel(bits);
        end
        ber(m,s) = nErr/nBits;
    end
end

g = 10.^(snrDB/10);
th = [0.5*erfc(sqrt(g/2)); (3/8)*erfc(sqrt(0.1*g)); (7/24)*erfc(sqrt(g/42))];

figure;
semilogy(snrDB, max(ber(1,:),1e-7), '-o', snrDB, max(ber(2,:),1e-7), '-s', snrDB, max(ber(3,:),1e-7), '-^', 'LineWidth',1.5); hold on;
semilogy(snrDB, th(1,:), 'k--', snrDB, th(2,:), 'k--', snrDB, th(3,:), 'k--', 'HandleVisibility','off');
grid on; ylim([1e-7 1]);
xlabel('SNR (dB)'); ylabel('BER');
title('BER vs SNR for OFDM with QPSK, 16-QAM and 64-QAM (AWGN)');
legend(names, 'Location','southwest');

T = array2table([snrDB.' ber.'], 'VariableNames', {'SNR_dB','QPSK','QAM16','QAM64'});
disp(T);
