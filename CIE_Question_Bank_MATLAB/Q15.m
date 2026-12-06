clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q15 (b)
Nfft = 64; cp = 16; nSym = 100; nTr = 10;
snr = 0:2:30; Ms = [4 16 64];
ber = zeros(3,numel(snr));
for m = 1:3
    M = Ms(m); kb = log2(M);
    for s = 1:numel(snr)
        nE = 0; nB = 0;
        for t = 1:nTr
            bits = randi([0 1],Nfft*nSym*kb,1);
            if M == 4
                tx = pskmod(bits,4,pi/4,'gray','InputType','bit');
            else
                tx = qammod(bits,M,'gray','InputType','bit','UnitAveragePower',true);
            end
            X = reshape(tx,Nfft,nSym);
            x = ifft(X)*sqrt(Nfft);
            x = [x(end-cp+1:end,:); x];
            rx = awgn(x(:),snr(s),'measured');
            R = reshape(rx,Nfft+cp,nSym);
            Y = fft(R(cp+1:end,:))/sqrt(Nfft);
            if M == 4
                bh = pskdemod(Y(:),4,pi/4,'gray','OutputType','bit');
            else
                bh = qamdemod(Y(:),M,'gray','OutputType','bit','UnitAveragePower',true);
            end
            nE = nE + sum(bh~=bits); nB = nB + numel(bits);
        end
        ber(m,s) = nE/nB;
    end
end
g = 10.^(snr/10);
th = [0.5*erfc(sqrt(g/2)); 3/8*erfc(sqrt(0.1*g)); 7/24*erfc(sqrt(g/42))];
figure;
semilogy(snr,max(ber.',1e-6),'-o','LineWidth',1.5); hold on;
semilogy(snr,th.','k--');
grid on; ylim([1e-6 1]); xlabel('SNR (dB)'); ylabel('BER'); title('OFDM : BER vs SNR (AWGN)');
legend('QPSK','16-QAM','64-QAM','Theory');
fprintf('SNR (dB): %s\n', mat2str(snr));
nm = {'QPSK','16-QAM','64-QAM'};
for m = 1:3, fprintf('%-7s BER: %s\n', nm{m}, mat2str(ber(m,:),3)); end
for m = 1:3, i = find(ber(m,:) <= 1e-3, 1); fprintf('%-7s needs about %d dB SNR for BER <= 1e-3\n', nm{m}, snr(i)); end
