clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q7 (b)
M = 64; name = '64-QAM';
rng(7);
k = log2(M);
Nfft = 64; cpLen = 16; nSym = 100;
snrList = [10 20 30];

bits = randi([0 1], Nfft*nSym*k, 1);
if M == 4
    sym = pskmod(bits, 4, pi/4, 'gray', 'InputType','bit');
else
    sym = qammod(bits, M, 'gray', 'InputType','bit', 'UnitAveragePower',true);
end
X = reshape(sym, Nfft, nSym);
x = ifft(X, Nfft)*sqrt(Nfft);
xcp = [x(end-cpLen+1:end,:); x];
tx = xcp(:);

figure('Position',[100 100 900 800]);
subplot(2,2,1); plot(real(sym), imag(sym), 'bo', 'MarkerFaceColor','b'); grid on; axis square;
xlim([-1.6 1.6]); ylim([-1.6 1.6]); xlabel('In-phase'); ylabel('Quadrature');
title(['Transmit constellation: ' name]);

for i = 1:numel(snrList)
    rx = awgn(tx, snrList(i), 'measured');
    R = reshape(rx, Nfft+cpLen, nSym);
    R = R(cpLen+1:end,:);
    Y = fft(R, Nfft)/sqrt(Nfft);
    if M == 4
        bh = pskdemod(Y(:), 4, pi/4, 'gray', 'OutputType','bit');
    else
        bh = qamdemod(Y(:), M, 'gray', 'OutputType','bit', 'UnitAveragePower',true);
    end
    ber = mean(bh ~= bits);
    evm = 100*sqrt(mean(abs(Y(:)-sym).^2)/mean(abs(sym).^2));
    fprintf('%s, SNR = %d dB: EVM = %.2f %%, BER = %.2e\n', name, snrList(i), evm, ber);

    subplot(2,2,i+1); plot(real(Y(:)), imag(Y(:)), 'r.'); hold on;
    plot(real(sym), imag(sym), 'ko', 'MarkerSize',6); grid on; axis square;
    xlim([-1.6 1.6]); ylim([-1.6 1.6]); xlabel('In-phase'); ylabel('Quadrature');
    title(sprintf('Received: %s, SNR = %d dB', name, snrList(i)));
end

figure;
plot(real(tx(1:3*(Nfft+cpLen))), 'b'); hold on; plot(imag(tx(1:3*(Nfft+cpLen))), 'r'); grid on;
xline((Nfft+cpLen)*(1:2)+0.5, 'k--', 'HandleVisibility','off');
xlabel('Sample index'); ylabel('Amplitude'); legend('Real','Imag');
title(['OFDM time-domain waveform (' name ', 3 symbols with CP)']);
