clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q7 (b)
M = 64;

Nfft = 64; cp = 16; nSym = 100; kb = log2(M); snr = 20;
bits = randi([0 1],Nfft*nSym*kb,1);
if M == 4
    tx = pskmod(bits,4,pi/4,'gray','InputType','bit');
else
    tx = qammod(bits,M,'gray','InputType','bit','UnitAveragePower',true);
end
X  = reshape(tx,Nfft,nSym);
x  = ifft(X)*sqrt(Nfft);
x  = [x(end-cp+1:end,:); x];
rx = awgn(x(:),snr,'measured');
R  = reshape(rx,Nfft+cp,nSym);
Y  = fft(R(cp+1:end,:))/sqrt(Nfft);
if M == 4
    bh = pskdemod(Y(:),4,pi/4,'gray','OutputType','bit');
else
    bh = qamdemod(Y(:),M,'gray','OutputType','bit','UnitAveragePower',true);
end
ber = mean(bh~=bits);

figure;
subplot(1,2,1); plot(real(tx),imag(tx),'bo','MarkerFaceColor','b'); grid on; axis square;
xlabel('In-phase'); ylabel('Quadrature'); title(sprintf('Transmit constellation (%d-point)',M));
subplot(1,2,2); plot(real(Y(:)),imag(Y(:)),'r.'); grid on; axis square;
xlabel('In-phase'); ylabel('Quadrature'); title(sprintf('Received constellation, SNR = %d dB',snr));
xs = reshape(x(:,1:3),[],1);
figure; plot(real(xs),'b'); hold on; plot(imag(xs),'r'); grid on; legend('Real','Imag');
xlabel('Sample'); ylabel('Amplitude'); title('OFDM time-domain waveform (3 symbols, with CP)');

evm = 100*sqrt(mean(abs(Y(:)-tx).^2)/mean(abs(tx).^2));
papr = 10*log10(max(abs(x(:)).^2)/mean(abs(x(:)).^2));
fprintf('M = %d: bits/symbol = %d, BER at %d dB = %.2e, EVM = %.2f %%, PAPR = %.2f dB\n', M, kb, snr, ber, evm, papr);
