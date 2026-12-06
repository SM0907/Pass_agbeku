clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q16 (b)
rng(7);
Nfft = 64; cpLen = 16; nSym = 3;
Ms = [4 16 64];
names = {'QPSK','16-QAM','64-QAM'};

figure('Position',[100 100 1100 750]);
for m = 1:3
    M = Ms(m); k = log2(M);
    bits = randi([0 1], Nfft*nSym*k, 1);
    if M == 4
        sym = pskmod(bits, 4, pi/4, 'gray', 'InputType','bit');
    else
        sym = qammod(bits, M, 'gray', 'InputType','bit', 'UnitAveragePower',true);
    end
    X = reshape(sym, Nfft, nSym);
    x = ifft(X, Nfft)*sqrt(Nfft);
    xcp = [x(end-cpLen+1:end,:); x];

    subplot(3,2,2*m-1);
    plot(real(x(:)), 'b'); hold on; plot(imag(x(:)), 'r'); grid on;
    xline(Nfft*(1:nSym-1)+0.5, 'k--');
    title([names{m} ' without CP']); ylabel('Amplitude');

    subplot(3,2,2*m);
    plot(real(xcp(:)), 'b'); hold on; plot(imag(xcp(:)), 'r'); grid on;
    xline((Nfft+cpLen)*(1:nSym-1)+0.5, 'k--');
    title(sprintf('%s with CP (%d samples)', names{m}, cpLen));

    papr = 10*log10(max(abs(x(:)).^2)/mean(abs(x(:)).^2));
    fprintf('%-7s: samples without CP = %d, with CP = %d, PAPR = %.2f dB\n', names{m}, numel(x), numel(xcp), papr);
end
subplot(3,2,5); xlabel('Sample index');
subplot(3,2,6); xlabel('Sample index'); legend('Real','Imag');
fprintf('CP overhead = %.1f %%\n', 100*cpLen/(Nfft+cpLen));
