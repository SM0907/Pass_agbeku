clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q16 (b)
Nfft = 64; cp = 16; nSym = 3; Ms = [4 16 64]; names = {'QPSK','16-QAM','64-QAM'};
figure;
for m = 1:3
    M = Ms(m); kb = log2(M);
    bits = randi([0 1],Nfft*nSym*kb,1);
    if M == 4
        tx = pskmod(bits,4,pi/4,'gray','InputType','bit');
    else
        tx = qammod(bits,M,'gray','InputType','bit','UnitAveragePower',true);
    end
    X = reshape(tx,Nfft,nSym);
    x = ifft(X)*sqrt(Nfft);
    xcp = [x(end-cp+1:end,:); x];
    subplot(3,2,2*m-1); plot(real(x(:)),'b'); hold on; plot(imag(x(:)),'r'); grid on;
    ylabel('Amplitude'); title([names{m} ' without CP']);
    subplot(3,2,2*m);   plot(real(xcp(:)),'b'); hold on; plot(imag(xcp(:)),'r'); grid on;
    title([names{m} ' with CP (' num2str(cp) ' samples)']);
    fprintf('%-7s mean power = %.3f, PAPR = %.2f dB\n', names{m}, mean(abs(x(:)).^2), 10*log10(max(abs(x(:)).^2)/mean(abs(x(:)).^2)));
end
subplot(3,2,5); xlabel('Sample index'); subplot(3,2,6); xlabel('Sample index'); legend('Real','Imag');
fprintf('CP overhead = %.1f %%\n', 100*cp/(Nfft+cp));
