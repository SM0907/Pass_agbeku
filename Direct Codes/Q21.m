clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q21 (b)
rng(10);
Ntx = 4; Nrx = 2;
nPilot = 64;
snrDB = 10;
sigma2 = 10^(-snrDB/10);

H = (randn(Nrx,Ntx) + 1j*randn(Nrx,Ntx))/sqrt(2);
bits = randi([0 1], 2*nPilot, 1);
s = pskmod(bits, 4, pi/4, 'gray', 'InputType','bit').';

Xcsi = diag(s(1:Ntx));
Ycsi = H*Xcsi + sqrt(sigma2/2)*(randn(Nrx,Ntx) + 1j*randn(Nrx,Ntx));
Hest = Ycsi / Xcsi;
fprintf('Channel estimation error (CSI-RS, LS): %.2f %%\n', 100*norm(Hest-H,'fro')/norm(H,'fro'));

[~,~,V] = svd(Hest);
wNoBF = ones(Ntx,1)/sqrt(Ntx);
wMRT = V(:,1);
wEGT = exp(1j*angle(wMRT))/sqrt(Ntx);
w = wEGT;

n = sqrt(sigma2/2)*(randn(Nrx,nPilot) + 1j*randn(Nrx,nPilot));
y = H*w*s + n;
g = Hest*w;
z = (g'*y)/norm(g);
sh = (g'*y)/norm(g)^2;

figure('Position',[100 100 900 750]);
subplot(4,1,1); plot(real(s), 'b'); grid on; title('Transmitted signal (CSI-RS, real part)'); ylabel('Amp');
subplot(4,1,2); plot(real(n(1,:)), 'Color',[0.5 0.5 0.5]); grid on; title(sprintf('Noise signal (Rx antenna 1, SNR = %d dB)', snrDB)); ylabel('Amp');
subplot(4,1,3); plot(real(y(1,:)), 'r'); grid on; title('Received signal (Rx antenna 1)'); ylabel('Amp');
subplot(4,1,4); plot(real(z), 'Color',[0.93 0.69 0.13]); grid on; title('Received signal with EGT beamforming'); ylabel('Amp'); xlabel('Symbol index');

figure;
plot(real(sh), imag(sh), '.', 'Color',[0.93 0.69 0.13], 'MarkerSize',12); hold on;
plot(real(s), imag(s), 'ko', 'MarkerSize',8); grid on; axis square; xlim([-2 2]); ylim([-2 2]);
xlabel('In-phase'); ylabel('Quadrature'); title('Constellation: EGT beamforming');

nReal = 2000; acc = zeros(1,3);
for r = 1:nReal
    Hr = (randn(Nrx,Ntx) + 1j*randn(Nrx,Ntx))/sqrt(2);
    [~,~,Vr] = svd(Hr);
    acc = acc + [norm(Hr*wNoBF)^2, norm(Hr*Vr(:,1))^2, norm(Hr*exp(1j*angle(Vr(:,1)))/sqrt(Ntx))^2];
end
avgSNR = 10*log10(acc/nReal/sigma2);

figure;
bar(avgSNR); grid on; set(gca, 'XTickLabel', {'No BF','MRT','EGT'});
ylabel('Average SNR (dB)'); title(sprintf('Average SNR comparison (transmit SNR = %d dB)', snrDB));
fprintf('Average SNR: No BF %.2f dB | MRT %.2f dB | EGT %.2f dB\n', avgSNR);
