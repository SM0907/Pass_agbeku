clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q20 (b)
bfmode = 'none';

Nt = 4; Nr = 2; snrDB = 10; sig2 = 10^(-snrDB/10);
nRep = 16; nD = 64;
P = exp(-1j*2*pi*(0:Nt-1)'*(0:Nt-1)/Nt);

H = (randn(Nr,Nt)+1j*randn(Nr,Nt))/sqrt(2);
Hest = zeros(Nr,Nt);
for b = 1:nRep
    s  = exp(1j*(pi/4+pi/2*randi([0 3])));
    Nz = sqrt(sig2/2)*(randn(Nr,Nt)+1j*randn(Nr,Nt));
    Yp = H*(s*P) + Nz;
    Hest = Hest + (Yp*P'/Nt)*conj(s)/nRep;
end
fprintf('Channel estimation NMSE = %.1f dB\n', 10*log10(norm(H-Hest,'fro')^2/norm(H,'fro')^2));

[~,~,V] = svd(Hest); wm = V(:,1);
w0 = ones(Nt,1)/sqrt(Nt);
wM = wm;
wE = exp(1j*angle(wm))/sqrt(Nt);
if strcmp(bfmode,'mrt'), w = wM; elseif strcmp(bfmode,'egt'), w = wE; else, w = w0; end

d  = randi([0 3],1,nD);  x = pskmod(d,4,pi/4,'gray');
n  = sqrt(sig2/2)*(randn(Nr,nD)+1j*randn(Nr,nD));
yNo = H*(w0*x) + n;  yBF = H*(w*x) + n;
gNo = Hest*w0;       gBF = Hest*w;
eqNo = gNo'*yNo/norm(gNo);   eqBF = gBF'*yBF/norm(gBF);

k = 1:nD;
figure;
subplot(5,1,1); plot(k,real(x),'b'); grid on; ylabel('Amp'); title('Transmitted signal (real part)');
subplot(5,1,2); plot(k,real(n(1,:)),'Color',[0.5 0.5 0.5]); grid on; ylabel('Amp'); title('Noise signal (Rx antenna 1)');
subplot(5,1,3); plot(k,real(yNo(1,:)),'r'); grid on; ylabel('Amp'); title('Received signal (Rx antenna 1)');
subplot(5,1,4); plot(k,real(eqNo),'g'); grid on; ylabel('Amp'); title('Received signal without beamforming');
if ~strcmp(bfmode,'none')
    subplot(5,1,5); plot(k,real(eqBF),'m'); grid on; ylabel('Amp'); xlabel('Symbol index');
    title(['Received signal with ' upper(bfmode) ' beamforming']);
end

snr = 0:2:20; nR = 1000; nS = 20; ser = zeros(3,numel(snr)); avg = ser;
for i = 1:numel(snr)
    s2 = 10^(-snr(i)/10);
    for r = 1:nR
        Hh = (randn(Nr,Nt)+1j*randn(Nr,Nt))/sqrt(2);
        He = Hh + sqrt(s2/(2*nRep))*(randn(Nr,Nt)+1j*randn(Nr,Nt));
        [~,~,Vv] = svd(He); wmm = Vv(:,1);
        Wr = [ones(Nt,1)/sqrt(Nt), wmm, exp(1j*angle(wmm))/sqrt(Nt)];
        dd = randi([0 3],1,nS); xx = pskmod(dd,4,pi/4,'gray');
        nz = sqrt(s2/2)*(randn(Nr,nS)+1j*randn(Nr,nS));
        for b = 1:3
            g = Hh*Wr(:,b); ge = He*Wr(:,b);
            xh = ge'*(g*xx+nz)/norm(ge)^2;
            ser(b,i) = ser(b,i) + sum(pskdemod(xh,4,pi/4,'gray')~=dd);
            avg(b,i) = avg(b,i) + norm(g)^2/s2;
        end
    end
end
ser = ser/(nR*nS); avg = 10*log10(avg/nR);
figure; semilogy(snr,max(ser.',1e-5),'-o','LineWidth',1.5); grid on;
xlabel('SNR (dB)'); ylabel('SER'); title('SER vs SNR with CSI-RS based beamforming'); legend('No BF','MRT','EGT');
j = find(snr==10);
figure; bar(avg(:,j)); set(gca,'XTickLabel',{'No BF','MRT','EGT'}); grid on;
ylabel('Average SNR (dB)'); title('Average SNR comparison at 10 dB transmit SNR');
fprintf('Average SNR at 10 dB: NoBF %.2f dB | MRT %.2f dB | EGT %.2f dB\n', avg(1,j), avg(2,j), avg(3,j));
