%% EXPERIMENT 12: Point-to-point MISO-OFDM link with beamforming (16-QAM)
% Cases: 1 no steering | 2 ideal steering | 3 2-bit phase quantisation | 4 misaligned
% Toolbox: Communications Toolbox.
clear; clc; close all; rng(3);

%% Parameters and link budget
fc = 5.8e9; lambda = 3e8/fc; N = 8; d = lambda/2;
Pt = 9; Gt = 10^(-8/10); Rrx = 2750; thRx = 3;
BW = 20e6; NF = 10; Nfft = 64; Ncp = 16; nData = 50; Mqam = 16; k = log2(Mqam);
nFrames = 200; quantBits = 2; nSym = nData+1; frameLen = (Nfft+Ncp)*nSym;
sigma2 = 1.38e-23*290*BW*10^(NF/10);
pdp = [0.6 0.3 0.1];                                   % 3-tap Rayleigh profile
a = @(th) exp(1j*2*pi*d/lambda*(0:N-1).'*sind(th));    % ULA steering vector

%% Beamforming weights (columns = cases)
wIdeal = conj(a(thRx))/sqrt(N); step = 2*pi/2^quantBits;
W = [[1;zeros(N-1,1)], wIdeal, exp(1j*round(angle(wIdeal)/step)*step)/sqrt(N), conj(a(20))/sqrt(N)];
names = {'Without Beam Steering','With Ideal Beam Steering','2-bit Phase Quantisation','Misaligned Beam Steering'};
nCase = 4;

AF    = a(thRx).'*W;                                   % array factor towards Rx
Prx   = Pt*Gt*(lambda/(4*pi*Rrx))^2*abs(AF).^2;
SNRdB = 10*log10(Prx/sigma2); amp = sqrt(Prx/sigma2);

%% Monte Carlo
BER = zeros(1,nCase); rxStore = cell(1,nCase);
for ci = 1:nCase
    fprintf('\nSimulating: %s\n',names{ci});
    err = 0; rxAll = [];
    for frame = 1:nFrames
        bits  = randi([0 1],Nfft*k*nData,1);
        data  = reshape(qammod(bits,Mqam,'gray','InputType','bit','UnitAveragePower',true),Nfft,nData);
        pilot = qammod(randi([0 Mqam-1],Nfft,1),Mqam,'gray','UnitAveragePower',true);
        tx    = ifft([pilot data],Nfft,1)*sqrt(Nfft);
        txCP  = [tx(end-Ncp+1:end,:); tx];
        h     = sqrt(pdp(:)/2).*(randn(3,1)+1j*randn(3,1));
        rxFull = conv(txCP(:),h);
        r = amp(ci)*rxFull(1:frameLen) + (randn(frameLen,1)+1j*randn(frameLen,1))/sqrt(2);
        rM = reshape(r,Nfft+Ncp,nSym);
        Y  = fft(rM(Ncp+1:end,:),Nfft,1)/sqrt(Nfft);
        Hest = Y(:,1)./pilot; Hest(abs(Hest)<1e-8) = 1e-8;             % LS estimate
        Yeq  = Y(:,2:end)./Hest;                                       % one-tap FDE
        bitsRx = qamdemod(Yeq(:),Mqam,'gray','OutputType','bit','UnitAveragePower',true);
        err = err + sum(bitsRx(:) ~= bits);
        if frame <= 10, rxAll = [rxAll; Yeq(:)]; end %#ok<AGROW>
    end
    BER(ci) = err/(nFrames*Nfft*k*nData); rxStore{ci} = rxAll;
    fprintf('Received SNR = %.2f dB\nBER = %.6g\n',SNRdB(ci),BER(ci));
end

disp(' '); disp('========== EXPERIMENT 12 RESULTS ==========');
disp(table(names(:),SNRdB(:),BER(:),'VariableNames',{'Beamforming_Case','Received_SNR_dB','BER'}));

%% Constellations
ref = qammod(0:Mqam-1,Mqam,'gray','UnitAveragePower',true);
ttl = @(c) sprintf('%s\nSNR = %.2f dB, BER = %.4g',names{c},SNRdB(c),BER(c));
files = {'Constellation_Without_Beamforming.png','Constellation_With_Beamforming.png'};
for c = 1:2
    figure('Name',names{c});
    con(rxStore{c},ref,ttl(c));
    exportgraphics(gcf,files{c},'Resolution',600);
end
figure('Name','Constellation Comparison');
for c = 1:nCase, subplot(2,2,c); con(rxStore{c},ref,ttl(c)); end
sgtitle('16-QAM Constellation Comparison');
exportgraphics(gcf,'All_Constellations.png','Resolution',600);

%% Array gain
fprintf('\n========== ARRAY GAIN ==========\n');
for c = 1:nCase, fprintf('%s: %.2f dB\n',names{c},20*log10(abs(AF(c)))); end
fprintf('\nSimulation completed successfully.\n');

%% Local function
function con(rx,ref,ttl)
    plot(real(rx),imag(rx),'.'); hold on; plot(real(ref),imag(ref),'o');
    grid on; axis square; xlim([-1.8 1.8]); ylim([-1.8 1.8]);
    xlabel('In-phase Amplitude'); ylabel('Quadrature Amplitude'); title(ttl);
end