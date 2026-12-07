%  5G NR downlink: CSI-RS + data, 4x1 MIMO channel, AWGN, beamforming
clear; clc; close all; rng(5);
Nt = 4; Nf = 64; cp = 16; nData = 14; snr = 10; 
nAmp = sqrt(10^(-snr/10));
cn = @(a,b) (randn(a,b) + 1j*randn(a,b))/sqrt(2);

h = cn(1, Nt);

pilot = pskmod(randi([0 3], Nf, 1), 4, pi/4);
txCSI = zeros((Nf+cp)*Nt, Nt); 
for a = 1:Nt
    G = zeros(Nf, Nt); G(:,a) = pilot; % pilot only in symbol a
    x = ifft(G)*sqrt(Nf); % IFFT
    x = [x(end-cp+1:end,:); x]; % add cyclic prefix
    txCSI(:,a) = x(:);
end
rxCSI = txCSI*h.' + nAmp*cn(size(txCSI,1), 1); % through the channel + noise
%% 3. Channel estimation at the receiver
r = reshape(rxCSI, Nf+cp, Nt);
R = fft(r(cp+1:end,:))/sqrt(Nf); % remove CP, FFT
hEst = mean(R./pilot, 1); % divide by known pilot -> channel estimate (1 x Nt)
%% 4. Beamforming weights
wNo = ones(Nt,1)/sqrt(Nt); % no beamforming: equal weights, no phase alignment
wEGT = exp(-1j*angle(hEst.'))/sqrt(Nt); % EGT: equal amplitude, cancel each antenna's phase
wMRT = hEst'/norm(hEst); % MRT: conjugate of channel, normalised
W = [wNo wEGT wMRT];
%% 5. Data transmission (QPSK) with each weight vector
bits = randi([0 1], 2*Nf*nData, 1);
Xd = reshape(pskmod(bits, 4, pi/4, 'gray', 'InputType','bit'), Nf, nData);
noise = nAmp*cn((Nf+cp)*nData, 1);
for c = 1:3
    tx = zeros((Nf+cp)*nData, Nt);
    for a = 1:Nt
        x = ifft(W(a,c)*Xd)*sqrt(Nf); % weight the data on antenna a, then IFFT
        x = [x(end-cp+1:end,:); x]; % add cyclic prefix
        tx(:,a) = x(:);
    end
    rx{c} = tx*h.' + noise; % channel + noise
    if c == 1, tx1 = tx(:,1); end % transmitted signal of antenna 1
    r = reshape(rx{c}, Nf+cp, nData);
    Y = fft(r(cp+1:end,:))/sqrt(Nf); % receiver: remove CP, FFT
    symHat = Y/(hEst*W(:,c)); % divide by estimated effective channel
    bitsRx = pskdemod(symHat(:), 4, pi/4, 'gray', 'OutputType','bit');
    ber(c) = mean(bitsRx ~= bits);
end
fprintf('BER: no beamforming = %.4f | EGT = %.4f | MRT = %.4f\n', ber(1), ber(2), ber(3));
%% 6. Plots
k = 1:300;
sig = {real(tx1(k)), real(noise(k)), real(tx1(k)+noise(k)), ...
    real(rx{1}(k)), real(rx{2}(k)), real(rx{3}(k))};
ttl = {'1. Transmitted signal', '2. Noise signal', '3. Received signal (transmitted + noise)', ...
    '4. Received signal without beamforming', '5. Received signal with EGT beamforming', ...
    '6. Received signal with MRT beamforming'};
figure('Position', [100 80 1000 700]);
for p = 1:6
    subplot(3,2,p); plot(sig{p}); grid on; title(ttl{p}); xlabel('Sample'); ylabel('Amplitude');
end