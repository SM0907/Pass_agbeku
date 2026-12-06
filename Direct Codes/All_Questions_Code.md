# EC372IA LAB CIE Question Bank - MATLAB code

One script per question (`Q01.m` ... `Q26.m`). Hardware (klystron, horn, radar) and ANSYS HFSS parts have no MATLAB code; only the MATLAB parts are given. Q25 and Q26 have MATLAB in both parts.

---

## Q1

**(a)** Using a reflex klystron source operating in the X-band, study the mode curves and determine the relationship between repeller voltage and output power. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Using MATLAB, study the evolution of digital modulation schemes 1G and 2G, analyze and compare their BER performance.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q1 (b)
rng(1);
N = 1e5;
EbN0dB = 0:2:20;
bits = randi([0 1], N, 1);
x = 10.^(EbN0dB/10);

sps = 8;
m = repelem(2*bits-1, sps);
t = (0:N*sps-1).';
sAM = (1 + 0.5*m) .* cos(2*pi*0.25*t);
sFM = exp(1j*2*pi*0.0625*cumsum(m));
gmod = comm.GMSKModulator('BitInput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps);
gdemod = comm.GMSKDemodulator('BitOutput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps,'TracebackDepth',16);
sG = gmod(bits);
EbAM = sum(sAM.^2)/N;
EbFM = sum(abs(sFM).^2)/N;
EbG = sum(abs(sG).^2)/N;

berAM = zeros(size(EbN0dB)); berFM = zeros(size(EbN0dB)); berGMSK = zeros(size(EbN0dB));
for k = 1:numel(EbN0dB)
    EbN0 = 10^(EbN0dB(k)/10);

    N0 = EbAM/EbN0;
    r = sAM + sqrt(N0/2)*randn(size(sAM));
    env = mean(reshape(abs(hilbert(r)), sps, []), 1).';
    berAM(k) = mean((env > 1) ~= bits);

    N0 = EbFM/EbN0;
    r = sFM + sqrt(N0/2)*(randn(size(sFM)) + 1j*randn(size(sFM)));
    dph = angle(r(2:end) .* conj(r(1:end-1)));
    dph = [dph; dph(end)];
    berFM(k) = mean((mean(reshape(dph, sps, []), 1).' > 0) ~= bits);

    N0 = EbG/EbN0;
    r = sG + sqrt(N0/2)*(randn(size(sG)) + 1j*randn(size(sG)));
    bh = gdemod(r); release(gdemod);
    berGMSK(k) = mean(bh(17:end) ~= bits(1:end-16));
end

figure;
semilogy(EbN0dB, max(berAM,5e-6), '-o', EbN0dB, max(berFM,5e-6), '-s', EbN0dB, max(berGMSK,5e-6), '-d', 'LineWidth',1.5);
grid on; ylim([1e-6 1]);
xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BER vs SNR: 1G (AM, FM) and 2G (GMSK)');
legend('1G AM','1G FM','2G GMSK','Location','southwest');

T = table(EbN0dB.', berAM.', berFM.', berGMSK.', 'VariableNames', {'EbN0_dB','AM','FM','GMSK'});
disp(T);
```

---

## Q2

**(a)** Measure the radiation characteristics of a pyramidal horn antenna in the E plane. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Using MATLAB, study the evolution of digital modulation schemes 3G and 4G, analyze and compare their BER performance.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q2 (b)
rng(1);
N = 1e5;
EbN0dB = 0:2:20;
bits = randi([0 1], N, 1);
x = 10.^(EbN0dB/10);
Ms = [4 16];

berQAM = zeros(numel(Ms), numel(EbN0dB));
for i = 1:numel(Ms)
    M = Ms(i); k = log2(M);
    b = bits(1:floor(N/k)*k);
    tx = qammod(b, M, 'gray', 'InputType','bit', 'UnitAveragePower',true);
    for j = 1:numel(EbN0dB)
        N0 = 1/(k*x(j));
        rx = tx + sqrt(N0/2)*(randn(size(tx)) + 1j*randn(size(tx)));
        bh = qamdemod(rx, M, 'gray', 'OutputType','bit', 'UnitAveragePower',true);
        berQAM(i,j) = mean(bh ~= b);
    end
end
thQPSK = 0.5*erfc(sqrt(x));
th16 = (3/8)*erfc(sqrt(0.4*x));
th64 = (7/24)*erfc(sqrt(x/7));

figure;
semilogy(EbN0dB, max(berQAM(1,:),5e-6), '-o', EbN0dB, max(berQAM(2,:),5e-6), '-s', 'LineWidth',1.5); hold on;
semilogy(EbN0dB, thQPSK, 'k--', EbN0dB, th16, 'k:');
grid on; ylim([1e-6 1]);
xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BER vs SNR: 3G (QPSK) and 4G (16-QAM)');
legend('3G QPSK','4G 16-QAM','QPSK theory','16-QAM theory','Location','southwest');

T = table(EbN0dB.', berQAM(1,:).', thQPSK.', berQAM(2,:).', th16.', ...
    'VariableNames', {'EbN0_dB','QPSK','QPSK_theory','QAM16','QAM16_theory'});
disp(T);
```

---

## Q3

**(a)** Measure the radiation characteristics of a pyramidal horn antenna in the H plane. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Using MATLAB, study the evolution of digital modulation schemes 3G and 4G, analyze and compare their BER performance.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q3 (b)
rng(1);
N = 1e5;
EbN0dB = 0:2:20;
bits = randi([0 1], N, 1);
x = 10.^(EbN0dB/10);
Ms = [4 16];

berQAM = zeros(numel(Ms), numel(EbN0dB));
for i = 1:numel(Ms)
    M = Ms(i); k = log2(M);
    b = bits(1:floor(N/k)*k);
    tx = qammod(b, M, 'gray', 'InputType','bit', 'UnitAveragePower',true);
    for j = 1:numel(EbN0dB)
        N0 = 1/(k*x(j));
        rx = tx + sqrt(N0/2)*(randn(size(tx)) + 1j*randn(size(tx)));
        bh = qamdemod(rx, M, 'gray', 'OutputType','bit', 'UnitAveragePower',true);
        berQAM(i,j) = mean(bh ~= b);
    end
end
thQPSK = 0.5*erfc(sqrt(x));
th16 = (3/8)*erfc(sqrt(0.4*x));
th64 = (7/24)*erfc(sqrt(x/7));

figure;
semilogy(EbN0dB, max(berQAM(1,:),5e-6), '-o', EbN0dB, max(berQAM(2,:),5e-6), '-s', 'LineWidth',1.5); hold on;
semilogy(EbN0dB, thQPSK, 'k--', EbN0dB, th16, 'k:');
grid on; ylim([1e-6 1]);
xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BER vs SNR: 3G (QPSK) and 4G (16-QAM)');
legend('3G QPSK','4G 16-QAM','QPSK theory','16-QAM theory','Location','southwest');

T = table(EbN0dB.', berQAM(1,:).', thQPSK.', berQAM(2,:).', th16.', ...
    'VariableNames', {'EbN0_dB','QPSK','QPSK_theory','QAM16','QAM16_theory'});
disp(T);
```

---

## Q4

**(a)** Using the RADAR range equation, simulate the detection of a target at varying distances. Analyze the impact of range and radar cross-section on received signal power and detection capability. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Using MATLAB, study the evolution of digital modulation schemes 5G, analyze its BER performance.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q4 (b)
rng(1);
N = 1e5;
EbN0dB = 0:2:20;
bits = randi([0 1], N, 1);
x = 10.^(EbN0dB/10);
Ms = 64;

berQAM = zeros(numel(Ms), numel(EbN0dB));
for i = 1:numel(Ms)
    M = Ms(i); k = log2(M);
    b = bits(1:floor(N/k)*k);
    tx = qammod(b, M, 'gray', 'InputType','bit', 'UnitAveragePower',true);
    for j = 1:numel(EbN0dB)
        N0 = 1/(k*x(j));
        rx = tx + sqrt(N0/2)*(randn(size(tx)) + 1j*randn(size(tx)));
        bh = qamdemod(rx, M, 'gray', 'OutputType','bit', 'UnitAveragePower',true);
        berQAM(i,j) = mean(bh ~= b);
    end
end
thQPSK = 0.5*erfc(sqrt(x));
th16 = (3/8)*erfc(sqrt(0.4*x));
th64 = (7/24)*erfc(sqrt(x/7));

figure;
semilogy(EbN0dB, max(berQAM(1,:),5e-6), '-o', 'LineWidth',1.5); hold on;
semilogy(EbN0dB, th64, 'k--');
grid on; ylim([1e-6 1]);
xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BER vs SNR: 5G (64-QAM)');
legend('5G 64-QAM simulated','64-QAM theory','Location','southwest');

T = table(EbN0dB.', berQAM(1,:).', th64.', 'VariableNames', {'EbN0_dB','QAM64','QAM64_theory'});
disp(T);
```

---

## Q5

**(a)** Design and simulate a microstrip transmission line using ANSYS HFSS and obtain its S parameters. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate OFDM waveforms using QPSK modulation schemes. Analyze its constellation characteristics.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q5 (b)
M = 4; name = 'QPSK';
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
```

---

## Q6

**(a)** Design and simulate a Hybrid ring coupler using ANSYS HFSS and obtain its S parameters. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate OFDM waveforms using 16QAM modulation schemes. Analyze its constellation characteristics.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q6 (b)
M = 16; name = '16-QAM';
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
```

---

## Q7

**(a)** Design a rectangular microstrip patch antenna for X-band operation. Simulate the patch antenna using HFSS and obtain the S parameter plot. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate OFDM waveforms using 64-QAM modulation schemes. Analyze its constellation characteristics.

```matlab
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
```

---

## Q8

**(a)** Design a rectangular microstrip patch antenna for X-band operation. Simulate a microstrip patch antenna using HFSS and obtain the radiation pattern plot. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate the CU-DU split architecture of a 5G base station and analyze its Throughput vs Fronthaul latency in SA and NA modes.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q8 (b)
fh = 0:0.5:5;
Pcu = 1.0;
Pdu = 0.5;
baseSA = 1.0;
baseNSA = 1.2;
tau = 10;
latSA = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;

thrSA = baseSA ./ (1 + latSA/tau);
thrNSA = baseNSA ./ (1 + latNSA/tau);

figure;
plot(fh, thrSA, '-o', fh, thrNSA, '-s', 'LineWidth',1.8); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Throughput (Gbps)');
title('Throughput vs Fronthaul Latency for SA and NSA 5G Modes');
legend('SA','NSA','Location','northeast');

T = table(fh.', thrSA.', thrNSA.', 'VariableNames', {'Fronthaul_ms','Throughput_SA_Gbps','Throughput_NSA_Gbps'});
disp(T);
fprintf('Throughput loss for 0 -> 5 ms fronthaul: SA %.1f %%, NSA %.1f %%\n', ...
    100*(1-thrSA(end)/thrSA(1)), 100*(1-thrNSA(end)/thrNSA(1)));
```

---

## Q9

**(a)** Using a reflex klystron source operating in the X-band, study the mode curves and determine the relationship between repeller voltage and output power. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate the CU-DU split architecture of a 5G base station and analyze its Latency vs Fronthaul latency in SA and NA modes.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q9 (b)
fh = 0:0.5:5;
Pcu = 1.0;
Pdu = 0.5;
baseSA = 1.0;
baseNSA = 1.2;
tau = 10;
latSA = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;

figure;
plot(fh, latSA, '-o', fh, latNSA, '-s', 'LineWidth',1.8); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Total latency (ms)');
title('Latency vs Fronthaul Latency for SA and NSA 5G Modes');
legend('SA','NSA','Location','northwest');

T = table(fh.', latSA.', latNSA.', 'VariableNames', {'Fronthaul_ms','Latency_SA_ms','Latency_NSA_ms'});
disp(T);
fprintf('Latency increase for 0 -> 5 ms fronthaul: SA +%.1f ms, NSA +%.1f ms\n', latSA(end)-latSA(1), latNSA(end)-latNSA(1));
```

---

## Q10

**(a)** Measure the radiation characteristics of a pyramidal horn antenna in the E plane. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate the CU-DU split architecture of a 5G base station and provide its protocol stack representation in SA and NA modes.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q10 (b)
cCU = [0.80 0.88 1.00]; cDU = [1.00 0.88 0.75]; cLTE = [0.85 1.00 0.85]; cNAS = [0.95 0.80 0.95];
figure('Position',[100 100 1200 650], 'Color','w');
for mode = 1:2
    subplot(1,2,mode); hold on; axis([0 10 0 12]); axis off;
    if mode == 1
        title('Standalone (SA): 5G NR + 5GC', 'Color','k');
        boxes = {1,9.6,'SDAP',cCU; 1,8.2,'PDCP',cCU; 1,5.0,'RLC',cDU; 1,3.7,'MAC',cDU; 1,2.4,'PHY',cDU; ...
                 5.6,9.6,'NAS (UE - 5GC)',cNAS; 5.6,8.2,'RRC',cCU; 5.6,6.8,'PDCP',cCU; 5.6,5.0,'RLC',cDU; 5.6,3.7,'MAC',cDU; 5.6,2.4,'PHY',cDU};
    else
        title('Non-Standalone (NSA): LTE anchor + NR', 'Color','k');
        boxes = {1,9.6,'SDAP',cCU; 1,8.2,'PDCP',cCU; 1,5.0,'RLC',cDU; 1,3.7,'MAC',cDU; 1,2.4,'PHY',cDU; ...
                 5.6,9.6,'NAS (via LTE core)',cLTE; 5.6,8.2,'LTE RRC (anchor)',cLTE};
    end
    for i = 1:size(boxes,1)
        rectangle('Position',[boxes{i,1} boxes{i,2} 3.4 1.1], 'FaceColor',boxes{i,4}, 'EdgeColor','k', 'LineWidth',1.2);
        text(boxes{i,1}+1.7, boxes{i,2}+0.55, boxes{i,3}, 'HorizontalAlignment','center', 'Color','k');
    end
    if mode == 2
        rectangle('Position',[5.6 2.4 3.4 3.7], 'FaceColor',cLTE, 'EdgeColor','k', 'LineWidth',1.2);
        text(7.3, 4.25, {'LTE eNB anchor:','PDCP, RLC,','MAC, PHY'}, 'HorizontalAlignment','center', 'Color','k');
    end
    text(2.7, 11.4, 'User Plane', 'HorizontalAlignment','center', 'FontWeight','bold', 'Color','k');
    text(7.3, 11.4, 'Control Plane', 'HorizontalAlignment','center', 'FontWeight','bold', 'Color','k');
    plot([0.3 9.7], [6.55 6.55], 'r--', 'LineWidth',2);
    text(0.1, 6.95, 'CU', 'Color','r', 'FontWeight','bold');
    text(0.1, 6.15, 'DU', 'Color','r', 'FontWeight','bold');
    text(4.85, 6.55, 'F1 / fronthaul', 'Color','r', 'HorizontalAlignment','center', 'BackgroundColor','w');
    text(5, 1.6, 'Radio interface (UE)', 'HorizontalAlignment','center', 'Color','k');
end
sgtitle('5G Base Station Protocol Stack: CU-DU Split in SA vs NSA Modes');
disp('SA : CU = SDAP, PDCP, RRC | DU = RLC, MAC, PHY | NAS runs between UE and 5G core');
disp('NSA: NR user plane is split between CU and DU; control plane is anchored at the LTE eNB (LTE RRC, NAS via LTE core)');
```

---

## Q11

**(a)** Measure the radiation characteristics of a pyramidal horn antenna in the H plane. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Analyze the throughput vs Fronthaul Latency performance of a 5G CU-DU split architecture.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q11 (b)
fh = 0:0.5:5;
Pcu = 1.0;
Pdu = 0.5;
baseSA = 1.0;
baseNSA = 1.2;
tau = 10;
latSA = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;

thrSA = baseSA ./ (1 + latSA/tau);
thrNSA = baseNSA ./ (1 + latNSA/tau);

figure;
plot(fh, thrSA, '-o', fh, thrNSA, '-s', 'LineWidth',1.8); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Throughput (Gbps)');
title('Throughput vs Fronthaul Latency for SA and NSA 5G Modes');
legend('SA','NSA','Location','northeast');

T = table(fh.', thrSA.', thrNSA.', 'VariableNames', {'Fronthaul_ms','Throughput_SA_Gbps','Throughput_NSA_Gbps'});
disp(T);
fprintf('Throughput loss for 0 -> 5 ms fronthaul: SA %.1f %%, NSA %.1f %%\n', ...
    100*(1-thrSA(end)/thrSA(1)), 100*(1-thrNSA(end)/thrNSA(1)));
```

---

## Q12

**(a)** Using the RADAR range equation, simulate the detection of a target at varying distances. Analyze the impact of range and radar cross-section on received signal power and detection capability. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Analyze the impact of 5G numerologies on slot duration and frame structure for mu=2 and mu=3.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q12 (b)
mu = [2 3];
nRB = 52;
fprintf('%-4s %-9s %-10s %-10s %-12s %-10s\n', 'mu', 'SCS(kHz)', 'Slot(ms)', 'Slots/sf', 'Slots/frame', 'Tsym(us)');
for m = mu
    scs = 15*2^m;
    carrier = nrCarrierConfig;
    carrier.SubcarrierSpacing = scs;
    carrier.NSizeGrid = nRB;
    rg = nrResourceGrid(carrier);
    b = randi([0 1], 2*numel(rg), 1);
    rg(:) = ((1-2*b(1:2:end)) + 1j*(1-2*b(2:2:end)))/sqrt(2);
    [wave, info] = nrOFDMModulate(carrier, rg);
    Fs = info.SampleRate;
    t = (0:numel(wave)-1).'/Fs*1e3;
    slot = numel(wave)/Fs*1e3;
    fprintf('%-4d %-9d %-10.4f %-10d %-12d %-10.3f\n', m, scs, slot, 2^m, 10*2^m, 1e3/scs);

    figure;
    subplot(2,1,1); plot(t, abs(wave), 'b'); grid on;
    xlabel('Time (ms)'); ylabel('|x(t)|');
    title(sprintf('Time-domain signal | \\mu = %d, SCS = %d kHz, slot = %.4f ms', m, scs, slot));
    subplot(2,1,2); imagesc(abs(rg)); axis xy; colorbar; clim([0 2]);
    xlabel('OFDM symbol'); ylabel('Subcarrier');
    title(sprintf('Resource grid magnitude | \\mu = %d', m));
end
```

---

## Q13

**(a)** Design and simulate a microstrip transmission line using ANSYS HFSS and obtain its S parameters. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Analyze the Latency vs Fronthaul Latency performance of a 5G CU-DU split architecture in SA and NSA modes.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q13 (b)
fh = 0:0.5:5;
Pcu = 1.0;
Pdu = 0.5;
baseSA = 1.0;
baseNSA = 1.2;
tau = 10;
latSA = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;

figure;
plot(fh, latSA, '-o', fh, latNSA, '-s', 'LineWidth',1.8); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Total latency (ms)');
title('Latency vs Fronthaul Latency for SA and NSA 5G Modes');
legend('SA','NSA','Location','northwest');

T = table(fh.', latSA.', latNSA.', 'VariableNames', {'Fronthaul_ms','Latency_SA_ms','Latency_NSA_ms'});
disp(T);
fprintf('Latency increase for 0 -> 5 ms fronthaul: SA +%.1f ms, NSA +%.1f ms\n', latSA(end)-latSA(1), latNSA(end)-latNSA(1));
```

---

## Q14

**(a)** Design and simulate a Hybrid ring coupler using ANSYS HFSS and obtain its S parameters. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Analyze the throughput vs Fronthaul Latency performance of a 5G CU-DU split architecture in SA and NSA Modes.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q14 (b)
fh = 0:0.5:5;
Pcu = 1.0;
Pdu = 0.5;
baseSA = 1.0;
baseNSA = 1.2;
tau = 10;
latSA = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;

thrSA = baseSA ./ (1 + latSA/tau);
thrNSA = baseNSA ./ (1 + latNSA/tau);

figure;
plot(fh, thrSA, '-o', fh, thrNSA, '-s', 'LineWidth',1.8); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Throughput (Gbps)');
title('Throughput vs Fronthaul Latency for SA and NSA 5G Modes');
legend('SA','NSA','Location','northeast');

T = table(fh.', thrSA.', thrNSA.', 'VariableNames', {'Fronthaul_ms','Throughput_SA_Gbps','Throughput_NSA_Gbps'});
disp(T);
fprintf('Throughput loss for 0 -> 5 ms fronthaul: SA %.1f %%, NSA %.1f %%\n', ...
    100*(1-thrSA(end)/thrSA(1)), 100*(1-thrNSA(end)/thrNSA(1)));
```

---

## Q15

**(a)** Design a rectangular microstrip patch antenna for X-band operation. Simulate the patch antenna using HFSS and obtain the S parameter plot. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate OFDM waveforms using QPSK, 16QAM, 64-QAM modulation schemes. Analyze BER vs SNR.

```matlab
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
```

---

## Q16

**(a)** Design a rectangular microstrip patch antenna for X-band operation. Simulate a microstrip patch antenna using HFSS and obtain the radiation pattern plot. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate OFDM waveforms using QPSK, 16QAM, 64-QAM modulation schemes. Analyze OFDM Time-domain waveforms.

```matlab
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
```

---

## Q17

**(a)** Using a reflex klystron source operating in the X-band, study the mode curves and determine the relationship between repeller voltage and output power. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate the CU-DU split architecture of a 5G base station and provide its protocol stack representation in SA and NA modes.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q17 (b)
cCU = [0.80 0.88 1.00]; cDU = [1.00 0.88 0.75]; cLTE = [0.85 1.00 0.85]; cNAS = [0.95 0.80 0.95];
figure('Position',[100 100 1200 650], 'Color','w');
for mode = 1:2
    subplot(1,2,mode); hold on; axis([0 10 0 12]); axis off;
    if mode == 1
        title('Standalone (SA): 5G NR + 5GC', 'Color','k');
        boxes = {1,9.6,'SDAP',cCU; 1,8.2,'PDCP',cCU; 1,5.0,'RLC',cDU; 1,3.7,'MAC',cDU; 1,2.4,'PHY',cDU; ...
                 5.6,9.6,'NAS (UE - 5GC)',cNAS; 5.6,8.2,'RRC',cCU; 5.6,6.8,'PDCP',cCU; 5.6,5.0,'RLC',cDU; 5.6,3.7,'MAC',cDU; 5.6,2.4,'PHY',cDU};
    else
        title('Non-Standalone (NSA): LTE anchor + NR', 'Color','k');
        boxes = {1,9.6,'SDAP',cCU; 1,8.2,'PDCP',cCU; 1,5.0,'RLC',cDU; 1,3.7,'MAC',cDU; 1,2.4,'PHY',cDU; ...
                 5.6,9.6,'NAS (via LTE core)',cLTE; 5.6,8.2,'LTE RRC (anchor)',cLTE};
    end
    for i = 1:size(boxes,1)
        rectangle('Position',[boxes{i,1} boxes{i,2} 3.4 1.1], 'FaceColor',boxes{i,4}, 'EdgeColor','k', 'LineWidth',1.2);
        text(boxes{i,1}+1.7, boxes{i,2}+0.55, boxes{i,3}, 'HorizontalAlignment','center', 'Color','k');
    end
    if mode == 2
        rectangle('Position',[5.6 2.4 3.4 3.7], 'FaceColor',cLTE, 'EdgeColor','k', 'LineWidth',1.2);
        text(7.3, 4.25, {'LTE eNB anchor:','PDCP, RLC,','MAC, PHY'}, 'HorizontalAlignment','center', 'Color','k');
    end
    text(2.7, 11.4, 'User Plane', 'HorizontalAlignment','center', 'FontWeight','bold', 'Color','k');
    text(7.3, 11.4, 'Control Plane', 'HorizontalAlignment','center', 'FontWeight','bold', 'Color','k');
    plot([0.3 9.7], [6.55 6.55], 'r--', 'LineWidth',2);
    text(0.1, 6.95, 'CU', 'Color','r', 'FontWeight','bold');
    text(0.1, 6.15, 'DU', 'Color','r', 'FontWeight','bold');
    text(4.85, 6.55, 'F1 / fronthaul', 'Color','r', 'HorizontalAlignment','center', 'BackgroundColor','w');
    text(5, 1.6, 'Radio interface (UE)', 'HorizontalAlignment','center', 'Color','k');
end
sgtitle('5G Base Station Protocol Stack: CU-DU Split in SA vs NSA Modes');
disp('SA : CU = SDAP, PDCP, RRC | DU = RLC, MAC, PHY | NAS runs between UE and 5G core');
disp('NSA: NR user plane is split between CU and DU; control plane is anchored at the LTE eNB (LTE RRC, NAS via LTE core)');
```

---

## Q18

**(a)** Measure the radiation characteristics of a pyramidal horn antenna in the E plane. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate the mapping of PUCCH and PRACH in the uplink grid and identify the resources allocated for uplink control information.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q18 (b)
rng(11);
nSC = 72; nSym = 14; snrDB = 15;
map = 3*ones(nSC, nSym);
map(25:48, 1:6) = 1;
map(1:12, 1:7) = 2;
map(61:72, 8:14) = 2;

rg = zeros(nSC, nSym);
n = (0:138).';
zc = exp(-1j*pi*25*n.*(n+1)/139);
nP = nnz(map==1); nC = nnz(map==2); nD = nnz(map==3);
rg(map==1) = zc(mod(0:nP-1, 139)+1);
ctrlBits = randi([0 1], nC, 1);
rg(map==2) = pskmod(ctrlBits, 2);
dataBits = randi([0 1], 2*nD, 1);
txData = pskmod(dataBits, 4, pi/4, 'gray', 'InputType','bit');
rg(map==3) = txData;

figure;
imagesc(map, [1 3]); axis xy; colormap(gca, [0.9 0.25 0.25; 0.2 0.35 0.9; 0.25 0.7 0.35]);
xlabel('OFDM symbol (time)'); ylabel('Subcarrier (frequency)');
title('5G NR Uplink Resource Allocation: Red = PRACH, Blue = PUCCH, Green = PUSCH');

figure;
plot(real(txData), imag(txData), 'bo', 'MarkerFaceColor','b'); grid on; axis square;
xlim([-1.5 1.5]); ylim([-1.5 1.5]); xlabel('In-phase'); ylabel('Quadrature');
title('Transmitted Constellation (QPSK, PUSCH)');

rx = awgn(rg, snrDB, 'measured');
rxData = rx(map==3);
berData = mean(pskdemod(rxData, 4, pi/4, 'gray', 'OutputType','bit') ~= dataBits);
berCtrl = mean(pskdemod(rx(map==2), 2) ~= ctrlBits);

figure;
plot(real(rxData), imag(rxData), 'r.'); hold on; plot(real(txData), imag(txData), 'ko'); grid on; axis square;
xlim([-1.5 1.5]); ylim([-1.5 1.5]); xlabel('In-phase'); ylabel('Quadrature');
title(sprintf('Received Constellation (PUSCH, SNR = %d dB)', snrDB));

figure;
imagesc(abs(rx)); axis xy; colormap(gca, parula); colorbar;
xlabel('OFDM symbol (time)'); ylabel('Subcarrier (frequency)');
title(sprintf('Received Signal Magnitude at gNB (SNR = %d dB)', snrDB));

fprintf('Grid: %d subcarriers x %d OFDM symbols\n', nSC, nSym);
fprintf('PRACH : %d REs (subcarriers 25-48, symbols 1-6)\n', nP);
fprintf('PUCCH : %d REs (subcarriers 1-12 in symbols 1-7, subcarriers 61-72 in symbols 8-14) -> uplink control information\n', nC);
fprintf('PUSCH : %d REs\n', nD);
fprintf('SNR = %d dB: PUSCH BER = %g, PUCCH BER = %g\n', snrDB, berData, berCtrl);
```

---

## Q19

**(a)** Measure the radiation characteristics of a pyramidal horn antenna in the H plane. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate the mapping of PUCCH and PRACH in the uplink grid and identify the resources allocated for uplink control information.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q19 (b)
rng(11);
nSC = 72; nSym = 14; snrDB = 15;
map = 3*ones(nSC, nSym);
map(25:48, 1:6) = 1;
map(1:12, 1:7) = 2;
map(61:72, 8:14) = 2;

rg = zeros(nSC, nSym);
n = (0:138).';
zc = exp(-1j*pi*25*n.*(n+1)/139);
nP = nnz(map==1); nC = nnz(map==2); nD = nnz(map==3);
rg(map==1) = zc(mod(0:nP-1, 139)+1);
ctrlBits = randi([0 1], nC, 1);
rg(map==2) = pskmod(ctrlBits, 2);
dataBits = randi([0 1], 2*nD, 1);
txData = pskmod(dataBits, 4, pi/4, 'gray', 'InputType','bit');
rg(map==3) = txData;

figure;
imagesc(map, [1 3]); axis xy; colormap(gca, [0.9 0.25 0.25; 0.2 0.35 0.9; 0.25 0.7 0.35]);
xlabel('OFDM symbol (time)'); ylabel('Subcarrier (frequency)');
title('5G NR Uplink Resource Allocation: Red = PRACH, Blue = PUCCH, Green = PUSCH');

figure;
plot(real(txData), imag(txData), 'bo', 'MarkerFaceColor','b'); grid on; axis square;
xlim([-1.5 1.5]); ylim([-1.5 1.5]); xlabel('In-phase'); ylabel('Quadrature');
title('Transmitted Constellation (QPSK, PUSCH)');

rx = awgn(rg, snrDB, 'measured');
rxData = rx(map==3);
berData = mean(pskdemod(rxData, 4, pi/4, 'gray', 'OutputType','bit') ~= dataBits);
berCtrl = mean(pskdemod(rx(map==2), 2) ~= ctrlBits);

figure;
plot(real(rxData), imag(rxData), 'r.'); hold on; plot(real(txData), imag(txData), 'ko'); grid on; axis square;
xlim([-1.5 1.5]); ylim([-1.5 1.5]); xlabel('In-phase'); ylabel('Quadrature');
title(sprintf('Received Constellation (PUSCH, SNR = %d dB)', snrDB));

figure;
imagesc(abs(rx)); axis xy; colormap(gca, parula); colorbar;
xlabel('OFDM symbol (time)'); ylabel('Subcarrier (frequency)');
title(sprintf('Received Signal Magnitude at gNB (SNR = %d dB)', snrDB));

fprintf('Grid: %d subcarriers x %d OFDM symbols\n', nSC, nSym);
fprintf('PRACH : %d REs (subcarriers 25-48, symbols 1-6)\n', nP);
fprintf('PUCCH : %d REs (subcarriers 1-12 in symbols 1-7, subcarriers 61-72 in symbols 8-14) -> uplink control information\n', nC);
fprintf('PUSCH : %d REs\n', nD);
fprintf('SNR = %d dB: PUSCH BER = %g, PUCCH BER = %g\n', snrDB, berData, berCtrl);
```

---

## Q20

**(a)** Using the RADAR range equation, simulate the detection of a target at varying distances. Analyze the impact of range and radar cross-section on received signal power and detection capability. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate the 5G NR downlink transmit waveform including data and CSI-RS. Model a MIMO wireless channel and add AWGN noise. Plot and distinguish the transmitted signal, noise signal, and received signal waveforms and received signal without beamforming.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q20 (b)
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
w = wNoBF;

n = sqrt(sigma2/2)*(randn(Nrx,nPilot) + 1j*randn(Nrx,nPilot));
y = H*w*s + n;
g = Hest*w;
z = (g'*y)/norm(g);
sh = (g'*y)/norm(g)^2;

figure('Position',[100 100 900 750]);
subplot(4,1,1); plot(real(s), 'b'); grid on; title('Transmitted signal (CSI-RS, real part)'); ylabel('Amp');
subplot(4,1,2); plot(real(n(1,:)), 'Color',[0.5 0.5 0.5]); grid on; title(sprintf('Noise signal (Rx antenna 1, SNR = %d dB)', snrDB)); ylabel('Amp');
subplot(4,1,3); plot(real(y(1,:)), 'r'); grid on; title('Received signal (Rx antenna 1)'); ylabel('Amp');
subplot(4,1,4); plot(real(z), 'Color',[0 0.6 0]); grid on; title('Received signal without beamforming'); ylabel('Amp'); xlabel('Symbol index');

figure;
plot(real(sh), imag(sh), '.', 'Color',[0 0.6 0], 'MarkerSize',12); hold on;
plot(real(s), imag(s), 'ko', 'MarkerSize',8); grid on; axis square; xlim([-2 2]); ylim([-2 2]);
xlabel('In-phase'); ylabel('Quadrature'); title('Constellation: No beamforming');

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
```

---

## Q21

**(a)** Design and simulate a microstrip transmission line using ANSYS HFSS and obtain its S parameters. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate the 5G NR downlink transmit waveform including data and CSI-RS. Model a MIMO wireless channel and add AWGN noise. Estimate the channel using CSI-RS and apply Equal Gain Transmission (EGT) beamforming. Plot and distinguish the transmitted signal, noise signal, and received signal waveforms and EGT beamformed signal.

```matlab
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
```

---

## Q22

**(a)** Design and simulate a Hybrid ring coupler using ANSYS HFSS and obtain its S parameters. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate the 5G NR downlink transmit waveform including data and CSI-RS. Model a MIMO wireless channel and add AWGN noise. Estimate the channel using CSI-RS and apply Maximum Ratio Transmission (MRT) beamforming. Plot and distinguish the transmitted signal, noise signal, and received signal waveforms and MRT beamformed signal.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q22 (b)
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
w = wMRT;

n = sqrt(sigma2/2)*(randn(Nrx,nPilot) + 1j*randn(Nrx,nPilot));
y = H*w*s + n;
g = Hest*w;
z = (g'*y)/norm(g);
sh = (g'*y)/norm(g)^2;

figure('Position',[100 100 900 750]);
subplot(4,1,1); plot(real(s), 'b'); grid on; title('Transmitted signal (CSI-RS, real part)'); ylabel('Amp');
subplot(4,1,2); plot(real(n(1,:)), 'Color',[0.5 0.5 0.5]); grid on; title(sprintf('Noise signal (Rx antenna 1, SNR = %d dB)', snrDB)); ylabel('Amp');
subplot(4,1,3); plot(real(y(1,:)), 'r'); grid on; title('Received signal (Rx antenna 1)'); ylabel('Amp');
subplot(4,1,4); plot(real(z), 'Color',[0.8 0 0.8]); grid on; title('Received signal with MRT beamforming'); ylabel('Amp'); xlabel('Symbol index');

figure;
plot(real(sh), imag(sh), '.', 'Color',[0.8 0 0.8], 'MarkerSize',12); hold on;
plot(real(s), imag(s), 'ko', 'MarkerSize',8); grid on; axis square; xlim([-2 2]); ylim([-2 2]);
xlabel('In-phase'); ylabel('Quadrature'); title('Constellation: MRT beamforming');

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
```

---

## Q23

**(a)** Design a rectangular microstrip patch antenna for X-band operation. Simulate the patch antenna using HFSS and obtain the S parameter plot. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate and analyze the impact of 5G numerologies on slot duration and frame structure for mu=2 and mu=3.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q23 (b)
mu = [2 3];
nRB = 52;
fprintf('%-4s %-9s %-10s %-10s %-12s %-10s\n', 'mu', 'SCS(kHz)', 'Slot(ms)', 'Slots/sf', 'Slots/frame', 'Tsym(us)');
for m = mu
    scs = 15*2^m;
    carrier = nrCarrierConfig;
    carrier.SubcarrierSpacing = scs;
    carrier.NSizeGrid = nRB;
    rg = nrResourceGrid(carrier);
    b = randi([0 1], 2*numel(rg), 1);
    rg(:) = ((1-2*b(1:2:end)) + 1j*(1-2*b(2:2:end)))/sqrt(2);
    [wave, info] = nrOFDMModulate(carrier, rg);
    Fs = info.SampleRate;
    t = (0:numel(wave)-1).'/Fs*1e3;
    slot = numel(wave)/Fs*1e3;
    fprintf('%-4d %-9d %-10.4f %-10d %-12d %-10.3f\n', m, scs, slot, 2^m, 10*2^m, 1e3/scs);

    figure;
    subplot(2,1,1); plot(t, abs(wave), 'b'); grid on;
    xlabel('Time (ms)'); ylabel('|x(t)|');
    title(sprintf('Time-domain signal | \\mu = %d, SCS = %d kHz, slot = %.4f ms', m, scs, slot));
    subplot(2,1,2); imagesc(abs(rg)); axis xy; colorbar; clim([0 2]);
    xlabel('OFDM symbol'); ylabel('Subcarrier');
    title(sprintf('Resource grid magnitude | \\mu = %d', m));
end
```

---

## Q24

**(a)** Design a rectangular microstrip patch antenna for X-band operation. Simulate a microstrip patch antenna using HFSS and obtain the radiation pattern plot. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate and analyze the impact of 5G numerologies on slot duration and frame structure for mu=0 and mu=1.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q24 (b)
mu = [0 1];
nRB = 52;
fprintf('%-4s %-9s %-10s %-10s %-12s %-10s\n', 'mu', 'SCS(kHz)', 'Slot(ms)', 'Slots/sf', 'Slots/frame', 'Tsym(us)');
for m = mu
    scs = 15*2^m;
    carrier = nrCarrierConfig;
    carrier.SubcarrierSpacing = scs;
    carrier.NSizeGrid = nRB;
    rg = nrResourceGrid(carrier);
    b = randi([0 1], 2*numel(rg), 1);
    rg(:) = ((1-2*b(1:2:end)) + 1j*(1-2*b(2:2:end)))/sqrt(2);
    [wave, info] = nrOFDMModulate(carrier, rg);
    Fs = info.SampleRate;
    t = (0:numel(wave)-1).'/Fs*1e3;
    slot = numel(wave)/Fs*1e3;
    fprintf('%-4d %-9d %-10.4f %-10d %-12d %-10.3f\n', m, scs, slot, 2^m, 10*2^m, 1e3/scs);

    figure;
    subplot(2,1,1); plot(t, abs(wave), 'b'); grid on;
    xlabel('Time (ms)'); ylabel('|x(t)|');
    title(sprintf('Time-domain signal | \\mu = %d, SCS = %d kHz, slot = %.4f ms', m, scs, slot));
    subplot(2,1,2); imagesc(abs(rg)); axis xy; colorbar; clim([0 2]);
    xlabel('OFDM symbol'); ylabel('Subcarrier');
    title(sprintf('Resource grid magnitude | \\mu = %d', m));
end
```

---

## Q25

**(a)** Implement and analyze the impact of 5G numerologies and its impact on frame structure for mu=0,1,2,3.

**(b)** Simulate and analyze the Latency vs Fronthaul Latency and Throughput vs Fronthaul Latency performance of a 5G CU-DU split architecture in SA and NSA modes.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

%% Q25 (a)
mu = 0:3;
nRB = 52;
fprintf('%-4s %-9s %-10s %-10s %-12s %-10s\n', 'mu', 'SCS(kHz)', 'Slot(ms)', 'Slots/sf', 'Slots/frame', 'Tsym(us)');
for m = mu
    scs = 15*2^m;
    carrier = nrCarrierConfig;
    carrier.SubcarrierSpacing = scs;
    carrier.NSizeGrid = nRB;
    rg = nrResourceGrid(carrier);
    b = randi([0 1], 2*numel(rg), 1);
    rg(:) = ((1-2*b(1:2:end)) + 1j*(1-2*b(2:2:end)))/sqrt(2);
    [wave, info] = nrOFDMModulate(carrier, rg);
    Fs = info.SampleRate;
    t = (0:numel(wave)-1).'/Fs*1e3;
    slot = numel(wave)/Fs*1e3;
    fprintf('%-4d %-9d %-10.4f %-10d %-12d %-10.3f\n', m, scs, slot, 2^m, 10*2^m, 1e3/scs);

    figure;
    subplot(2,1,1); plot(t, abs(wave), 'b'); grid on;
    xlabel('Time (ms)'); ylabel('|x(t)|');
    title(sprintf('Time-domain signal | \\mu = %d, SCS = %d kHz, slot = %.4f ms', m, scs, slot));
    subplot(2,1,2); imagesc(abs(rg)); axis xy; colorbar; clim([0 2]);
    xlabel('OFDM symbol'); ylabel('Subcarrier');
    title(sprintf('Resource grid magnitude | \\mu = %d', m));
end

%% Q25 (b)
fh = 0:0.5:5;
Pcu = 1.0;
Pdu = 0.5;
baseSA = 1.0;
baseNSA = 1.2;
tau = 10;
latSA = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;

figure;
plot(fh, latSA, '-o', fh, latNSA, '-s', 'LineWidth',1.8); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Total latency (ms)');
title('Latency vs Fronthaul Latency for SA and NSA 5G Modes');
legend('SA','NSA','Location','northwest');

T = table(fh.', latSA.', latNSA.', 'VariableNames', {'Fronthaul_ms','Latency_SA_ms','Latency_NSA_ms'});
disp(T);
fprintf('Latency increase for 0 -> 5 ms fronthaul: SA +%.1f ms, NSA +%.1f ms\n', latSA(end)-latSA(1), latNSA(end)-latNSA(1));

thrSA = baseSA ./ (1 + latSA/tau);
thrNSA = baseNSA ./ (1 + latNSA/tau);

figure;
plot(fh, thrSA, '-o', fh, thrNSA, '-s', 'LineWidth',1.8); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Throughput (Gbps)');
title('Throughput vs Fronthaul Latency for SA and NSA 5G Modes');
legend('SA','NSA','Location','northeast');

T = table(fh.', thrSA.', thrNSA.', 'VariableNames', {'Fronthaul_ms','Throughput_SA_Gbps','Throughput_NSA_Gbps'});
disp(T);
fprintf('Throughput loss for 0 -> 5 ms fronthaul: SA %.1f %%, NSA %.1f %%\n', ...
    100*(1-thrSA(end)/thrSA(1)), 100*(1-thrNSA(end)/thrNSA(1)));
```

---

## Q26

**(a)** Using MATLAB, study the evolution of digital modulation schemes 1G, 2G, 3G, 4G and 5G analyze and compare their BER performance.

**(b)** Simulate the CU-DU split architecture of a 5G base station and provide its protocol stack representation in SA and NA modes.

```matlab
clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

%% Q26 (a)
rng(1);
N = 1e5;
EbN0dB = 0:2:20;
bits = randi([0 1], N, 1);
x = 10.^(EbN0dB/10);
Ms = [4 16 64];

sps = 8;
m = repelem(2*bits-1, sps);
t = (0:N*sps-1).';
sAM = (1 + 0.5*m) .* cos(2*pi*0.25*t);
sFM = exp(1j*2*pi*0.0625*cumsum(m));
gmod = comm.GMSKModulator('BitInput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps);
gdemod = comm.GMSKDemodulator('BitOutput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps,'TracebackDepth',16);
sG = gmod(bits);
EbAM = sum(sAM.^2)/N;
EbFM = sum(abs(sFM).^2)/N;
EbG = sum(abs(sG).^2)/N;

berAM = zeros(size(EbN0dB)); berFM = zeros(size(EbN0dB)); berGMSK = zeros(size(EbN0dB));
for k = 1:numel(EbN0dB)
    EbN0 = 10^(EbN0dB(k)/10);

    N0 = EbAM/EbN0;
    r = sAM + sqrt(N0/2)*randn(size(sAM));
    env = mean(reshape(abs(hilbert(r)), sps, []), 1).';
    berAM(k) = mean((env > 1) ~= bits);

    N0 = EbFM/EbN0;
    r = sFM + sqrt(N0/2)*(randn(size(sFM)) + 1j*randn(size(sFM)));
    dph = angle(r(2:end) .* conj(r(1:end-1)));
    dph = [dph; dph(end)];
    berFM(k) = mean((mean(reshape(dph, sps, []), 1).' > 0) ~= bits);

    N0 = EbG/EbN0;
    r = sG + sqrt(N0/2)*(randn(size(sG)) + 1j*randn(size(sG)));
    bh = gdemod(r); release(gdemod);
    berGMSK(k) = mean(bh(17:end) ~= bits(1:end-16));
end

berQAM = zeros(numel(Ms), numel(EbN0dB));
for i = 1:numel(Ms)
    M = Ms(i); k = log2(M);
    b = bits(1:floor(N/k)*k);
    tx = qammod(b, M, 'gray', 'InputType','bit', 'UnitAveragePower',true);
    for j = 1:numel(EbN0dB)
        N0 = 1/(k*x(j));
        rx = tx + sqrt(N0/2)*(randn(size(tx)) + 1j*randn(size(tx)));
        bh = qamdemod(rx, M, 'gray', 'OutputType','bit', 'UnitAveragePower',true);
        berQAM(i,j) = mean(bh ~= b);
    end
end
thQPSK = 0.5*erfc(sqrt(x));
th16 = (3/8)*erfc(sqrt(0.4*x));
th64 = (7/24)*erfc(sqrt(x/7));

figure;
semilogy(EbN0dB, max(berAM,5e-6), '-o', EbN0dB, max(berFM,5e-6), '-s', EbN0dB, max(berGMSK,5e-6), '-d', ...
         EbN0dB, max(berQAM(1,:),5e-6), '-^', EbN0dB, max(berQAM(2,:),5e-6), '-v', EbN0dB, max(berQAM(3,:),5e-6), '-p', 'LineWidth',1.5);
hold on;
semilogy(EbN0dB, thQPSK, 'k--', EbN0dB, th16, 'k--', EbN0dB, th64, 'k--', 'HandleVisibility','off');
grid on; ylim([1e-6 1]);
xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BER vs SNR for 1G-5G modulation schemes (AWGN)');
legend('1G AM','1G FM','2G GMSK','3G QPSK','4G 16-QAM','5G 64-QAM','Location','southwest');

T = table(EbN0dB.', berAM.', berFM.', berGMSK.', berQAM(1,:).', berQAM(2,:).', berQAM(3,:).', ...
    'VariableNames', {'EbN0_dB','AM','FM','GMSK','QPSK','QAM16','QAM64'});
disp(T);

%% Q26 (b)
cCU = [0.80 0.88 1.00]; cDU = [1.00 0.88 0.75]; cLTE = [0.85 1.00 0.85]; cNAS = [0.95 0.80 0.95];
figure('Position',[100 100 1200 650], 'Color','w');
for mode = 1:2
    subplot(1,2,mode); hold on; axis([0 10 0 12]); axis off;
    if mode == 1
        title('Standalone (SA): 5G NR + 5GC', 'Color','k');
        boxes = {1,9.6,'SDAP',cCU; 1,8.2,'PDCP',cCU; 1,5.0,'RLC',cDU; 1,3.7,'MAC',cDU; 1,2.4,'PHY',cDU; ...
                 5.6,9.6,'NAS (UE - 5GC)',cNAS; 5.6,8.2,'RRC',cCU; 5.6,6.8,'PDCP',cCU; 5.6,5.0,'RLC',cDU; 5.6,3.7,'MAC',cDU; 5.6,2.4,'PHY',cDU};
    else
        title('Non-Standalone (NSA): LTE anchor + NR', 'Color','k');
        boxes = {1,9.6,'SDAP',cCU; 1,8.2,'PDCP',cCU; 1,5.0,'RLC',cDU; 1,3.7,'MAC',cDU; 1,2.4,'PHY',cDU; ...
                 5.6,9.6,'NAS (via LTE core)',cLTE; 5.6,8.2,'LTE RRC (anchor)',cLTE};
    end
    for i = 1:size(boxes,1)
        rectangle('Position',[boxes{i,1} boxes{i,2} 3.4 1.1], 'FaceColor',boxes{i,4}, 'EdgeColor','k', 'LineWidth',1.2);
        text(boxes{i,1}+1.7, boxes{i,2}+0.55, boxes{i,3}, 'HorizontalAlignment','center', 'Color','k');
    end
    if mode == 2
        rectangle('Position',[5.6 2.4 3.4 3.7], 'FaceColor',cLTE, 'EdgeColor','k', 'LineWidth',1.2);
        text(7.3, 4.25, {'LTE eNB anchor:','PDCP, RLC,','MAC, PHY'}, 'HorizontalAlignment','center', 'Color','k');
    end
    text(2.7, 11.4, 'User Plane', 'HorizontalAlignment','center', 'FontWeight','bold', 'Color','k');
    text(7.3, 11.4, 'Control Plane', 'HorizontalAlignment','center', 'FontWeight','bold', 'Color','k');
    plot([0.3 9.7], [6.55 6.55], 'r--', 'LineWidth',2);
    text(0.1, 6.95, 'CU', 'Color','r', 'FontWeight','bold');
    text(0.1, 6.15, 'DU', 'Color','r', 'FontWeight','bold');
    text(4.85, 6.55, 'F1 / fronthaul', 'Color','r', 'HorizontalAlignment','center', 'BackgroundColor','w');
    text(5, 1.6, 'Radio interface (UE)', 'HorizontalAlignment','center', 'Color','k');
end
sgtitle('5G Base Station Protocol Stack: CU-DU Split in SA vs NSA Modes');
disp('SA : CU = SDAP, PDCP, RRC | DU = RLC, MAC, PHY | NAS runs between UE and 5G core');
disp('NSA: NR user plane is split between CU and DU; control plane is anchored at the LTE eNB (LTE RRC, NAS via LTE core)');
```
