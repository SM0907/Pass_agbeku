# Antennas and 5G Cellular Communication (EC372IA) - LAB CIE Question Bank: MATLAB code for Q1-26
Each question has its own file `Questions/QXX.m` (complete script, copy-paste ready). Hardware (klystron, horn, radar) and ANSYS HFSS parts have no code.

---

## Q1

**(a)** Using a reflex klystron source operating in the X-band, study the mode curves and determine the relationship between repeller voltage and output power. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Using MATLAB, study the evolution of digital modulation schemes 1G and 2G, analyze and compare their BER performance.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q1 (b)
sel = 1:3;

N = 1e5; EbN0dB = 0:2:20; sps = 8; nS = numel(EbN0dB);
bits = randi([0 1],N,1);
mm = repelem(2*bits-1,sps);
tt = (0:N*sps-1).';

sAM = (1+0.5*mm).*cos(2*pi*tt/4);
sFM = exp(1j*2*pi*0.0625*cumsum(mm));
gm = comm.GMSKModulator('BitInput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps);
gd = comm.GMSKDemodulator('BitOutput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps,'TracebackDepth',16);
sG = gm(bits);
Eb = [sum(sAM.^2) sum(abs(sFM).^2) sum(abs(sG).^2)]/N;

ber = zeros(6,nS); Mq = [4 16 64];
for k = 1:nS
    g = 10^(EbN0dB(k)/10);
    if any(sel==1)
        r = sAM + sqrt(Eb(1)/g/2)*randn(size(sAM));
        e = mean(reshape(abs(hilbert(r)),sps,[]),1).';
        ber(1,k) = mean((e>1)~=bits);
    end
    if any(sel==2)
        r = sFM + sqrt(Eb(2)/g/2)*(randn(size(sFM))+1j*randn(size(sFM)));
        d = angle(r(2:end).*conj(r(1:end-1))); d = [d; d(end)];
        ber(2,k) = mean((mean(reshape(d,sps,[]),1).'>0)~=bits);
    end
    if any(sel==3)
        r = sG + sqrt(Eb(3)/g/2)*(randn(size(sG))+1j*randn(size(sG)));
        bh = gd(r); release(gd);
        ber(3,k) = mean(bh(17:end)~=bits(1:end-16));
    end
    for q = 1:3
        if any(sel==3+q)
            M = Mq(q); kb = log2(M); n = floor(numel(bits)/kb)*kb; b = bits(1:n);
            tx = qammod(b,M,'gray','InputType','bit','UnitAveragePower',true);
            rx = tx + sqrt(1/(kb*g)/2)*(randn(size(tx))+1j*randn(size(tx)));
            bh = qamdemod(rx,M,'gray','OutputType','bit','UnitAveragePower',true);
            ber(3+q,k) = mean(bh~=b);
        end
    end
end

x = 10.^(EbN0dB/10);
th = nan(6,nS);
th(4,:) = 0.5*erfc(sqrt(x));  th(5,:) = 3/8*erfc(sqrt(0.4*x));  th(6,:) = 7/24*erfc(sqrt(x/7));
names = {'1G AM','1G FM','2G GMSK','3G QPSK','4G 16-QAM','5G 64-QAM'};

figure;
semilogy(EbN0dB,max(ber(sel,:).',5e-6),'-o','LineWidth',1.5); hold on;
ts = sel(sel>=4);
if ~isempty(ts), semilogy(EbN0dB,th(ts,:).','k--'); end
grid on; ylim([1e-6 1]);
xlabel('Eb/N0 (dB)'); ylabel('BER'); title('BER vs SNR');
if isempty(ts), legend(names(sel)); else, legend([names(sel) {'Theory'}]); end

fprintf('Eb/N0 (dB): %s\n', mat2str(EbN0dB));
for i = sel, fprintf('%-10s BER: %s\n', names{i}, mat2str(ber(i,:),3)); end
```

---

## Q2

**(a)** Measure the radiation characteristics of a pyramidal horn antenna in the E plane. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Using MATLAB, study the evolution of digital modulation schemes 3G and 4G, analyze and compare their BER performance.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q2 (b)
sel = 4:5;

N = 1e5; EbN0dB = 0:2:20; sps = 8; nS = numel(EbN0dB);
bits = randi([0 1],N,1);
mm = repelem(2*bits-1,sps);
tt = (0:N*sps-1).';

sAM = (1+0.5*mm).*cos(2*pi*tt/4);
sFM = exp(1j*2*pi*0.0625*cumsum(mm));
gm = comm.GMSKModulator('BitInput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps);
gd = comm.GMSKDemodulator('BitOutput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps,'TracebackDepth',16);
sG = gm(bits);
Eb = [sum(sAM.^2) sum(abs(sFM).^2) sum(abs(sG).^2)]/N;

ber = zeros(6,nS); Mq = [4 16 64];
for k = 1:nS
    g = 10^(EbN0dB(k)/10);
    if any(sel==1)
        r = sAM + sqrt(Eb(1)/g/2)*randn(size(sAM));
        e = mean(reshape(abs(hilbert(r)),sps,[]),1).';
        ber(1,k) = mean((e>1)~=bits);
    end
    if any(sel==2)
        r = sFM + sqrt(Eb(2)/g/2)*(randn(size(sFM))+1j*randn(size(sFM)));
        d = angle(r(2:end).*conj(r(1:end-1))); d = [d; d(end)];
        ber(2,k) = mean((mean(reshape(d,sps,[]),1).'>0)~=bits);
    end
    if any(sel==3)
        r = sG + sqrt(Eb(3)/g/2)*(randn(size(sG))+1j*randn(size(sG)));
        bh = gd(r); release(gd);
        ber(3,k) = mean(bh(17:end)~=bits(1:end-16));
    end
    for q = 1:3
        if any(sel==3+q)
            M = Mq(q); kb = log2(M); n = floor(numel(bits)/kb)*kb; b = bits(1:n);
            tx = qammod(b,M,'gray','InputType','bit','UnitAveragePower',true);
            rx = tx + sqrt(1/(kb*g)/2)*(randn(size(tx))+1j*randn(size(tx)));
            bh = qamdemod(rx,M,'gray','OutputType','bit','UnitAveragePower',true);
            ber(3+q,k) = mean(bh~=b);
        end
    end
end

x = 10.^(EbN0dB/10);
th = nan(6,nS);
th(4,:) = 0.5*erfc(sqrt(x));  th(5,:) = 3/8*erfc(sqrt(0.4*x));  th(6,:) = 7/24*erfc(sqrt(x/7));
names = {'1G AM','1G FM','2G GMSK','3G QPSK','4G 16-QAM','5G 64-QAM'};

figure;
semilogy(EbN0dB,max(ber(sel,:).',5e-6),'-o','LineWidth',1.5); hold on;
ts = sel(sel>=4);
if ~isempty(ts), semilogy(EbN0dB,th(ts,:).','k--'); end
grid on; ylim([1e-6 1]);
xlabel('Eb/N0 (dB)'); ylabel('BER'); title('BER vs SNR');
if isempty(ts), legend(names(sel)); else, legend([names(sel) {'Theory'}]); end

fprintf('Eb/N0 (dB): %s\n', mat2str(EbN0dB));
for i = sel, fprintf('%-10s BER: %s\n', names{i}, mat2str(ber(i,:),3)); end
```

---

## Q3

**(a)** Measure the radiation characteristics of a pyramidal horn antenna in the H plane. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Using MATLAB, study the evolution of digital modulation schemes 3G and 4G, analyze and compare their BER performance.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q3 (b)
sel = 4:5;

N = 1e5; EbN0dB = 0:2:20; sps = 8; nS = numel(EbN0dB);
bits = randi([0 1],N,1);
mm = repelem(2*bits-1,sps);
tt = (0:N*sps-1).';

sAM = (1+0.5*mm).*cos(2*pi*tt/4);
sFM = exp(1j*2*pi*0.0625*cumsum(mm));
gm = comm.GMSKModulator('BitInput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps);
gd = comm.GMSKDemodulator('BitOutput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps,'TracebackDepth',16);
sG = gm(bits);
Eb = [sum(sAM.^2) sum(abs(sFM).^2) sum(abs(sG).^2)]/N;

ber = zeros(6,nS); Mq = [4 16 64];
for k = 1:nS
    g = 10^(EbN0dB(k)/10);
    if any(sel==1)
        r = sAM + sqrt(Eb(1)/g/2)*randn(size(sAM));
        e = mean(reshape(abs(hilbert(r)),sps,[]),1).';
        ber(1,k) = mean((e>1)~=bits);
    end
    if any(sel==2)
        r = sFM + sqrt(Eb(2)/g/2)*(randn(size(sFM))+1j*randn(size(sFM)));
        d = angle(r(2:end).*conj(r(1:end-1))); d = [d; d(end)];
        ber(2,k) = mean((mean(reshape(d,sps,[]),1).'>0)~=bits);
    end
    if any(sel==3)
        r = sG + sqrt(Eb(3)/g/2)*(randn(size(sG))+1j*randn(size(sG)));
        bh = gd(r); release(gd);
        ber(3,k) = mean(bh(17:end)~=bits(1:end-16));
    end
    for q = 1:3
        if any(sel==3+q)
            M = Mq(q); kb = log2(M); n = floor(numel(bits)/kb)*kb; b = bits(1:n);
            tx = qammod(b,M,'gray','InputType','bit','UnitAveragePower',true);
            rx = tx + sqrt(1/(kb*g)/2)*(randn(size(tx))+1j*randn(size(tx)));
            bh = qamdemod(rx,M,'gray','OutputType','bit','UnitAveragePower',true);
            ber(3+q,k) = mean(bh~=b);
        end
    end
end

x = 10.^(EbN0dB/10);
th = nan(6,nS);
th(4,:) = 0.5*erfc(sqrt(x));  th(5,:) = 3/8*erfc(sqrt(0.4*x));  th(6,:) = 7/24*erfc(sqrt(x/7));
names = {'1G AM','1G FM','2G GMSK','3G QPSK','4G 16-QAM','5G 64-QAM'};

figure;
semilogy(EbN0dB,max(ber(sel,:).',5e-6),'-o','LineWidth',1.5); hold on;
ts = sel(sel>=4);
if ~isempty(ts), semilogy(EbN0dB,th(ts,:).','k--'); end
grid on; ylim([1e-6 1]);
xlabel('Eb/N0 (dB)'); ylabel('BER'); title('BER vs SNR');
if isempty(ts), legend(names(sel)); else, legend([names(sel) {'Theory'}]); end

fprintf('Eb/N0 (dB): %s\n', mat2str(EbN0dB));
for i = sel, fprintf('%-10s BER: %s\n', names{i}, mat2str(ber(i,:),3)); end
```

---

## Q4

**(a)** Using the RADAR range equation, simulate the detection of a target at varying distances. Analyze the impact of range and radar cross-section on received signal power and detection capability. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Using MATLAB, study the evolution of digital modulation schemes 5G, analyze its BER performance.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q4 (b)
sel = 6;

N = 1e5; EbN0dB = 0:2:20; sps = 8; nS = numel(EbN0dB);
bits = randi([0 1],N,1);
mm = repelem(2*bits-1,sps);
tt = (0:N*sps-1).';

sAM = (1+0.5*mm).*cos(2*pi*tt/4);
sFM = exp(1j*2*pi*0.0625*cumsum(mm));
gm = comm.GMSKModulator('BitInput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps);
gd = comm.GMSKDemodulator('BitOutput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps,'TracebackDepth',16);
sG = gm(bits);
Eb = [sum(sAM.^2) sum(abs(sFM).^2) sum(abs(sG).^2)]/N;

ber = zeros(6,nS); Mq = [4 16 64];
for k = 1:nS
    g = 10^(EbN0dB(k)/10);
    if any(sel==1)
        r = sAM + sqrt(Eb(1)/g/2)*randn(size(sAM));
        e = mean(reshape(abs(hilbert(r)),sps,[]),1).';
        ber(1,k) = mean((e>1)~=bits);
    end
    if any(sel==2)
        r = sFM + sqrt(Eb(2)/g/2)*(randn(size(sFM))+1j*randn(size(sFM)));
        d = angle(r(2:end).*conj(r(1:end-1))); d = [d; d(end)];
        ber(2,k) = mean((mean(reshape(d,sps,[]),1).'>0)~=bits);
    end
    if any(sel==3)
        r = sG + sqrt(Eb(3)/g/2)*(randn(size(sG))+1j*randn(size(sG)));
        bh = gd(r); release(gd);
        ber(3,k) = mean(bh(17:end)~=bits(1:end-16));
    end
    for q = 1:3
        if any(sel==3+q)
            M = Mq(q); kb = log2(M); n = floor(numel(bits)/kb)*kb; b = bits(1:n);
            tx = qammod(b,M,'gray','InputType','bit','UnitAveragePower',true);
            rx = tx + sqrt(1/(kb*g)/2)*(randn(size(tx))+1j*randn(size(tx)));
            bh = qamdemod(rx,M,'gray','OutputType','bit','UnitAveragePower',true);
            ber(3+q,k) = mean(bh~=b);
        end
    end
end

x = 10.^(EbN0dB/10);
th = nan(6,nS);
th(4,:) = 0.5*erfc(sqrt(x));  th(5,:) = 3/8*erfc(sqrt(0.4*x));  th(6,:) = 7/24*erfc(sqrt(x/7));
names = {'1G AM','1G FM','2G GMSK','3G QPSK','4G 16-QAM','5G 64-QAM'};

figure;
semilogy(EbN0dB,max(ber(sel,:).',5e-6),'-o','LineWidth',1.5); hold on;
ts = sel(sel>=4);
if ~isempty(ts), semilogy(EbN0dB,th(ts,:).','k--'); end
grid on; ylim([1e-6 1]);
xlabel('Eb/N0 (dB)'); ylabel('BER'); title('BER vs SNR');
if isempty(ts), legend(names(sel)); else, legend([names(sel) {'Theory'}]); end

fprintf('Eb/N0 (dB): %s\n', mat2str(EbN0dB));
for i = sel, fprintf('%-10s BER: %s\n', names{i}, mat2str(ber(i,:),3)); end
```

---

## Q5

**(a)** Design and simulate a microstrip transmission line using ANSYS HFSS and obtain its S parameters. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate OFDM waveforms using QPSK modulation schemes. Analyze its constellation characteristics.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q5 (b)
M = 4;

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
```

---

## Q6

**(a)** Design and simulate a Hybrid ring coupler using ANSYS HFSS and obtain its S parameters. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate OFDM waveforms using 16QAM modulation schemes. Analyze its constellation characteristics.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q6 (b)
M = 16;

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
```

---

## Q7

**(a)** Design a rectangular microstrip patch antenna for X-band operation. Simulate the patch antenna using HFSS and obtain the S parameter plot. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate OFDM waveforms using 64-QAM modulation schemes. Analyze its constellation characteristics.

```matlab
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
```

---

## Q8

**(a)** Design a rectangular microstrip patch antenna for X-band operation. Simulate a microstrip patch antenna using HFSS and obtain the radiation pattern plot. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate the CU-DU split architecture of a 5G base station and analyze its Throughput vs Fronthaul latency in SA and NA modes.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q8 (b)
fh = 0:0.5:5;
Pcu = 1; Pdu = 0.5;
baseSA = 1; baseNSA = 1.2; tau = 10;
latSA  = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;
thrSA  = baseSA ./(1 + latSA/tau);
thrNSA = baseNSA./(1 + latNSA/tau);
figure;
plot(fh,thrSA,'-o',fh,thrNSA,'-s','LineWidth',1.5); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Throughput (Gbps)');
title('Throughput vs Fronthaul Latency for SA and NSA 5G Modes'); legend('SA','NSA','Location','northeast');
disp('  Fronthaul_ms   Thr_SA_Gbps   Thr_NSA_Gbps'); disp([fh(:) thrSA(:) thrNSA(:)]);
fprintf('Throughput loss for 0 -> 5 ms fronthaul: SA %.1f %%, NSA %.1f %%\n', 100*(1-thrSA(end)/thrSA(1)), 100*(1-thrNSA(end)/thrNSA(1)));
```

---

## Q9

**(a)** Using a reflex klystron source operating in the X-band, study the mode curves and determine the relationship between repeller voltage and output power. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate the CU-DU split architecture of a 5G base station and analyze its Latency vs Fronthaul latency in SA and NA modes.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q9 (b)
fh = 0:0.5:5;
Pcu = 1; Pdu = 0.5;
latSA  = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;
figure;
plot(fh,latSA,'-o',fh,latNSA,'-s','LineWidth',1.5); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Total end-to-end latency (ms)');
title('Latency vs Fronthaul Latency for SA and NSA 5G Modes'); legend('SA','NSA','Location','northwest');
disp('  Fronthaul_ms   Latency_SA_ms   Latency_NSA_ms'); disp([fh(:) latSA(:) latNSA(:)]);
fprintf('Latency increase for 0 -> 5 ms fronthaul: SA +%.1f ms, NSA +%.1f ms\n', latSA(end)-latSA(1), latNSA(end)-latNSA(1));
```

---

## Q10

**(a)** Measure the radiation characteristics of a pyramidal horn antenna in the E plane. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate the CU-DU split architecture of a 5G base station and provide its protocol stack representation in SA and NA modes.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q10 (b)
figure('Position',[100 100 1200 650],'Color','w');
cCU = [0.80 0.88 1.00]; cDU = [1.00 0.88 0.75]; cLTE = [0.85 1.00 0.85]; cCP = [0.95 0.80 0.95];
for mode = 1:2
    subplot(1,2,mode); hold on; axis([0 10 0 12]); axis off;
    if mode == 1, title('Standalone (SA): 5G NR + 5GC','Color','k'); else, title('Non-Standalone (NSA): LTE anchor + NR','Color','k'); end
    text(2.5,11.4,'User Plane','HorizontalAlignment','center','FontWeight','bold','Color','k');
    text(7.5,11.4,'Control Plane','HorizontalAlignment','center','FontWeight','bold','Color','k');
    up = {'SDAP','PDCP','RLC','MAC','PHY'}; upY = [9.6 8.2 5.0 3.7 2.4]; upC = {cCU,cCU,cDU,cDU,cDU};
    bx = {};
    for i = 1:5, bx(end+1,:) = {1, upY(i), 3.4, 1.1, up{i}, upC{i}}; end
    if mode == 1
        cp = {'NAS','RRC','PDCP','RLC','MAC','PHY'}; cpY = [9.6 8.2 6.8 5.0 3.7 2.4];
        cpC = {cCP,cCU,cCU,cDU,cDU,cDU};
        for i = 1:6, bx(end+1,:) = {5.6, cpY(i), 3.4, 1.1, cp{i}, cpC{i}}; end
    else
        bx(end+1,:) = {5.6, 9.6, 3.4, 1.1, 'NAS (via LTE core)', cLTE};
        bx(end+1,:) = {5.6, 8.2, 3.4, 1.1, 'LTE RRC (anchor)', cLTE};
        bx(end+1,:) = {5.6, 2.4, 3.4, 3.7, {'LTE eNB anchor:','PDCP, RLC,','MAC, PHY'}, cLTE};
    end
    for i = 1:size(bx,1)
        rectangle('Position',[bx{i,1} bx{i,2} bx{i,3} bx{i,4}],'FaceColor',bx{i,6},'EdgeColor','k','LineWidth',1.2);
        text(bx{i,1}+bx{i,3}/2, bx{i,2}+bx{i,4}/2, bx{i,5}, 'HorizontalAlignment','center','Color','k','FontSize',9);
    end
    plot([0.3 9.7],[6.55 6.55],'r--','LineWidth',2);
    text(0.1,6.95,'CU','Color','r','FontWeight','bold');
    text(0.1,6.15,'DU','Color','r','FontWeight','bold');
    text(4.85,6.55,'F1 / fronthaul','Color','r','HorizontalAlignment','center','BackgroundColor','w');
    text(5,1.6,'Radio interface (UE)','HorizontalAlignment','center','Color','k');
end
disp('SA : CU = SDAP, PDCP, RRC, NAS | DU = RLC, MAC, PHY');
disp('NSA: CU/DU split applies to the NR user plane; control plane is anchored at the LTE eNB (LTE RRC / NAS via LTE core)');
```

---

## Q11

**(a)** Measure the radiation characteristics of a pyramidal horn antenna in the H plane. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Analyze the throughput vs Fronthaul Latency performance of a 5G CU-DU split architecture.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q11 (b)
fh = 0:0.5:5;
Pcu = 1; Pdu = 0.5;
baseSA = 1; baseNSA = 1.2; tau = 10;
latSA  = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;
thrSA  = baseSA ./(1 + latSA/tau);
thrNSA = baseNSA./(1 + latNSA/tau);
figure;
plot(fh,thrSA,'-o',fh,thrNSA,'-s','LineWidth',1.5); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Throughput (Gbps)');
title('Throughput vs Fronthaul Latency for SA and NSA 5G Modes'); legend('SA','NSA','Location','northeast');
disp('  Fronthaul_ms   Thr_SA_Gbps   Thr_NSA_Gbps'); disp([fh(:) thrSA(:) thrNSA(:)]);
fprintf('Throughput loss for 0 -> 5 ms fronthaul: SA %.1f %%, NSA %.1f %%\n', 100*(1-thrSA(end)/thrSA(1)), 100*(1-thrNSA(end)/thrNSA(1)));
```

---

## Q12

**(a)** Using the RADAR range equation, simulate the detection of a target at varying distances. Analyze the impact of range and radar cross-section on received signal power and detection capability. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Analyze the impact of 5G numerologies on slot duration and frame structure for mu=2 and mu=3.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q12 (b)
mus = [2 3];

nRB = 52;
fprintf('%-3s %-9s %-10s %-11s %-12s %-12s %-10s\n','mu','SCS(kHz)','Slot(ms)','Slots/sf','Slots/frame','Sym/frame','Tsym(us)');
for mu = mus
    scs = 15*2^mu;
    c = nrCarrierConfig;
    c.SubcarrierSpacing = scs;
    c.NSizeGrid = nRB;
    rg = nrResourceGrid(c);
    rg(:) = ((2*randi([0 1],size(rg))-1) + 1j*(2*randi([0 1],size(rg))-1))/sqrt(2);
    [wave,info] = nrOFDMModulate(c,rg);
    tms = (0:numel(wave)-1)/info.SampleRate*1e3;

    figure;
    subplot(2,1,1); plot(tms,abs(wave)); grid on;
    xlabel('Time (ms)'); ylabel('|x(t)|');
    title(['Time-domain signal | mu = ' num2str(mu) ', SCS = ' num2str(scs) ' kHz']);
    subplot(2,1,2); imagesc(abs(rg)); axis xy; colorbar;
    xlabel('OFDM symbol'); ylabel('Subcarrier'); title(['Resource grid magnitude | mu = ' num2str(mu)]);

    slotMs = numel(wave)/info.SampleRate*1e3;
    fprintf('%-3d %-9d %-10.4f %-11d %-12d %-12d %-10.3f\n', mu, scs, slotMs, 2^mu, 10*2^mu, 14*10*2^mu, 1e3/scs);
end
```

---

## Q13

**(a)** Design and simulate a microstrip transmission line using ANSYS HFSS and obtain its S parameters. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Analyze the Latency vs Fronthaul Latency performance of a 5G CU-DU split architecture in SA and NSA modes.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q13 (b)
fh = 0:0.5:5;
Pcu = 1; Pdu = 0.5;
latSA  = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;
figure;
plot(fh,latSA,'-o',fh,latNSA,'-s','LineWidth',1.5); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Total end-to-end latency (ms)');
title('Latency vs Fronthaul Latency for SA and NSA 5G Modes'); legend('SA','NSA','Location','northwest');
disp('  Fronthaul_ms   Latency_SA_ms   Latency_NSA_ms'); disp([fh(:) latSA(:) latNSA(:)]);
fprintf('Latency increase for 0 -> 5 ms fronthaul: SA +%.1f ms, NSA +%.1f ms\n', latSA(end)-latSA(1), latNSA(end)-latNSA(1));
```

---

## Q14

**(a)** Design and simulate a Hybrid ring coupler using ANSYS HFSS and obtain its S parameters. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Analyze the throughput vs Fronthaul Latency performance of a 5G CU-DU split architecture in SA and NSA Modes.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q14 (b)
fh = 0:0.5:5;
Pcu = 1; Pdu = 0.5;
baseSA = 1; baseNSA = 1.2; tau = 10;
latSA  = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;
thrSA  = baseSA ./(1 + latSA/tau);
thrNSA = baseNSA./(1 + latNSA/tau);
figure;
plot(fh,thrSA,'-o',fh,thrNSA,'-s','LineWidth',1.5); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Throughput (Gbps)');
title('Throughput vs Fronthaul Latency for SA and NSA 5G Modes'); legend('SA','NSA','Location','northeast');
disp('  Fronthaul_ms   Thr_SA_Gbps   Thr_NSA_Gbps'); disp([fh(:) thrSA(:) thrNSA(:)]);
fprintf('Throughput loss for 0 -> 5 ms fronthaul: SA %.1f %%, NSA %.1f %%\n', 100*(1-thrSA(end)/thrSA(1)), 100*(1-thrNSA(end)/thrNSA(1)));
```

---

## Q15

**(a)** Design a rectangular microstrip patch antenna for X-band operation. Simulate the patch antenna using HFSS and obtain the S parameter plot. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate OFDM waveforms using QPSK, 16QAM, 64-QAM modulation schemes. Analyze BER vs SNR.

```matlab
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
```

---

## Q16

**(a)** Design a rectangular microstrip patch antenna for X-band operation. Simulate a microstrip patch antenna using HFSS and obtain the radiation pattern plot. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate OFDM waveforms using QPSK, 16QAM, 64-QAM modulation schemes. Analyze OFDM Time-domain waveforms.

```matlab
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
```

---

## Q17

**(a)** Using a reflex klystron source operating in the X-band, study the mode curves and determine the relationship between repeller voltage and output power. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate the CU-DU split architecture of a 5G base station and provide its protocol stack representation in SA and NA modes.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q17 (b)
figure('Position',[100 100 1200 650],'Color','w');
cCU = [0.80 0.88 1.00]; cDU = [1.00 0.88 0.75]; cLTE = [0.85 1.00 0.85]; cCP = [0.95 0.80 0.95];
for mode = 1:2
    subplot(1,2,mode); hold on; axis([0 10 0 12]); axis off;
    if mode == 1, title('Standalone (SA): 5G NR + 5GC','Color','k'); else, title('Non-Standalone (NSA): LTE anchor + NR','Color','k'); end
    text(2.5,11.4,'User Plane','HorizontalAlignment','center','FontWeight','bold','Color','k');
    text(7.5,11.4,'Control Plane','HorizontalAlignment','center','FontWeight','bold','Color','k');
    up = {'SDAP','PDCP','RLC','MAC','PHY'}; upY = [9.6 8.2 5.0 3.7 2.4]; upC = {cCU,cCU,cDU,cDU,cDU};
    bx = {};
    for i = 1:5, bx(end+1,:) = {1, upY(i), 3.4, 1.1, up{i}, upC{i}}; end
    if mode == 1
        cp = {'NAS','RRC','PDCP','RLC','MAC','PHY'}; cpY = [9.6 8.2 6.8 5.0 3.7 2.4];
        cpC = {cCP,cCU,cCU,cDU,cDU,cDU};
        for i = 1:6, bx(end+1,:) = {5.6, cpY(i), 3.4, 1.1, cp{i}, cpC{i}}; end
    else
        bx(end+1,:) = {5.6, 9.6, 3.4, 1.1, 'NAS (via LTE core)', cLTE};
        bx(end+1,:) = {5.6, 8.2, 3.4, 1.1, 'LTE RRC (anchor)', cLTE};
        bx(end+1,:) = {5.6, 2.4, 3.4, 3.7, {'LTE eNB anchor:','PDCP, RLC,','MAC, PHY'}, cLTE};
    end
    for i = 1:size(bx,1)
        rectangle('Position',[bx{i,1} bx{i,2} bx{i,3} bx{i,4}],'FaceColor',bx{i,6},'EdgeColor','k','LineWidth',1.2);
        text(bx{i,1}+bx{i,3}/2, bx{i,2}+bx{i,4}/2, bx{i,5}, 'HorizontalAlignment','center','Color','k','FontSize',9);
    end
    plot([0.3 9.7],[6.55 6.55],'r--','LineWidth',2);
    text(0.1,6.95,'CU','Color','r','FontWeight','bold');
    text(0.1,6.15,'DU','Color','r','FontWeight','bold');
    text(4.85,6.55,'F1 / fronthaul','Color','r','HorizontalAlignment','center','BackgroundColor','w');
    text(5,1.6,'Radio interface (UE)','HorizontalAlignment','center','Color','k');
end
disp('SA : CU = SDAP, PDCP, RRC, NAS | DU = RLC, MAC, PHY');
disp('NSA: CU/DU split applies to the NR user plane; control plane is anchored at the LTE eNB (LTE RRC / NAS via LTE core)');
```

---

## Q18

**(a)** Measure the radiation characteristics of a pyramidal horn antenna in the E plane. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate the mapping of PUCCH and PRACH in the uplink grid and identify the resources allocated for uplink control information.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q18 (b)
nSC = 72; nSym = 14; snr = 15;
map = 3*ones(nSC,nSym);
map(25:48,1:6) = 1;
map(1:12,1:7) = 2;
map(61:72,8:14) = 2;

rg = zeros(nSC,nSym);
n = (0:138)';
zc = exp(-1j*pi*25*n.*(n+1)/139);
nP = nnz(map==1);
rg(map==1) = zc(mod(0:nP-1,139)+1);
cb = randi([0 1],nnz(map==2),1);
rg(map==2) = pskmod(cb,2);
db = randi([0 1],2*nnz(map==3),1);
tx = pskmod(db,4,pi/4,'gray','InputType','bit');
rg(map==3) = tx;

figure; imagesc(map); axis xy;
colormap([1 0 0; 0 0 1; 0 1 0]);
xlabel('OFDM symbol'); ylabel('Subcarrier');
title('Uplink resource allocation: Red = PRACH, Blue = PUCCH, Green = PUSCH');

rx = awgn(rg,snr,'measured');
rd = rx(map==3);
bh = pskdemod(rd,4,pi/4,'gray','OutputType','bit');
ber = mean(bh~=db)

figure; plot(tx,'bo'); grid on; axis square; xlabel('In-phase'); ylabel('Quadrature'); title('Transmitted constellation (QPSK)');
figure; plot(rd,'r.'); hold on; plot(tx,'ko'); grid on; axis square;
xlabel('In-phase'); ylabel('Quadrature'); title('Received PUSCH constellation (SNR = 15 dB)');
figure; imagesc(abs(rx)); axis xy; colorbar; xlabel('OFDM symbol'); ylabel('Subcarrier'); title('Received signal magnitude at gNB');

fprintf('PRACH : %d REs (subcarriers 25-48, symbols 1-6)\n', nnz(map==1));
fprintf('PUCCH : %d REs (subcarriers 1-12 symbols 1-7 and subcarriers 61-72 symbols 8-14)\n', nnz(map==2));
fprintf('PUSCH : %d REs\n', nnz(map==3));
```

---

## Q19

**(a)** Measure the radiation characteristics of a pyramidal horn antenna in the H plane. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate the mapping of PUCCH and PRACH in the uplink grid and identify the resources allocated for uplink control information.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q19 (b)
nSC = 72; nSym = 14; snr = 15;
map = 3*ones(nSC,nSym);
map(25:48,1:6) = 1;
map(1:12,1:7) = 2;
map(61:72,8:14) = 2;

rg = zeros(nSC,nSym);
n = (0:138)';
zc = exp(-1j*pi*25*n.*(n+1)/139);
nP = nnz(map==1);
rg(map==1) = zc(mod(0:nP-1,139)+1);
cb = randi([0 1],nnz(map==2),1);
rg(map==2) = pskmod(cb,2);
db = randi([0 1],2*nnz(map==3),1);
tx = pskmod(db,4,pi/4,'gray','InputType','bit');
rg(map==3) = tx;

figure; imagesc(map); axis xy;
colormap([1 0 0; 0 0 1; 0 1 0]);
xlabel('OFDM symbol'); ylabel('Subcarrier');
title('Uplink resource allocation: Red = PRACH, Blue = PUCCH, Green = PUSCH');

rx = awgn(rg,snr,'measured');
rd = rx(map==3);
bh = pskdemod(rd,4,pi/4,'gray','OutputType','bit');
ber = mean(bh~=db)

figure; plot(tx,'bo'); grid on; axis square; xlabel('In-phase'); ylabel('Quadrature'); title('Transmitted constellation (QPSK)');
figure; plot(rd,'r.'); hold on; plot(tx,'ko'); grid on; axis square;
xlabel('In-phase'); ylabel('Quadrature'); title('Received PUSCH constellation (SNR = 15 dB)');
figure; imagesc(abs(rx)); axis xy; colorbar; xlabel('OFDM symbol'); ylabel('Subcarrier'); title('Received signal magnitude at gNB');

fprintf('PRACH : %d REs (subcarriers 25-48, symbols 1-6)\n', nnz(map==1));
fprintf('PUCCH : %d REs (subcarriers 1-12 symbols 1-7 and subcarriers 61-72 symbols 8-14)\n', nnz(map==2));
fprintf('PUSCH : %d REs\n', nnz(map==3));
```

---

## Q20

**(a)** Using the RADAR range equation, simulate the detection of a target at varying distances. Analyze the impact of range and radar cross-section on received signal power and detection capability. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate the 5G NR downlink transmit waveform including data and CSI-RS. Model a MIMO wireless channel and add AWGN noise. Plot and distinguish the transmitted signal, noise signal, and received signal waveforms and received signal without beamforming.

```matlab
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
```

---

## Q21

**(a)** Design and simulate a microstrip transmission line using ANSYS HFSS and obtain its S parameters. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate the 5G NR downlink transmit waveform including data and CSI-RS. Model a MIMO wireless channel and add AWGN noise. Estimate the channel using CSI-RS and apply Equal Gain Transmission (EGT) beamforming. Plot and distinguish the transmitted signal, noise signal, and received signal waveforms and EGT beamformed signal.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q21 (b)
bfmode = 'egt';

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
```

---

## Q22

**(a)** Design and simulate a Hybrid ring coupler using ANSYS HFSS and obtain its S parameters. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Generate the 5G NR downlink transmit waveform including data and CSI-RS. Model a MIMO wireless channel and add AWGN noise. Estimate the channel using CSI-RS and apply Maximum Ratio Transmission (MRT) beamforming. Plot and distinguish the transmitted signal, noise signal, and received signal waveforms and MRT beamformed signal.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q22 (b)
bfmode = 'mrt';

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
```

---

## Q23

**(a)** Design a rectangular microstrip patch antenna for X-band operation. Simulate the patch antenna using HFSS and obtain the S parameter plot. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate and analyze the impact of 5G numerologies on slot duration and frame structure for mu=2 and mu=3.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q23 (b)
mus = [2 3];

nRB = 52;
fprintf('%-3s %-9s %-10s %-11s %-12s %-12s %-10s\n','mu','SCS(kHz)','Slot(ms)','Slots/sf','Slots/frame','Sym/frame','Tsym(us)');
for mu = mus
    scs = 15*2^mu;
    c = nrCarrierConfig;
    c.SubcarrierSpacing = scs;
    c.NSizeGrid = nRB;
    rg = nrResourceGrid(c);
    rg(:) = ((2*randi([0 1],size(rg))-1) + 1j*(2*randi([0 1],size(rg))-1))/sqrt(2);
    [wave,info] = nrOFDMModulate(c,rg);
    tms = (0:numel(wave)-1)/info.SampleRate*1e3;

    figure;
    subplot(2,1,1); plot(tms,abs(wave)); grid on;
    xlabel('Time (ms)'); ylabel('|x(t)|');
    title(['Time-domain signal | mu = ' num2str(mu) ', SCS = ' num2str(scs) ' kHz']);
    subplot(2,1,2); imagesc(abs(rg)); axis xy; colorbar;
    xlabel('OFDM symbol'); ylabel('Subcarrier'); title(['Resource grid magnitude | mu = ' num2str(mu)]);

    slotMs = numel(wave)/info.SampleRate*1e3;
    fprintf('%-3d %-9d %-10.4f %-11d %-12d %-12d %-10.3f\n', mu, scs, slotMs, 2^mu, 10*2^mu, 14*10*2^mu, 1e3/scs);
end
```

---

## Q24

**(a)** Design a rectangular microstrip patch antenna for X-band operation. Simulate a microstrip patch antenna using HFSS and obtain the radiation pattern plot. - *hardware or ANSYS HFSS experiment, no MATLAB code*

**(b)** Simulate and analyze the impact of 5G numerologies on slot duration and frame structure for mu=0 and mu=1.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q24 (b)
mus = [0 1];

nRB = 52;
fprintf('%-3s %-9s %-10s %-11s %-12s %-12s %-10s\n','mu','SCS(kHz)','Slot(ms)','Slots/sf','Slots/frame','Sym/frame','Tsym(us)');
for mu = mus
    scs = 15*2^mu;
    c = nrCarrierConfig;
    c.SubcarrierSpacing = scs;
    c.NSizeGrid = nRB;
    rg = nrResourceGrid(c);
    rg(:) = ((2*randi([0 1],size(rg))-1) + 1j*(2*randi([0 1],size(rg))-1))/sqrt(2);
    [wave,info] = nrOFDMModulate(c,rg);
    tms = (0:numel(wave)-1)/info.SampleRate*1e3;

    figure;
    subplot(2,1,1); plot(tms,abs(wave)); grid on;
    xlabel('Time (ms)'); ylabel('|x(t)|');
    title(['Time-domain signal | mu = ' num2str(mu) ', SCS = ' num2str(scs) ' kHz']);
    subplot(2,1,2); imagesc(abs(rg)); axis xy; colorbar;
    xlabel('OFDM symbol'); ylabel('Subcarrier'); title(['Resource grid magnitude | mu = ' num2str(mu)]);

    slotMs = numel(wave)/info.SampleRate*1e3;
    fprintf('%-3d %-9d %-10.4f %-11d %-12d %-12d %-10.3f\n', mu, scs, slotMs, 2^mu, 10*2^mu, 14*10*2^mu, 1e3/scs);
end
```

---

## Q25

**(a)** Implement and analyze the impact of 5G numerologies and its impact on frame structure for mu=0,1,2,3.

**(b)** Simulate and analyze the Latency vs Fronthaul Latency and Throughput vs Fronthaul Latency performance of a 5G CU-DU split architecture in SA and NSA modes.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q25 (a)
mus = 0:3;

nRB = 52;
fprintf('%-3s %-9s %-10s %-11s %-12s %-12s %-10s\n','mu','SCS(kHz)','Slot(ms)','Slots/sf','Slots/frame','Sym/frame','Tsym(us)');
for mu = mus
    scs = 15*2^mu;
    c = nrCarrierConfig;
    c.SubcarrierSpacing = scs;
    c.NSizeGrid = nRB;
    rg = nrResourceGrid(c);
    rg(:) = ((2*randi([0 1],size(rg))-1) + 1j*(2*randi([0 1],size(rg))-1))/sqrt(2);
    [wave,info] = nrOFDMModulate(c,rg);
    tms = (0:numel(wave)-1)/info.SampleRate*1e3;

    figure;
    subplot(2,1,1); plot(tms,abs(wave)); grid on;
    xlabel('Time (ms)'); ylabel('|x(t)|');
    title(['Time-domain signal | mu = ' num2str(mu) ', SCS = ' num2str(scs) ' kHz']);
    subplot(2,1,2); imagesc(abs(rg)); axis xy; colorbar;
    xlabel('OFDM symbol'); ylabel('Subcarrier'); title(['Resource grid magnitude | mu = ' num2str(mu)]);

    slotMs = numel(wave)/info.SampleRate*1e3;
    fprintf('%-3d %-9d %-10.4f %-11d %-12d %-12d %-10.3f\n', mu, scs, slotMs, 2^mu, 10*2^mu, 14*10*2^mu, 1e3/scs);
end

% Q25 (b)
fh = 0:0.5:5;
Pcu = 1; Pdu = 0.5;
latSA  = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;
figure;
plot(fh,latSA,'-o',fh,latNSA,'-s','LineWidth',1.5); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Total end-to-end latency (ms)');
title('Latency vs Fronthaul Latency for SA and NSA 5G Modes'); legend('SA','NSA','Location','northwest');
disp('  Fronthaul_ms   Latency_SA_ms   Latency_NSA_ms'); disp([fh(:) latSA(:) latNSA(:)]);
fprintf('Latency increase for 0 -> 5 ms fronthaul: SA +%.1f ms, NSA +%.1f ms\n', latSA(end)-latSA(1), latNSA(end)-latNSA(1));

fh = 0:0.5:5;
Pcu = 1; Pdu = 0.5;
baseSA = 1; baseNSA = 1.2; tau = 10;
latSA  = Pcu + Pdu + fh;
latNSA = Pcu + Pdu + 0.5*fh;
thrSA  = baseSA ./(1 + latSA/tau);
thrNSA = baseNSA./(1 + latNSA/tau);
figure;
plot(fh,thrSA,'-o',fh,thrNSA,'-s','LineWidth',1.5); grid on;
xlabel('Fronthaul latency (ms)'); ylabel('Throughput (Gbps)');
title('Throughput vs Fronthaul Latency for SA and NSA 5G Modes'); legend('SA','NSA','Location','northeast');
disp('  Fronthaul_ms   Thr_SA_Gbps   Thr_NSA_Gbps'); disp([fh(:) thrSA(:) thrNSA(:)]);
fprintf('Throughput loss for 0 -> 5 ms fronthaul: SA %.1f %%, NSA %.1f %%\n', 100*(1-thrSA(end)/thrSA(1)), 100*(1-thrNSA(end)/thrNSA(1)));
```

---

## Q26

**(a)** Using MATLAB, study the evolution of digital modulation schemes 1G, 2G, 3G, 4G and 5G analyze and compare their BER performance.

**(b)** Simulate the CU-DU split architecture of a 5G base station and provide its protocol stack representation in SA and NA modes.

```matlab
clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q26 (a)
sel = 1:6;

N = 1e5; EbN0dB = 0:2:20; sps = 8; nS = numel(EbN0dB);
bits = randi([0 1],N,1);
mm = repelem(2*bits-1,sps);
tt = (0:N*sps-1).';

sAM = (1+0.5*mm).*cos(2*pi*tt/4);
sFM = exp(1j*2*pi*0.0625*cumsum(mm));
gm = comm.GMSKModulator('BitInput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps);
gd = comm.GMSKDemodulator('BitOutput',true,'BandwidthTimeProduct',0.3,'PulseLength',4,'SamplesPerSymbol',sps,'TracebackDepth',16);
sG = gm(bits);
Eb = [sum(sAM.^2) sum(abs(sFM).^2) sum(abs(sG).^2)]/N;

ber = zeros(6,nS); Mq = [4 16 64];
for k = 1:nS
    g = 10^(EbN0dB(k)/10);
    if any(sel==1)
        r = sAM + sqrt(Eb(1)/g/2)*randn(size(sAM));
        e = mean(reshape(abs(hilbert(r)),sps,[]),1).';
        ber(1,k) = mean((e>1)~=bits);
    end
    if any(sel==2)
        r = sFM + sqrt(Eb(2)/g/2)*(randn(size(sFM))+1j*randn(size(sFM)));
        d = angle(r(2:end).*conj(r(1:end-1))); d = [d; d(end)];
        ber(2,k) = mean((mean(reshape(d,sps,[]),1).'>0)~=bits);
    end
    if any(sel==3)
        r = sG + sqrt(Eb(3)/g/2)*(randn(size(sG))+1j*randn(size(sG)));
        bh = gd(r); release(gd);
        ber(3,k) = mean(bh(17:end)~=bits(1:end-16));
    end
    for q = 1:3
        if any(sel==3+q)
            M = Mq(q); kb = log2(M); n = floor(numel(bits)/kb)*kb; b = bits(1:n);
            tx = qammod(b,M,'gray','InputType','bit','UnitAveragePower',true);
            rx = tx + sqrt(1/(kb*g)/2)*(randn(size(tx))+1j*randn(size(tx)));
            bh = qamdemod(rx,M,'gray','OutputType','bit','UnitAveragePower',true);
            ber(3+q,k) = mean(bh~=b);
        end
    end
end

x = 10.^(EbN0dB/10);
th = nan(6,nS);
th(4,:) = 0.5*erfc(sqrt(x));  th(5,:) = 3/8*erfc(sqrt(0.4*x));  th(6,:) = 7/24*erfc(sqrt(x/7));
names = {'1G AM','1G FM','2G GMSK','3G QPSK','4G 16-QAM','5G 64-QAM'};

figure;
semilogy(EbN0dB,max(ber(sel,:).',5e-6),'-o','LineWidth',1.5); hold on;
ts = sel(sel>=4);
if ~isempty(ts), semilogy(EbN0dB,th(ts,:).','k--'); end
grid on; ylim([1e-6 1]);
xlabel('Eb/N0 (dB)'); ylabel('BER'); title('BER vs SNR');
if isempty(ts), legend(names(sel)); else, legend([names(sel) {'Theory'}]); end

fprintf('Eb/N0 (dB): %s\n', mat2str(EbN0dB));
for i = sel, fprintf('%-10s BER: %s\n', names{i}, mat2str(ber(i,:),3)); end

% Q26 (b)
figure('Position',[100 100 1200 650],'Color','w');
cCU = [0.80 0.88 1.00]; cDU = [1.00 0.88 0.75]; cLTE = [0.85 1.00 0.85]; cCP = [0.95 0.80 0.95];
for mode = 1:2
    subplot(1,2,mode); hold on; axis([0 10 0 12]); axis off;
    if mode == 1, title('Standalone (SA): 5G NR + 5GC','Color','k'); else, title('Non-Standalone (NSA): LTE anchor + NR','Color','k'); end
    text(2.5,11.4,'User Plane','HorizontalAlignment','center','FontWeight','bold','Color','k');
    text(7.5,11.4,'Control Plane','HorizontalAlignment','center','FontWeight','bold','Color','k');
    up = {'SDAP','PDCP','RLC','MAC','PHY'}; upY = [9.6 8.2 5.0 3.7 2.4]; upC = {cCU,cCU,cDU,cDU,cDU};
    bx = {};
    for i = 1:5, bx(end+1,:) = {1, upY(i), 3.4, 1.1, up{i}, upC{i}}; end
    if mode == 1
        cp = {'NAS','RRC','PDCP','RLC','MAC','PHY'}; cpY = [9.6 8.2 6.8 5.0 3.7 2.4];
        cpC = {cCP,cCU,cCU,cDU,cDU,cDU};
        for i = 1:6, bx(end+1,:) = {5.6, cpY(i), 3.4, 1.1, cp{i}, cpC{i}}; end
    else
        bx(end+1,:) = {5.6, 9.6, 3.4, 1.1, 'NAS (via LTE core)', cLTE};
        bx(end+1,:) = {5.6, 8.2, 3.4, 1.1, 'LTE RRC (anchor)', cLTE};
        bx(end+1,:) = {5.6, 2.4, 3.4, 3.7, {'LTE eNB anchor:','PDCP, RLC,','MAC, PHY'}, cLTE};
    end
    for i = 1:size(bx,1)
        rectangle('Position',[bx{i,1} bx{i,2} bx{i,3} bx{i,4}],'FaceColor',bx{i,6},'EdgeColor','k','LineWidth',1.2);
        text(bx{i,1}+bx{i,3}/2, bx{i,2}+bx{i,4}/2, bx{i,5}, 'HorizontalAlignment','center','Color','k','FontSize',9);
    end
    plot([0.3 9.7],[6.55 6.55],'r--','LineWidth',2);
    text(0.1,6.95,'CU','Color','r','FontWeight','bold');
    text(0.1,6.15,'DU','Color','r','FontWeight','bold');
    text(4.85,6.55,'F1 / fronthaul','Color','r','HorizontalAlignment','center','BackgroundColor','w');
    text(5,1.6,'Radio interface (UE)','HorizontalAlignment','center','Color','k');
end
disp('SA : CU = SDAP, PDCP, RRC, NAS | DU = RLC, MAC, PHY');
disp('NSA: CU/DU split applies to the NR user plane; control plane is anchored at the LTE eNB (LTE RRC / NAS via LTE core)');
```
