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
