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
