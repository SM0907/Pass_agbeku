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
