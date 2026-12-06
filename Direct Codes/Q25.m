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
