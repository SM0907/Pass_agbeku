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
