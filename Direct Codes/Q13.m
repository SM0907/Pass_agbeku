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
