clear; clc; close all;

fh = 0:0.25:5;
proc = 0.5 + 0.3;
alpha = 0.2;

latSA = proc + fh;
latNSA = proc + 0.5*fh;

thrSA = 1000./(1+alpha*latSA);
thrNSA = 1000./(1+alpha*latNSA);

% ---- Figure 1 : Latency vs fronthaul latency (Q9b, Q13b, Q25b) ----
figure(1);
plot(fh, latSA, 'b-o', fh, latNSA, 'r-s', 'LineWidth', 1.5); grid on;
xlabel('Fronthaul Latency (ms)'); ylabel('Total End-to-End Latency (ms)');
title('Latency vs Fronthaul Latency for SA and NSA 5G Modes');
% ---- Figure 2 : Throughput vs fronthaul latency (Q8b, Q11b, Q14b, Q25b) ----
figure(2);
plot(fh, thrSA, 'b-o', fh, thrNSA, 'r-s', 'LineWidth', 1.5); grid on;
xlabel('Fronthaul Latency (ms)'); ylabel('Throughput (Mbps)');
title('Throughput vs Fronthaul Latency for SA and NSA 5G Modes');