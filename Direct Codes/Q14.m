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
