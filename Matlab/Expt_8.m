%% EXPERIMENT 8: 5G CU-DU split - SA vs NSA latency and throughput
clear; clc; close all;
fhLat = 0:0.25:5; proc = 0.50 + 0.30; alpha = 0.20;     % proc = CU + DU processing (ms)

latSA  = proc + fhLat;            % SA: full fronthaul contribution
latNSA = proc + 0.5*fhLat;        % NSA: LTE anchor halves it
thrSA  = 1000 ./ (1 + alpha*latSA);
thrNSA = 1200 ./ (1 + alpha*latNSA);

disp(table(fhLat(:),latSA(:),latNSA(:),thrSA(:),thrNSA(:), 'VariableNames', ...
    {'Fronthaul_ms','Lat_SA_ms','Lat_NSA_ms','Thr_SA_Mbps','Thr_NSA_Mbps'}));

%% Plots 1-2: latency and throughput
D = {latSA,latNSA; thrSA,thrNSA};
nm = {'Latency','Throughput'}; yl = {'Total End-to-End Latency (ms)','Throughput (Mbps)'};
loc = {'northwest','northeast'};
for p = 1:2
    figure('Name',[nm{p} ' vs Fronthaul']);
    plot(fhLat,D{p,1},'b-o','LineWidth',1.5); hold on; plot(fhLat,D{p,2},'r-s','LineWidth',1.5);
    grid on; xlabel('Fronthaul Latency (ms)'); ylabel(yl{p});
    title([nm{p} ' vs Fronthaul Latency for SA and NSA 5G Modes']);
    legend('SA','NSA','Location',loc{p});
end

%% Plot 3: protocol stack (CU-DU split)
figure('Name','Protocol Stack','Position',[100 100 1100 520]);
cCU = [.6 .8 1]; cDU = [1 .8 .6]; cLTE = [.75 1 .75]; cCore = [.9 .75 1];
ttl = {'SA mode: CU-DU split','NSA mode: LTE anchor + NR CU-DU split'};
hd  = {{'User Plane','Control Plane'},{'User Plane (NR)','Control Plane (LTE)'}};
cpL = {{'NAS','RRC','PDCP'},{'NAS (EPC)','LTE RRC','LTE PDCP'}};
cpC = {{cCore,cCU,cCU},{cCore,cLTE,cLTE}};
f1  = {[5 5.55 NaN],[2 5.55 NaN]}; f1t = {'--- F1 interface (fronthaul) ---','--- F1 (fronthaul) ---'};
lgN = {{'CU','DU','5GC'},{'CU','DU','LTE anchor','Core'}};
lgC = {{cCU,cDU,cCore},{cCU,cDU,cLTE,cCore}};
uL = {'SDAP','PDCP','RLC','MAC','PHY'}; uY = [7.5 6.2 3.6 2.3 1.0]; uC = {cCU,cCU,cDU,cDU,cDU};
cY = [7.5 6.2 4.9];
for p = 1:2
    subplot(1,2,p); hold on; axis off; xlim([0 10]); ylim([0 10]); title(ttl{p});
    text(2.0,9.4,hd{p}{1},'HorizontalAlignment','center','FontWeight','bold');
    text(7.0,9.4,hd{p}{2},'HorizontalAlignment','center','FontWeight','bold');
    for q = 1:5, blk(0.5,uY(q),3,1,uL{q},uC{q}); end
    for q = 1:3, blk(5.5,cY(q),3,1,cpL{p}{q},cpC{p}{q}); end
    text(f1{p}(1),f1{p}(2),f1t{p},'HorizontalAlignment','center','Color','r');
    for i = 1:numel(lgN{p})
        rectangle('Position',[0.2+(i-1)*2.4 -0.1 0.4 0.4],'FaceColor',lgC{p}{i});
        text(0.2+(i-1)*2.4+0.5,0.1,lgN{p}{i},'FontSize',8);
    end
end

function blk(x,y,w,h,label,col)
    rectangle('Position',[x y w h],'FaceColor',col,'EdgeColor','k','LineWidth',1.2);
    text(x+w/2,y+h/2,label,'HorizontalAlignment','center','FontWeight','bold');
end
