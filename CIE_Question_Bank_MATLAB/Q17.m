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
