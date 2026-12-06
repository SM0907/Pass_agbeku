clear; clc; close all;
try, s = settings; s.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q17 (b)
cCU = [0.80 0.88 1.00]; cDU = [1.00 0.88 0.75]; cLTE = [0.85 1.00 0.85]; cNAS = [0.95 0.80 0.95];
figure('Position',[100 100 1200 650], 'Color','w');
for mode = 1:2
    subplot(1,2,mode); hold on; axis([0 10 0 12]); axis off;
    if mode == 1
        title('Standalone (SA): 5G NR + 5GC', 'Color','k');
        boxes = {1,9.6,'SDAP',cCU; 1,8.2,'PDCP',cCU; 1,5.0,'RLC',cDU; 1,3.7,'MAC',cDU; 1,2.4,'PHY',cDU; ...
                 5.6,9.6,'NAS (UE - 5GC)',cNAS; 5.6,8.2,'RRC',cCU; 5.6,6.8,'PDCP',cCU; 5.6,5.0,'RLC',cDU; 5.6,3.7,'MAC',cDU; 5.6,2.4,'PHY',cDU};
    else
        title('Non-Standalone (NSA): LTE anchor + NR', 'Color','k');
        boxes = {1,9.6,'SDAP',cCU; 1,8.2,'PDCP',cCU; 1,5.0,'RLC',cDU; 1,3.7,'MAC',cDU; 1,2.4,'PHY',cDU; ...
                 5.6,9.6,'NAS (via LTE core)',cLTE; 5.6,8.2,'LTE RRC (anchor)',cLTE};
    end
    for i = 1:size(boxes,1)
        rectangle('Position',[boxes{i,1} boxes{i,2} 3.4 1.1], 'FaceColor',boxes{i,4}, 'EdgeColor','k', 'LineWidth',1.2);
        text(boxes{i,1}+1.7, boxes{i,2}+0.55, boxes{i,3}, 'HorizontalAlignment','center', 'Color','k');
    end
    if mode == 2
        rectangle('Position',[5.6 2.4 3.4 3.7], 'FaceColor',cLTE, 'EdgeColor','k', 'LineWidth',1.2);
        text(7.3, 4.25, {'LTE eNB anchor:','PDCP, RLC,','MAC, PHY'}, 'HorizontalAlignment','center', 'Color','k');
    end
    text(2.7, 11.4, 'User Plane', 'HorizontalAlignment','center', 'FontWeight','bold', 'Color','k');
    text(7.3, 11.4, 'Control Plane', 'HorizontalAlignment','center', 'FontWeight','bold', 'Color','k');
    plot([0.3 9.7], [6.55 6.55], 'r--', 'LineWidth',2);
    text(0.1, 6.95, 'CU', 'Color','r', 'FontWeight','bold');
    text(0.1, 6.15, 'DU', 'Color','r', 'FontWeight','bold');
    text(4.85, 6.55, 'F1 / fronthaul', 'Color','r', 'HorizontalAlignment','center', 'BackgroundColor','w');
    text(5, 1.6, 'Radio interface (UE)', 'HorizontalAlignment','center', 'Color','k');
end
sgtitle('5G Base Station Protocol Stack: CU-DU Split in SA vs NSA Modes');
disp('SA : CU = SDAP, PDCP, RRC | DU = RLC, MAC, PHY | NAS runs between UE and 5G core');
disp('NSA: NR user plane is split between CU and DU; control plane is anchored at the LTE eNB (LTE RRC, NAS via LTE core)');
