clc; clear; close all;
try, st = settings; st.matlab.appearance.figure.GraphicsTheme.TemporaryValue = 'light'; catch, end

% Q24 (b)
mus = [0 1];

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
