function reproduction_diagnostics
% Isolate the gain-scale confound in Fig. 6 and audit the SC BER tail.
% These deterministic checks write the CSVs used by the report appendices.
root = fileparts(fileparts(mfilename('fullpath')));
dataDir = fullfile(root,'results','data');
figureDir = fullfile(root,'results','figures');
if ~isfolder(dataDir), mkdir(dataDir); end
if ~isfolder(figureDir), mkdir(figureDir); end

equalMean = ones(1,7);
unequal = [1 1.5 0.7 0.8 0.5 1.3 1.2];
assert(abs(mean(unequal)-1) < 1e-14);
snr = (0:40).';
families = ["PAM","QAM","PSK"];
gainData = cell(1,numel(families));
fig = figure(Visible="off",Color="white",Units="inches",Position=[1 1 9 4]);
cleanup = onCleanup(@() close(fig));
layout = tiledlayout(fig,1,2,TileSpacing="compact",Padding="compact");
left = nexttile(layout);
right = nexttile(layout);
hold(left,"on");
hold(right,"on");
colors = lines(3);

for i = 1:numel(families)
    modem = constellation(families(i),16);
    iid1 = rayleigh_df_ber(modem,snr.',equalMean,"SC").';
    iid5 = rayleigh_df_ber(modem,snr.',5*equalMean,"SC").';
    ind = rayleigh_df_ber(modem,snr.',unequal,"SC").';
    shifted = rayleigh_df_ber(modem,snr.'+10*log10(5),equalMean,"SC").';
    % Multiplying all lambdas by five is exactly a 6.99 dB shift.
    assert(max(abs(iid5-shifted)./iid5) < 1e-12);
    gainData{i} = table(snr,repmat(families(i),numel(snr),1),iid1,iid5,ind,ind./iid1, ...
        VariableNames=["snrDb","family","berIidMean1","berIidMean5","berInd","indToMatched"]);
    name = "16-"+families(i);
    plot(left,snr,iid1,"-",Color=colors(i,:),LineWidth=1.35,DisplayName=name+" equal");
    plot(left,snr,ind,"--",Color=colors(i,:),LineWidth=1.35,DisplayName=name+" unequal");
    plot(right,snr,ind./iid1,Color=colors(i,:),LineWidth=1.35,DisplayName=name);
end
set(left,YScale="log");
axes_labels(left,"Equal mean gain across both cases","Average bit error rate");
legend(left,Location="southwest",FontSize=8,NumColumns=2);
yline(right,1,":",HandleVisibility="off");
axes_labels(right,"Effect of redistributing link gains","BER unequal / BER equal");
legend(right,Location="best",FontSize=8);
writetable(vertcat(gainData{:}),fullfile(dataDir,'gain_matched.csv'));
save_pair(fig,fullfile(figureDir,'gain_matched'));
clear cleanup

pam = constellation("PAM",4);
snr = (0:40).';
tailData = cell(1,3);
fig = figure(Visible="off",Color="white",Units="inches",Position=[1 1 9 4]);
cleanup = onCleanup(@() close(fig));
layout = tiledlayout(fig,1,2,TileSpacing="compact",Padding="compact");
left = nexttile(layout);
right = nexttile(layout);
hold(left,"on");
hold(right,"on");
relayCounts = [0 3 6];
for i = 1:numel(relayCounts)
    n = relayCounts(i);
    lambda = [1 2*ones(1,n) 3*ones(1,n)];
    cdf = rayleigh_df_ber(pam,snr.',lambda,"SC","cdf").';
    closed = rayleigh_df_ber(pam,snr.',lambda,"SC","expansion").';
    relativeDifference = abs(closed-cdf)./cdf;
    slope = [NaN; -10*diff(log10(cdf))./diff(snr)];
    tailData{i} = table(snr,repmat(n,numel(snr),1),cdf,closed,relativeDifference,slope, ...
        VariableNames=["snrDb","nRelays","berCdf","berClosed","relativeDifference","effectiveOrder"]);
    name = "N = "+n;
    plot(left,snr,slope,Color=colors(i,:),LineWidth=1.35,DisplayName=name);
    yline(left,n+1,":",Color=colors(i,:),HandleVisibility="off");
    positive = relativeDifference > 0;
    plot(right,snr(positive),relativeDifference(positive),Color=colors(i,:), ...
        LineWidth=1.35,DisplayName=name);
end
axes_labels(left,"Local slope of the stable BER curve","Effective diversity order");
legend(left,Location="southeast",FontSize=8);
set(right,YScale="log");
axes_labels(right,"Closed-form cancellation","Relative difference vs. product CDF");
legend(right,Location="northwest",FontSize=8);
writetable(vertcat(tailData{:}),fullfile(dataDir,'sc_tail.csv'));
save_pair(fig,fullfile(figureDir,'sc_tail'));
end

function axes_labels(ax,heading,ylabelText)
title(ax,heading);
xlabel(ax,"Total transmit E_b/N_0 (dB)");
ylabel(ax,ylabelText);
grid(ax,"on");
box(ax,"on");
ax.FontSize = 10;
end

function save_pair(fig,prefix)
exportgraphics(fig,string(prefix)+".pdf",ContentType="vector");
exportgraphics(fig,string(prefix)+".png",Resolution=300);
end
