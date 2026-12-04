function export_results_figure(number,data,prefix)
% Render vector PDF for LaTeX and matching PNG for quick inspection.
fig = figure(Visible="off", Color="white", Units="inches", ...
    Position=[1 1 8.6 5.3]);
cleanup = onCleanup(@() close(fig));
colors = lines(9);
if number == 8
    optimal_plot(fig,data,colors);
elseif number == 10
    audit_plot(fig,data,colors);
else
    ax = axes(fig);
    hold(ax,"on");
    names = unique(data.series,"stable");
    groups = unique(data.family,"stable");
    pointStyles = ["o","^","s","v","d","p","h","x","+"];
    for i = 1:numel(names)
        rows = sortrows(data(data.series == names(i),:),"snrDb");
        colorIndex = i;
        if number <= 4
            orders = unique(data.order,"stable");
            colorIndex = find(orders == rows.order(1));
        elseif any(number == [5 6 7 9])
            colorIndex = find(groups == rows.family(1));
        end
        color = colors(colorIndex,:);
        theory = rows.berTheory > 0;
        simul = rows.berMc > 0;
        plot(ax,rows.snrDb(theory),rows.berTheory(theory),rows.style(1), ...
            Color=color,LineWidth=1.6,DisplayName=names(i));
        plot(ax,rows.snrDb(simul),rows.berMc(simul),LineStyle="none", ...
            Marker=pointStyles(i),MarkerEdgeColor=color,MarkerSize=5.5, ...
            LineWidth=1.1,HandleVisibility="off");
    end
    captions = ["4/8/16-PAM over Rayleigh fading", ...
        "4/16/64-QAM over Rayleigh fading", "QPSK, 16-PSK and 64-PSK", ...
        "Comparison of modulation families (N = 4)", "Unequal gains versus equal gains (N = 3)", ...
        "Selection combining versus maximal-ratio combining (N = 4)", ...
        "", "Symbol-level (L = 1) vs. frame-level CRC (L = 10, 100)"];
    title(ax,captions(number-1),FontSize=12,FontWeight="bold");
    if number == 9
        subtitle(ax,"Lines: semi-analytical block-fading theory. Markers: Monte Carlo.",FontSize=10);
    else
        subtitle(ax,"Lines: analytical theory. Markers: Monte Carlo simulation.",FontSize=10);
    end
    xlabel(ax,"Total transmit E_b/N_0 (dB)",FontSize=11);
    ylabel(ax,"Average bit error rate",FontSize=11);
    set(ax,YScale="log");
    floors = [1e-11 1e-13 1e-13 1e-11 1e-11 1e-8 0 1e-7];
    ylim(ax,[floors(number-1) 1]);
    xlim(ax,[0 max(data.snrDb)]);
    grid(ax,"on");
    box(ax,"on");
    legend(ax,Location="southwest",FontSize=9.5,NumColumns=1+(numel(names)>6));
    ax.FontSize = 10.5;
end
exportgraphics(fig,prefix+".pdf",ContentType="vector");
exportgraphics(fig,prefix+".png",Resolution=300);
end

function optimal_plot(fig,data,colors)
layout = tiledlayout(fig,1,2,TileSpacing="compact",Padding="compact");
ax = nexttile(layout);
hold(ax,"on");
snrLevels = unique(data.snrDb).';
for i = 1:numel(snrLevels)
    rows = sortrows(data(data.snrDb == snrLevels(i) & data.family == "QAM" & data.order == 16,:),"nRelays");
    plot(ax,rows.nRelays,rows.berTheory,"-o",Color=colors(i,:),MarkerSize=5, ...
        LineWidth=1.5,DisplayName=sprintf('%d dB',snrLevels(i)));
end
set(ax,YScale="log");
xlabel(ax,"Number of relays N",FontSize=11);
ylabel(ax,"Average bit error rate",FontSize=11);
title(ax,"16-QAM BER vs. N",FontSize=11.5,FontWeight="bold");
grid(ax,"on"); box(ax,"on");
legend(ax,Location="southwest",FontSize=9,NumColumns=2);
ax.FontSize = 10;

ax = nexttile(layout);
names = unique(data.series,"stable");
optimum = zeros(numel(names),numel(snrLevels));
for i = 1:numel(names)
    for j = 1:numel(snrLevels)
        rows = sortrows(data(data.series == names(i) & data.snrDb == snrLevels(j),:),"nRelays");
        [~,index] = min(rows.berTheory);
        optimum(i,j) = rows.nRelays(index);
    end
end
imagesc(ax,snrLevels,1:numel(names),optimum,[0 8]);
heat = flipud(gray(9));
colormap(ax,heat);
bar = colorbar(ax,Ticks=0:2:8);
bar.Label.String = 'Optimal N';
bar.Label.FontSize = 10.5;
yticks(ax,1:numel(names));
yticklabels(ax,names);
xticks(ax,snrLevels);
xlabel(ax,"Total transmit E_b/N_0 (dB)",FontSize=11);
title(ax,"BER-minimizing relay count N^*",FontSize=11.5,FontWeight="bold");
ax.FontSize = 10;
for i = 1:numel(names)
    for j = 1:numel(snrLevels)
        ink = [0 0 0];
        if optimum(i,j) >= 5, ink = [1 1 1]; end
        text(ax,snrLevels(j),i,num2str(optimum(i,j)),HorizontalAlignment="center", ...
            Color=ink,FontSize=10,FontWeight="bold");
    end
end
end

function audit_plot(fig,data,colors)
layout = tiledlayout(fig,1,2,TileSpacing="compact",Padding="compact");
for i = 1:2
    ax = nexttile(layout);
    families = ["PAM","QAM"];
    rows = data(data.family == families(i),:);
    hold(ax,"on");
    plot(ax,rows.snrDb,rows.berPaper,"--",Color=colors(1,:),LineWidth=1.6,DisplayName="Link-average SER Eq. (1)");
    plot(ax,rows.snrDb,rows.berSymbol,"-",Color=colors(2,:),LineWidth=1.6,DisplayName="Symbol-conditioned");
    observed = rows.berMc > 0;
    errorWidth = 1.96*rows.berMcSe;
    showInterval = observed & isfinite(errorWidth) & rows.berMc > errorWidth;
    if any(showInterval)
        errorbar(ax,rows.snrDb(showInterval),rows.berMc(showInterval),errorWidth(showInterval),"ko", ...
            LineStyle="none",MarkerSize=5,LineWidth=1.1,DisplayName="MC \pm 1.96 SE");
    end
    withoutInterval = observed & ~showInterval;
    if any(withoutInterval)
        plot(ax,rows.snrDb(withoutInterval),rows.berMc(withoutInterval),"ko", ...
            LineStyle="none",MarkerSize=5,DisplayName="MC (interval not shown)");
    end
    ax.YScale = "log";
    grid(ax,"on"); box(ax,"on");
    title(ax,sprintf('%d-%s, N = 3 (5M symbols/pt)',rows.order(1),families(i)),FontSize=11.5,FontWeight="bold");
    xlabel(ax,"Total transmit E_b/N_0 (dB)",FontSize=11);
    ylabel(ax,"Average bit error rate",FontSize=11);
    legend(ax,Location="southwest",FontSize=9);
    ax.FontSize = 10;
end
end
