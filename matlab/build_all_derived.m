function build_all_derived()
% BUILD_ALL_DERIVED  Compute new unified datasets (Ext 2 CRC theory, Ext 3
%   multi-order bias, Ext 4 relay placement, Bao-Kong errata audit, Ext 1
%   crossovers), re-export crisp vector figures, and generate all LaTeX tables
%   for the main Vietnamese report and both Vietnamese & English IEEE papers.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'matlab'));
addpath(fullfile(root, 'tests'));
dataDir = fullfile(root, 'results', 'data');
figDir  = fullfile(root, 'results', 'figures');
tabDir  = fullfile(root, 'report', 'tables');
if ~isfolder(tabDir), mkdir(tabDir); end

% 1. Run full unified check suite (also writes audit_integrals/trap1/trap2/tests_summary)
check_project();

% 2. Upgrade ext2.csv: add smooth semi-analytical block-fading CRC theory (0:1:30 dB)
%    while preserving the exact MATLAB R2026b MC measurements from ext2.csv!
oldExt2 = readtable(fullfile(dataDir, 'ext2.csv'), TextType="string");
lambda3 = [1 2 2 2 3 3 3];
snrGrid = (0:1:30).';
newChunks = cell(6, 1);
idx = 0;
styles = ["-", "--", ":"];
Ls = [1 10 100];
for fam = ["QAM", "PSK"]
    md = constellation(fam, 16);
    for il = 1:3
        L = Ls(il);
        idx = idx + 1;
        lbl = "16-" + fam + ", L=" + L;
        oldRows = oldExt2(oldExt2.series == lbl, :);
        if L == 1
            th = rayleigh_df_ber(md, snrGrid.', lambda3, "SC", "cdf", "symbol", 1).';
        else
            th = rayleigh_df_ber(md, snrGrid.', lambda3, "SC", "cdf", "paper", L).';
        end
        nRows = numel(snrGrid);
        tbl = table(snrGrid, repmat(lbl,nRows,1), repmat(fam,nRows,1), ...
            repmat(16,nRows,1), repmat(3,nRows,1), repmat("SC",nRows,1), ...
            repmat(styles(il),nRows,1), repmat(L,nRows,1), th, ...
            NaN(nRows,1), NaN(nRows,1), zeros(nRows,1), zeros(nRows,1), zeros(nRows,1), ...
            NaN(nRows,1), repmat("not_requested",nRows,1), repmat("full",nRows,1), ...
            VariableNames=oldExt2.Properties.VariableNames);
        % Merge existing MC measurements by snrDb
        for r = 1:height(oldRows)
            k = find(tbl.snrDb == oldRows.snrDb(r), 1);
            if ~isempty(k)
                tbl.berMc(k) = oldRows.berMc(r);
                tbl.berMcSe(k) = oldRows.berMcSe(r);
                tbl.bitErrors(k) = oldRows.bitErrors(r);
                tbl.bits(k) = oldRows.bits(r);
                tbl.frames(k) = oldRows.frames(r);
                tbl.seed(k) = oldRows.seed(r);
                tbl.mcStatus(k) = oldRows.mcStatus(r);
            end
        end
        newChunks{idx} = tbl;
    end
end
ext2New = vertcat(newChunks{:});
writetable(ext2New, fullfile(dataDir, 'ext2.csv'));
fprintf('Upgraded ext2.csv with semi-analytical CRC theory.\n');

% 3. Compute Ext 1 exact crossover points (4/8/16-PAM N=3 vs N=6, plus 4-PAM N=3 vs 8-PAM N=6)
xoNames = ["4-PAM: N=3 vs N=6"; "8-PAM: N=3 vs N=6"; "16-PAM: N=3 vs N=6"; "4-PAM (N=3) vs 8-PAM (N=6)"];
xoSnr = zeros(4, 1);
pamMs = [4 8 16];
for k = 1:3
    md = constellation("PAM", pamMs(k));
    f = @(x) log(rayleigh_df_ber(md, x, [1 2*ones(1,3) 3*ones(1,3)], "SC")) - ...
             log(rayleigh_df_ber(md, x, [1 2*ones(1,6) 3*ones(1,6)], "SC"));
    xoSnr(k) = fzero(f, [5 38]);
end
md4p = constellation("PAM", 4); md8p = constellation("PAM", 8);
f48 = @(x) log(rayleigh_df_ber(md4p, x, [1 2*ones(1,3) 3*ones(1,3)], "SC")) - ...
           log(rayleigh_df_ber(md8p, x, [1 2*ones(1,6) 3*ones(1,6)], "SC"));
xoSnr(4) = fzero(f48, [15 35]);
xoTbl = table(xoNames, xoSnr, VariableNames=["comparison","snrDb"]);
writetable(xoTbl, fullfile(dataDir, 'ext1_crossovers.csv'));

% 4. Compute Ext 3 multi-order relative bias curves (0:2:30 dB) & export ext3_relerr figure
cfg3 = {"PAM", 4, 3; "PAM", 8, 3; "PAM", 16, 3; "QAM", 16, 2; "QAM", 64, 4; "QAM", 4, 2};
dB3 = (0:2:30).';
E3 = zeros(numel(dB3), size(cfg3, 1));
lbl3 = strings(1, size(cfg3, 1));
for c = 1:size(cfg3, 1)
    [fam, M, N] = cfg3{c, :};
    md = constellation(fam, M);
    lam = [1 2*ones(1,N) 3*ones(1,N)];
    bP = rayleigh_df_ber(md, dB3.', lam, "SC", "cdf", "paper").';
    bS = rayleigh_df_ber(md, dB3.', lam, "SC", "cdf", "symbol").';
    E3(:, c) = 100 * (bP - bS) ./ bS;
    lbl3(c) = sprintf('%d-%s, N=%d', M, fam, N);
end
ext3RelTbl = array2table([dB3, E3], ...
    VariableNames=["snrDb","pam4_N3","pam8_N3","pam16_N3","qam16_N2","qam64_N4","qam4_N2"]);
writetable(ext3RelTbl, fullfile(dataDir, 'ext3_relerr.csv'));
plot_ext3_relerr(dB3, E3, lbl3, fullfile(figDir, 'ext3_relerr'));

% 5. Run Extension 4 (optimal relay placement + MC + connection to Ext 3)
relay_placement(true);

% 6. Re-export Figs. 2-7, ext1, ext2, audit with crisp unified styling + diagnostics
for num = 2:10
    prefix = "fig" + num;
    if num == 8, prefix = "ext1"; end
    if num == 9, prefix = "ext2"; end
    if num == 10, prefix = "audit"; end
    obs = readtable(fullfile(dataDir, prefix + ".csv"), TextType="string");
    export_results_figure(num, obs, fullfile(figDir, prefix));
end
reproduction_diagnostics();

% 7. Generate ALL LaTeX tables (Vietnamese & English) directly from CSVs
generate_tables();
fprintf('\n=== build_all_derived COMPLETED SUCCESSFULLY ===\n');
end

function plot_ext3_relerr(dB, E, labels, prefix)
fig = figure(Visible="off", Color="white", Units="inches", Position=[1 1 8.4 4.8]);
cleanup = onCleanup(@() close(fig));
ax = axes(fig);
hold(ax, "on");
cols = [0.82 0.14 0.14; 0.88 0.48 0.05; 0.48 0.16 0.65; 0.08 0.32 0.78; 0.08 0.56 0.25; 0.15 0.15 0.15];
mks  = ["o", "^", "d", "x", "s", "+"];
for c = 1:size(E, 2)
    plot(ax, dB, E(:, c), "-", Color=cols(c,:), LineWidth=1.55, ...
        Marker=mks(c), MarkerSize=5.5, DisplayName=labels(c));
end
yline(ax, 0, ":", Color=[0.4 0.4 0.4], HandleVisibility="off");
ylim(ax, [-8 1]); xlim(ax, [0 30]); xticks(ax, 0:5:30);
xlabel(ax, "Total transmit E_b/N_0 (dB)", FontSize=11);
ylabel(ax, "Relative error of Eq. (1) vs. symbol-conditioned [%]", FontSize=11);
title(ax, "Systematic bias of link-average Eq. (1) across modulations", FontSize=12, FontWeight="bold");
grid(ax, "on"); box(ax, "on");
legend(ax, Location="southeast", FontSize=9.5, NumColumns=2);
ax.FontSize = 10.5;
exportgraphics(fig, prefix + ".pdf", ContentType="vector");
exportgraphics(fig, prefix + ".png", Resolution=300);
end
