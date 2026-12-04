function out = relay_placement(doMC)
% RELAY_PLACEMENT  Extension 4: Optimal relay position d in (0,1) on the S-D line
%   with distance-dependent path loss:
%       lambda_0 = 1,  lambda_{1,i} = d^(-alpha),  lambda_{2,i} = (1-d)^(-alpha).
%   Computes:
%     1. High-SNR asymptotic constants A, c_1..c_4 and closed-form d* for N = 1
%        (4-QAM, 16-QAM, 16-PSK) -> results/data/ext4_const.csv
%     2. Asymptotic vs numerical optimal d* for 4-QAM, N = 1..3, alpha = 2..4
%        at 10, 20, 30 dB + BER reduction factor vs midpoint d=0.5 -> ext4_dopt.csv
%     3. BER(d) curves for 4-QAM, N = 2, alpha = 2..4 at 10 & 20 dB + MC at 10 dB
%        -> ext4_curves.csv, ext4_mc.csv
%     4. Connection to Extension 3 (shared symbol): Eq. (1) bias vs exact
%        symbol-conditioned BER and MC across d for 16-QAM, N = 2, alpha = 3, 15 dB
%        -> ext4_bias.csv, ext4_bias_mc.csv
if nargin < 1, doMC = true; end
root = fileparts(fileparts(mfilename('fullpath')));
dataDir = fullfile(root, 'results', 'data');
figDir  = fullfile(root, 'results', 'figures');
if ~isfolder(dataDir), mkdir(dataDir); end
if ~isfolder(figDir), mkdir(figDir); end

alphas = [2 3 4];
ber_d = @(md, N, a, d, snrDb, rModel) ...
    rayleigh_df_ber(md, snrDb, [1, d^(-a)*ones(1,N), (1-d)^(-a)*ones(1,N)], "SC", "cdf", rModel);

% ---------- 1. Asymptotic constants A, c_1..c_4 and N=1 closed-form d* ----------
mods = {"QAM", 4; "QAM", 16; "PSK", 16};
Crows = zeros(3, 10);
modLabels = strings(3, 1);
for m = 1:3
    md = constellation(mods{m, 1}, mods{m, 2});
    modLabels(m) = sprintf('%d-%s', mods{m, 2}, mods{m, 1});
    A = integral(@(x) awgn_ser_local(md, x), 0, Inf, 'AbsTol', 1e-14, 'RelTol', 1e-10);
    c = zeros(1, 4);
    for K = 1:4
        c(K) = K * integral(@(x) x.^(K-1) .* awgn_ber_local(md, x), 0, Inf, ...
            'AbsTol', 1e-14, 'RelTol', 1e-10);
    end
    ratio = A * c(1) / c(2);
    dstar1 = 1 ./ (1 + ratio.^(1 ./ (alphas - 1)));
    Crows(m, :) = [mods{m,2}, A, c, ratio, dstar1];
    fprintf('Ext 4 %s: A=%.4f, c1=%.4f, c2=%.4f, Ac1/c2=%.3f, d*(a=2,3,4)=[%.2f %.2f %.2f]\n', ...
        modLabels(m), A, c(1), c(2), ratio, dstar1);
end
constTbl = table(modLabels, Crows(:,1), Crows(:,2), Crows(:,3), Crows(:,4), ...
    Crows(:,5), Crows(:,6), Crows(:,7), Crows(:,8), Crows(:,9), Crows(:,10), ...
    VariableNames=["modulation","M","A","c1","c2","c3","c4","ratio","dstarA2","dstarA3","dstarA4"]);
writetable(constTbl, fullfile(dataDir, 'ext4_const.csv'));

% ---------- 2. Asymptotic vs numerical optimal d* (4-QAM, N=1..3, alpha=2..4) ----------
md4 = constellation("QAM", 4);
A4 = Crows(1, 2); c4 = Crows(1, 3:6);
dg = 0.0005:0.0005:0.9995;
Trows = zeros(9, 7);
idx = 0;
for N = 1:3
    for a = alphas
        idx = idx + 1;
        f = zeros(size(dg));
        for k = 0:N
            f = f + nchoosek(N, k) * A4^(N-k) * c4(k+1) * dg.^(a*(N-k)) .* (1 - dg).^(a*k);
        end
        [~, imin] = min(f);
        dAsym = dg(imin);
        dOpts = zeros(1, 3);
        snrs = [10 20 30];
        for s = 1:3
            dOpts(s) = fminbnd(@(d) log(ber_d(md4, N, a, d, snrs(s), "paper")), ...
                0.05, 0.95, optimset('TolX', 1e-4));
        end
        gain20 = ber_d(md4, N, a, 0.5, 20, "paper") / ber_d(md4, N, a, dOpts(2), 20, "paper");
        Trows(idx, :) = [N, a, dAsym, dOpts, gain20];
        fprintf('Ext 4 4-QAM N=%d a=%d: d*_asym=%.3f, num=[%.3f %.3f %.3f], gain@20dB=%.2fx\n', ...
            N, a, dAsym, dOpts, gain20);
    end
end
doptTbl = array2table(Trows, ...
    VariableNames=["N","alpha","dstarAsym","dstar10","dstar20","dstar30","gain20"]);
writetable(doptTbl, fullfile(dataDir, 'ext4_dopt.csv'));

% ---------- 3. BER(d) curves for 4-QAM, N=2, alpha=2,3,4 at 10 & 20 dB + MC at 10 dB ----------
dGrid = (0.05:0.025:0.95).';
curveBlocks = cell(numel(alphas)*2, 1);
blk = 0;
for a = alphas
    for snrDb = [10 20]
        blk = blk + 1;
        b = arrayfun(@(dd) ber_d(md4, 2, a, dd, snrDb, "paper"), dGrid);
        curveBlocks{blk} = table(repmat(a, numel(dGrid), 1), repmat(snrDb, numel(dGrid), 1), ...
            dGrid, b, VariableNames=["alpha","snrDb","d","ber"]);
    end
end
curvesTbl = vertcat(curveBlocks{:});
writetable(curvesTbl, fullfile(dataDir, 'ext4_curves.csv'));

dMc = (0.1:0.2:0.9).';
mcBlocks = cell(numel(alphas), 1);
if doMC
    for ia = 1:numel(alphas)
        a = alphas(ia);
        berM = zeros(numel(dMc), 1); seM = berM; errM = berM; symM = berM;
        for k = 1:numel(dMc)
            lam = [1, dMc(k)^(-a)*ones(1,2), (1-dMc(k))^(-a)*ones(1,2)];
            res = rayleigh_df_mc(md4, 10, lam, "SC", seed=400+10*a+k, ...
                minErrors=2000, maxSymbols=5e7);
            berM(k) = res.ber; seM(k) = res.standardError;
            errM(k) = res.errors; symM(k) = res.symbols;
        end
        mcBlocks{ia} = table(repmat(a, numel(dMc), 1), dMc, berM, seM, errM, symM, ...
            VariableNames=["alpha","d","berMc","berMcSe","bitErrors","symbols"]);
    end
    mcTbl = vertcat(mcBlocks{:});
    writetable(mcTbl, fullfile(dataDir, 'ext4_mc.csv'));
else
    mcTbl = table();
end

% ---------- 4. Connection to Ext 3: 16-QAM, N=2, alpha=3, 15 dB ----------
md16 = constellation("QAM", 16);
dBias = (0.05:0.05:0.95).';
bPaper = zeros(numel(dBias), 1);
bExact = zeros(numel(dBias), 1);
for k = 1:numel(dBias)
    bPaper(k) = ber_d(md16, 2, 3, dBias(k), 15, "paper");
    bExact(k) = ber_d(md16, 2, 3, dBias(k), 15, "symbol");
end
errPct = 100 * (bPaper ./ bExact - 1);
biasTbl = table(dBias, bPaper, bExact, errPct, ...
    VariableNames=["d","berPaper","berExact","errPct"]);
writetable(biasTbl, fullfile(dataDir, 'ext4_bias.csv'));
fprintf('Ext 4 16-QAM bias: d=0.05 -> %.2f%%, d=0.50 -> %.2f%%, d=0.60 -> %.2f%%, d=0.95 -> %.2f%%\n', ...
    errPct(1), errPct(abs(dBias-0.5)<1e-9), errPct(abs(dBias-0.6)<1e-9), errPct(end));

if doMC
    berM = zeros(numel(dMc), 1); seM = berM; errM = berM;
    errMcPct = zeros(numel(dMc), 1); bP_m = zeros(numel(dMc), 1);
    for k = 1:numel(dMc)
        lam = [1, dMc(k)^(-3)*ones(1,2), (1-dMc(k))^(-3)*ones(1,2)];
        bP_m(k) = ber_d(md16, 2, 3, dMc(k), 15, "paper");
        res = rayleigh_df_mc(md16, 15, lam, "SC", seed=500+k, ...
            minErrors=20000, maxSymbols=2e8);
        berM(k) = res.ber; seM(k) = res.standardError; errM(k) = res.errors;
        errMcPct(k) = 100 * (bP_m(k) / res.ber - 1);
    end
    biasMcTbl = table(dMc, bP_m, berM, seM, errM, errMcPct, ...
        VariableNames=["d","berPaper","berMc","berMcSe","bitErrors","errPct"]);
    writetable(biasMcTbl, fullfile(dataDir, 'ext4_bias_mc.csv'));
else
    biasMcTbl = table();
end

% ---------- 5. Export two-panel vector figure ext4_placement ----------
plot_ext4(curvesTbl, mcTbl, biasTbl, biasMcTbl, fullfile(figDir, 'ext4_placement'));

out = struct('constTbl', constTbl, 'doptTbl', doptTbl, 'curvesTbl', curvesTbl, ...
    'mcTbl', mcTbl, 'biasTbl', biasTbl, 'biasMcTbl', biasMcTbl);
end

function plot_ext4(curvesTbl, mcTbl, biasTbl, biasMcTbl, prefix)
fig = figure(Visible="off", Color="white", Units="inches", Position=[1 1 9.6 4.4]);
cleanup = onCleanup(@() close(fig));
layout = tiledlayout(fig, 1, 2, TileSpacing="compact", Padding="compact");
cols = [0.82 0.14 0.14; 0.08 0.32 0.78; 0.08 0.56 0.25];
mks = ["o", "s", "^"];
alphas = [2 3 4];

% Left panel: BER vs d (4-QAM, N=2)
ax1 = nexttile(layout);
hold(ax1, "on");
for ia = 1:3
    a = alphas(ia);
    r10 = curvesTbl(curvesTbl.alpha == a & curvesTbl.snrDb == 10, :);
    r20 = curvesTbl(curvesTbl.alpha == a & curvesTbl.snrDb == 20, :);
    plot(ax1, r10.d, r10.ber, "-", Color=cols(ia,:), LineWidth=1.5, DisplayName="\alpha = "+a);
    plot(ax1, r20.d, r20.ber, "--", Color=cols(ia,:), LineWidth=1.5, HandleVisibility="off");
    if ~isempty(mcTbl)
        rm = mcTbl(mcTbl.alpha == a, :);
        plot(ax1, rm.d, rm.berMc, LineStyle="none", Marker=mks(ia), ...
            MarkerEdgeColor=cols(ia,:), MarkerSize=5.5, LineWidth=1.1, HandleVisibility="off");
    end
end
plot(ax1, NaN, NaN, "k-", LineWidth=1.4, DisplayName="\rho_{DT} = 10 dB");
plot(ax1, NaN, NaN, "k--", LineWidth=1.4, DisplayName="\rho_{DT} = 20 dB");
plot(ax1, NaN, NaN, "ko", MarkerSize=5, LineWidth=1.1, DisplayName="Monte Carlo (10 dB)");
set(ax1, YScale="log");
ylim(ax1, [1e-9 1e-2]); xlim(ax1, [0 1]); xticks(ax1, 0:0.1:1);
xlabel(ax1, "Relay position d (distance from source, d_{SD} = 1)");
ylabel(ax1, "Average bit error rate");
title(ax1, "BER vs. relay placement (4-QAM, N = 2)");
grid(ax1, "on"); box(ax1, "on");
legend(ax1, Location="southwest", FontSize=8.5, NumColumns=2);
ax1.FontSize = 10;

% Right panel: Relative error of Eq. (1) vs d (16-QAM, N=2, alpha=3, 15 dB)
ax2 = nexttile(layout);
hold(ax2, "on");
plot(ax2, biasTbl.d, biasTbl.errPct, "-", Color=[0.08 0.32 0.78], LineWidth=1.6, ...
    DisplayName="Eq. (1) vs. symbol-conditioned");
if ~isempty(biasMcTbl)
    plot(ax2, biasMcTbl.d, biasMcTbl.errPct, "o", Color=[0.82 0.14 0.14], ...
        MarkerSize=6, LineWidth=1.2, DisplayName="Eq. (1) vs. Monte Carlo");
end
yline(ax2, 0, ":", Color=[0.4 0.4 0.4], HandleVisibility="off");
xline(ax2, 0.60, "--", Color=[0.3 0.3 0.3], Label="d^* = 0.60", ...
    LabelVerticalAlignment="bottom", LabelHorizontalAlignment="right", FontSize=8.5, HandleVisibility="off");
ylim(ax2, [-14 2]); xlim(ax2, [0 1]); xticks(ax2, 0:0.1:1);
xlabel(ax2, "Relay position d (distance from source, d_{SD} = 1)");
ylabel(ax2, "Relative error of Eq. (1) [%]");
title(ax2, "Eq. (1) bias vs. d (16-QAM, N = 2, \alpha = 3, 15 dB)");
grid(ax2, "on"); box(ax2, "on");
legend(ax2, Location="southwest", FontSize=8.5);
ax2.FontSize = 10;

exportgraphics(fig, prefix + ".pdf", ContentType="vector");
exportgraphics(fig, prefix + ".png", Resolution=300);
end

function ps = awgn_ser_local(md, gamma)
M = md.order; k = md.bits;
Q = @(x) 0.5 * erfc(x / sqrt(2));
switch md.family
    case "PAM"
        ps = 2*(M-1)/M * Q(sqrt(6*k/(M^2 - 1) * gamma));
    case "QAM"
        p = 2*(1 - 1/sqrt(M)); q = 3*k/(M - 1);
        qv = Q(sqrt(q * gamma));
        ps = 2*p*qv - p^2*qv.^2;
    case "PSK"
        [x, w] = gauss_legendre(64);
        lim = (M - 1)*pi/M;
        theta = x * lim;
        c = k * sin(pi/M)^2 ./ sin(theta).^2;
        ps = reshape((w.' * (lim/pi)) * exp(-c * gamma(:).'), size(gamma));
end
end

function pb = awgn_ber_local(md, gamma)
M = md.order; k = md.bits;
Q = @(x) 0.5 * erfc(x / sqrt(2));
switch md.family
    case "QAM"
        I = round(sqrt(M));
        sc = 3*k/(2*I^2 - 2);
        pb = zeros(size(gamma));
        for u = 1:round(log2(I))
            for y = 0:round((1 - 2^(-u))*I) - 1
                t = y * 2^(u-1) / I;
                G = (-1)^floor(t) * (2^(u-1) - floor(t + 0.5));
                V = (2*y + 1)^2 * sc;
                pb = pb + (2*G/(I*k)) * erfc(sqrt(V * gamma));
            end
        end
    case "PSK"
        idx = (1:M).';
        loss = zeros(1, M/2);
        for d = 1:M/2
            tgt = 1 + mod(idx - 1 + d, M);
            loss(d) = mean(md.distance(sub2ind([M M], idx, tgt)));
        end
        phi = (1:2:M-1)*pi/M;
        wH = diff([0, loss]) / k;
        [x, w] = gauss_legendre(64);
        g = gamma(:).';
        pbRow = zeros(size(g));
        for d = 1:M/2
            lim = pi - phi(d);
            theta = x * lim;
            c = k * sin(phi(d))^2 ./ sin(theta).^2;
            pbRow = pbRow + wH(d) * ((w.' * (lim/pi)) * exp(-c * g));
        end
        pb = reshape(pbRow, size(gamma));
    otherwise
        pb = 2*(M-1)/M * Q(sqrt(6*k/(M^2 - 1) * gamma)) / k;
end
end
