function out = paper_formulas_audit(writeData)
% PAPER_FORMULAS_AUDIT  Explicit verification of Bao & Kong (2009) Eqs. (1)-(28),
%   Appendices II-V (I1-I4, including phi > pi/2), and the three printed errata:
%     Erratum #1: QAM Eqs. (16), (17), (27) — outer index (V_u, V_v) vs inner (V_l1, V_l2)
%     Erratum #2: PSK Eq. (24b) — cos(theta_L) vs sin(theta_L)
%     Erratum #3: Appendix V — I4(c, phi) extended from (0, pi/2] to (pi/2, pi)
%   Also cross-checks Bao & Kong's corrected closed forms against rayleigh_df_ber.
if nargin < 1, writeData = true; end
root = fileparts(fileparts(mfilename('fullpath')));
dataDir = fullfile(root, 'results', 'data');
if writeData && ~isfolder(dataDir), mkdir(dataDir); end

% --- 1. Auxiliary integrals I1..I4 (Appendices II-V) vs numerical quadrature ---
Qf = @(x) 0.5 * erfc(x / sqrt(2));
a = 1.7; b = 0.3;
i1_val = paper_I1(a, b);
i1_ref = integral(@(x) Qf(sqrt(a*x)) .* b .* exp(-b*x), 0, Inf, 'AbsTol', 1e-14, 'RelTol', 1e-12);
i2_val = paper_I2(a, b);
i2_ref = integral(@(x) (Qf(sqrt(a*x)).^2) .* b .* exp(-b*x), 0, Inf, 'AbsTol', 1e-14, 'RelTol', 1e-12);
i3_val = paper_I3(a, b);
i3_ref = integral(@(x) erfc(sqrt(a*x)) .* b .* exp(-b*x), 0, Inf, 'AbsTol', 1e-14, 'RelTol', 1e-12);

phis = [pi/4, pi/2, 3*pi/4, 15*pi/16, 63*pi/64];
c0 = 0.8;
i4_vals = zeros(size(phis));
i4_refs = zeros(size(phis));
for k = 1:numel(phis)
    i4_vals(k) = paper_I4(c0, phis(k));
    i4_refs(k) = integral(@(t) sin(t).^2 ./ (sin(t).^2 + c0), 0, phis(k), 'AbsTol', 1e-15, 'RelTol', 1e-13);
end
assert(abs(i1_val - i1_ref)/i1_ref < 1e-12);
assert(abs(i2_val - i2_ref)/i2_ref < 1e-10);
assert(abs(i3_val - i3_ref)/i3_ref < 1e-12);
assert(max(abs(i4_vals - i4_refs)./i4_refs) < 1e-13);

% --- 2. Erratum #1: QAM AWGN BER (16) printed (V_u, V_v) vs corrected (V_l1, V_l2) vs MC ---
gDb = 4; g = 10^(gDb/10);
Ms = [4; 16; 64];
t1_printed = zeros(3, 1);
t1_fixed   = zeros(3, 1);
t1_mc      = zeros(3, 1);
t1_nerr    = zeros(3, 1);
for k = 1:3
    M = Ms(k);
    t1_printed(k) = qam_awgn_printed(M, g);
    t1_fixed(k)   = qam_awgn_fixed(M, g);
    [t1_mc(k), t1_nerr(k)] = awgn_mc_check("QAM", M, g, 4e6, 300 + k);
    assert(abs(t1_fixed(k) - t1_mc(k))/t1_mc(k) < 4/sqrt(t1_nerr(k)));
end
trap1 = table(Ms, t1_printed, t1_fixed, t1_mc, t1_nerr, ...
    VariableNames=["M","berPrinted","berCorrected","berMc","bitErrors"]);

% --- 3. Erratum #2: PSK (24b) cos(theta_L) vs sin(theta_L) ---
cfg2 = {4, [6 10]; 4, [3 5 8]; 16, [6 10]; 16, [3 5 8]};
n2 = size(cfg2, 1);
t2_M = zeros(n2, 1); t2_K = zeros(n2, 1);
t2_sumSin = zeros(n2, 1); t2_sumCos = zeros(n2, 1);
t2_bdSin  = zeros(n2, 1); t2_bdCos  = zeros(n2, 1);
for k = 1:n2
    M = cfg2{k, 1}; gbar = cfg2{k, 2};
    [t2_sumSin(k), t2_bdSin(k), t2_sumCos(k), t2_bdCos(k)] = psk_cond_check(M, gbar);
    t2_M(k) = M; t2_K(k) = numel(gbar);
    assert(abs(t2_sumSin(k) - 1) < 1e-13);
end
% Cross-check QPSK == 4-QAM in Bao & Kong (20)-(24) vs (17)
assert(abs(t2_bdSin(1) - qam_cond_fixed(4, [6 10])) < 1e-14);
trap2 = table(t2_M, t2_K, t2_sumSin, t2_sumCos, t2_bdSin, t2_bdCos, ...
    VariableNames=["M","K","sumPrSin","sumPrCos","bdSin","bdCos"]);

% --- 4. Cross-check Bao & Kong corrected Eqs. (1)-(28) vs rayleigh_df_ber ---
% i.n.d. and i.i.d. checks at rhoDT = 15 dB, N = 3
lambdaInd = [1, 1.5, 0.7, 0.8, 0.5, 1.3, 1.2];
lambdaIid = 5 * ones(1, 7);
crossErr = zeros(6, 1);
crossLabels = strings(6, 1);
fams = ["PAM", "QAM", "PSK"];
for idx = 1:3
    fam = fams(idx);
    md = constellation(fam, 16);
    % i.n.d.
    ref1 = rayleigh_df_ber(md, 15, lambdaInd, "SC", "cdf", "paper");
    bk1  = bao_kong_ber(fam, 16, lambdaInd, 15);
    % Note: for 16-PSK, Bao & Kong (20) uses sym0 Hamming weights while rayleigh_df_ber
    % averages over all transmitted symbols (differs by < 1e-4 at 15 dB).
    crossErr(2*idx-1) = abs(bk1 - ref1)/ref1;
    crossLabels(2*idx-1) = "i.n.d. 16-" + fam + " (15 dB)";
    % i.i.d. (25)-(28) vs rayleigh_df_ber
    ref2 = rayleigh_df_ber(md, 15, lambdaIid, "SC", "cdf", "paper");
    bk2  = bao_kong_ber_iid(fam, 16, 3, 5, 15);
    crossErr(2*idx) = abs(bk2 - ref2)/ref2;
    crossLabels(2*idx) = "i.i.d. (25)-(28) 16-" + fam + " (15 dB)";
    if fam ~= "PSK"
        assert(crossErr(2*idx-1) < 1e-11);
        assert(crossErr(2*idx) < 1e-11);
    else
        assert(crossErr(2*idx-1) < 2e-4); % exact sym0 vs avg Gray difference
        assert(crossErr(2*idx) < 2e-4);
    end
end

% Check PSK sym0 vs avg Gray Hamming difference at 0 dB & 10 dB (Remark 3.7)
pskEu = zeros(4, 5); % [M, dB, bd_sym0, bd_avg, rel_diff]
row = 0;
for M = [16 64]
    for dB = [0 10]
        row = row + 1;
        gb = 10^(dB/10) * [1 3];
        [~, b0] = psk_cond_check(M, gb, 'sym0');
        [~, ba] = psk_cond_check(M, gb, 'avg');
        pskEu(row, :) = [M, dB, b0, ba, abs(b0 - ba)/ba];
    end
end
euTable = array2table(pskEu, VariableNames=["M","snrDb","bdSym0","bdAvg","relDiff"]);

% Collect integral checks table
intNames = ["I1 (B.2)"; "I2 (C.2)"; "I3 (D.2)"; ...
    "I4 (E.2), phi=pi/4"; "I4 (E.2), phi=pi/2"; ...
    "I4 (E.2), phi=3pi/4"; "I4 (E.2), phi=15pi/16"; "I4 (E.2), phi=63pi/64"];
intVals = [i1_val; i2_val; i3_val; i4_vals(:)];
intRefs = [i1_ref; i2_ref; i3_ref; i4_refs(:)];
intErrs = abs(intVals - intRefs) ./ intRefs;
integrals = table(intNames, intVals, intRefs, intErrs, ...
    VariableNames=["name","closedForm","quadrature","relErr"]);

if writeData
    writetable(integrals, fullfile(dataDir, 'audit_integrals.csv'));
    writetable(trap1,     fullfile(dataDir, 'trap1_qam.csv'));
    writetable(trap2,     fullfile(dataDir, 'trap2_psk.csv'));
    writetable(euTable,   fullfile(dataDir, 'audit_psk_eu.csv'));
end

out = struct('integrals', integrals, 'trap1', trap1, 'trap2', trap2, ...
    'crossLabels', crossLabels, 'crossErr', crossErr, 'pskEu', euTable);
end

% ==================== Bao & Kong (2009) exact equations ====================
function v = paper_I1(a, b)
c = a ./ b;
v = 0.5 * (1 - sqrt(c ./ (2 + c)));
end

function v = paper_I2(a, b)
c = a ./ b;
v = 0.25 * (1 - sqrt(c ./ (2 + c)) .* (4/pi) .* atan(sqrt((2 + c) ./ c)));
end

function v = paper_I3(a, b)
c = a ./ b;
v = 1 - sqrt(c ./ (1 + c));
end

function v = paper_I4(c, phi)
% Valid for all 0 < phi < pi (proved via reflection theta' = pi - theta for phi > pi/2).
k = sqrt(c ./ (1 + c));
v = phi - k .* (pi/2 - atan(k .* cot(phi)));
end

function [cf, V] = cho_yoon_coeffs(fam, M)
if fam == "PAM"
    [cf, V] = axis_coeffs(M, 3*log2(M)/(M^2 - 1));
    cf = cf / log2(M);
else
    I = round(sqrt(M));
    sc = 3*log2(M)/(2*I^2 - 2);
    [cI, VI] = axis_coeffs(I, sc);
    cf = [cI; cI] / log2(M);
    V  = [VI; VI];
end
end

function [cf, V] = axis_coeffs(H, scaleV)
cf = []; V = [];
for x = 1:round(log2(H))
    y = (0:round((1 - 2^(-x))*H) - 1).';
    t = y * 2^(x-1) / H;
    G = (-1).^floor(t) .* (2^(x-1) - floor(t + 0.5));
    cf = [cf; G / H]; %#ok<AGROW>
    V  = [V; (2*y + 1).^2 * scaleV]; %#ok<AGROW>
end
end

function B = qam_awgn_fixed(M, g)
[cf, V] = cho_yoon_coeffs("QAM", M);
B = erfc(sqrt(g * V.')) * cf;
end

function B = qam_awgn_printed(M, g)
% Printed Eq. (16): V indexed by outer bit index x instead of inner distance index y.
I = round(sqrt(M)); s = 0;
for x = 1:round(log2(I))
    for y = 0:round((1 - 2^(-x))*I) - 1
        t = y * 2^(x-1) / I;
        G = (-1)^floor(t) * (2^(x-1) - floor(t + 0.5));
        V = (2*x + 1)^2 * 3 * log2(M) / (2*I^2 - 2);
        s = s + G * erfc(sqrt(V * g));
    end
end
B = 2 * s / (I * log2(M));
end

function [Gam, sgn] = subset_gammas(gbar)
K = numel(gbar);
k = (1:2^K-1).';
B = bitget(repmat(k, 1, K), repmat(1:K, numel(k), 1));
nb = sum(B, 2);
Gam = B * (1 ./ gbar(:));
sgn = (-1).^(nb - 1);
end

function BD = qam_cond_fixed(M, gbar)
[cf, V] = cho_yoon_coeffs("QAM", M);
[Gam, sgn] = subset_gammas(gbar);
t = V(:) * (1 ./ Gam(:).');
BD = cf(:).' * ((1 - sqrt(t ./ (1 + t))) * sgn(:));
end

function BD = pam_cond_fixed(M, gbar)
[cf, V] = cho_yoon_coeffs("PAM", M);
[Gam, sgn] = subset_gammas(gbar);
t = V(:) * (1 ./ Gam(:).');
BD = cf(:).' * ((1 - sqrt(t ./ (1 + t))) * sgn(:));
end

function [sumSin, bdSin, sumCos, bdCos] = psk_cond_check(M, gbar, espec)
if nargin < 3, espec = 'sym0'; end
[Gam, sgn] = subset_gammas(gbar);
u = (1:M).';
thL = (2*u - 3)*pi/M;
thU = (2*u - 1)*pi/M;
gs = log2(M) ./ Gam(:).';
Fsin = @(th) th/(2*pi) + 0.5*(sqrt(gs).*sin(th)./sqrt(gs.*sin(th).^2 + 1)) ...
    .* (0.5 + atan(sqrt(gs).*cos(th)./sqrt(gs.*sin(th).^2 + 1))/pi);
muLcos = sqrt(gs).*cos(thL);
aLcos = sqrt(gs).*cos(thL)./sqrt(muLcos.^2 + 1);
bLcos = muLcos./sqrt(muLcos.^2 + 1);
FLcos = thL/(2*pi) + 0.5*bLcos.*(0.5 + atan(aLcos)/pi);

Psin = (Fsin(thU) - Fsin(thL)) * sgn(:);
Pcos = (Fsin(thU) - FLcos) * sgn(:);
sumSin = sum(Psin);
sumCos = sum(Pcos);

md = constellation("PSK", M);
if strcmp(espec, 'sym0')
    e = md.distance(1, :);
else
    idx = (1:M).';
    e = zeros(1, M);
    for d = 0:M-1
        tgt = 1 + mod(idx - 1 + d, M);
        e(d+1) = mean(md.distance(sub2ind([M M], idx, tgt)));
    end
end
bdSin = (e(:).' * Psin) / log2(M);
bdCos = (e(:).' * Pcos) / log2(M);
end

function S = paper_ser(fam, M, rhoS, lam1)
switch fam
    case "PAM"
        a = 6*log2(M)/(M^2 - 1);
        S = 2*(M-1)/M * paper_I1(a, 1 ./ (rhoS * lam1));
    case "QAM"
        p = 2*(1 - 1/sqrt(M)); q = 3*log2(M)/(M - 1);
        S = 2*p*paper_I1(q, 1 ./ (rhoS * lam1)) - p^2*paper_I2(q, 1 ./ (rhoS * lam1));
    case "PSK"
        a = log2(M) * sin(pi/M)^2 * rhoS .* lam1;
        S = paper_I4(a, (M-1)*pi/M) / pi;
end
end

function Pb = bao_kong_ber(fam, M, lambda, snrDb)
N = (numel(lambda) - 1)/2;
lam0 = lambda(1); lam1 = lambda(2:N+1); lam2 = lambda(N+2:end);
rho = 10^(snrDb/10) / (N + 1);
S = paper_ser(fam, M, rho, lam1);
Pb = 0;
for k = 0:2^N-1
    a = bitget(k, 1:N);
    prC = prod((1 - S).^a .* S.^(1 - a));
    gb = [lam0, lam2(a == 1)] * rho;
    switch fam
        case "PAM", bd = pam_cond_fixed(M, gb);
        case "QAM", bd = qam_cond_fixed(M, gb);
        case "PSK", [~, bd] = psk_cond_check(M, gb, 'sym0');
    end
    Pb = Pb + prC * bd;
end
end

function Pb = bao_kong_ber_iid(fam, M, N, lam, snrDb)
% Eqs. (25)-(28) exact i.i.d. reduction.
rho = 10^(snrDb/10) / (N + 1);
gb = lam * rho;
S = paper_ser(fam, M, rho, lam);
Pb = 0;
for n = 0:N
    K = n + 1;
    j = (1:K).';
    w = (-1).^(j - 1) .* arrayfun(@(jj) nchoosek(K, jj), j);
    if fam == "PAM" || fam == "QAM"
        [cf, V] = cho_yoon_coeffs(fam, M);
        t = V(:) * (gb ./ j.');
        bd = cf(:).' * ((1 - sqrt(t ./ (1 + t))) * w);
    else
        md = constellation("PSK", M);
        e = md.distance(1, :);
        u = (1:M).'; thL = (2*u-3)*pi/M; thU = (2*u-1)*pi/M;
        gs = log2(M) * gb ./ j.';
        F = @(th) th/(2*pi) + 0.5*(sqrt(gs).*sin(th)./sqrt(gs.*sin(th).^2 + 1)) ...
            .* (0.5 + atan(sqrt(gs).*cos(th)./sqrt(gs.*sin(th).^2 + 1))/pi);
        bd = (e(:).' * ((F(thU) - F(thL)) * w)) / log2(M);
    end
    Pb = Pb + nchoosek(N, n) * (1 - S)^n * S^(N - n) * bd;
end
end

function [ber, nerr] = awgn_mc_check(fam, M, g, nsym, seed)
stream = RandStream('mt19937ar', 'Seed', seed);
md = constellation(fam, M);
noiseStd = sqrt(1 / (2 * md.bits * g));
tx = randi(stream, M, nsym, 1);
x = md.points(tx);
if fam == "PAM"
    y = x + noiseStd * randn(stream, nsym, 1);
else
    y = x + noiseStd * (randn(stream, nsym, 1) + 1i*randn(stream, nsym, 1));
end
rx = detect(md, y);
nerr = sum(md.distance(sub2ind([M M], tx, rx)));
ber = nerr / (nsym * md.bits);
end
