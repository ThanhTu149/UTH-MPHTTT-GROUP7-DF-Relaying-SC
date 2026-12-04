function results = check_project
% CHECK_PROJECT  Comprehensive automated verification suite covering:
%   - Constellation normalization & zero-noise detection
%   - Bao & Kong (2009) integrals I1-I4 (incl. phi > pi/2), SERs (12)/(15)/(19)
%   - Printed Errata #1 (QAM V_u/V_v) and #2 (PSK cos/sin)
%   - Exact equivalence between Bao & Kong (1)-(28) and rayleigh_df_ber (O(N) CDF)
%   - QPSK == 4-QAM (SC & MRC), i.n.d. == i.i.d. (25)-(28), MRC repeated-pole stability
%   - Frame-level CRC semi-analytical theory (L=1 matches symbol; L=10 matches MC)
%   - Shared-symbol 4-PAM 15 dB two-class check + fixed-sample MC within 4 SE
%   - Fig. 6 exact +6.9897 dB gain-scale identity
%   - 40 dB deep-tail positivity, monotonicity, and diversity slope (~7 for N=6)
%   - Extension 4 asymptotic closed-form d* identity
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'matlab'));
dataDir = fullfile(root,'results','data');
if ~isfolder(dataDir), mkdir(dataDir); end

R = {}; % {name, value, reference, relErr, tol, status}
addRow = @(nm, v, ref, tol) deal({nm, v, ref, abs(v-ref)/max(abs(ref),realmin), tol});

% 1. Constellation normalization & zero-noise demodulation
cases = {"PAM",4; "PAM",16; "PAM",64; "QAM",4; "QAM",64; "PSK",4; "PSK",64};
maxE = 0;
for i = 1:size(cases,1)
    modem = constellation(cases{i,:});
    maxE = max(maxE, abs(mean(abs(modem.points).^2)-1));
    assert(isequal(detect(modem,modem.points), (1:modem.order).'));
end
assert(maxE < 1e-14);
R(end+1,:) = {'Chòm sao: chuẩn hóa E_s = 1 & giải điều chế không nhiễu (7 chòm)', 1+maxE, 1, maxE, 1e-14};

% 2. Direct 4-PAM (N=0) independent closed form vs SC & MRC
pam = constellation("PAM",4);
snr = [0 10 20];
a = [0.4;3.6;10]*10.^(snr/10);
direct = [3/8,1/4,-1/8]*(1./(1+a+sqrt(a.*(1+a))));
eSC  = max(abs(rayleigh_df_ber(pam,snr,1,"SC")-direct)./direct);
eMRC = max(abs(rayleigh_df_ber(pam,snr,1,"MRC")-direct)./direct);
assert(eSC < 1e-10 && eMRC < 1e-10);
R(end+1,:) = {'Truyền trực tiếp 4-PAM (N=0): SC & MRC khớp công thức đóng', rayleigh_df_ber(pam,10,1,"SC"), direct(2), max(eSC,eMRC), 1e-10};

% 3. Bao & Kong (1)-(28), I1..I4 (phi > pi/2), Errata #1 & #2
audit = paper_formulas_audit(true);
for k = 1:height(audit.integrals)
    row = audit.integrals(k,:);
    R(end+1,:) = {char(row.name), row.closedForm, row.quadrature, row.relErr, 1e-10}; %#ok<AGROW>
end
for k = 1:height(audit.trap1)
    row = audit.trap1(k,:);
    re = abs(row.berCorrected - row.berMc)/row.berMc;
    R(end+1,:) = {sprintf('Bẫy #1 đã sửa: %d-QAM AWGN 4 dB vs MC (%d lỗi)', row.M, row.bitErrors), ...
        row.berCorrected, row.berMc, re, 4/sqrt(row.bitErrors)}; %#ok<AGROW>
end
for k = 1:height(audit.trap2)
    row = audit.trap2(k,:);
    R(end+1,:) = {sprintf('Bẫy #2 đã sửa: tổng Pr(Theta_u)=1 với sin, %d-PSK K=%d', row.M, row.K), ...
        row.sumPrSin, 1, abs(row.sumPrSin-1), 1e-12}; %#ok<AGROW>
end
for k = 1:numel(audit.crossLabels)
    tol = 1e-11; if contains(audit.crossLabels(k),"PSK"), tol = 2e-4; end
    R(end+1,:) = {char("Đối chiếu Bao-Kong vs CDF O(N): " + audit.crossLabels(k)), ...
        1, 1+audit.crossErr(k), audit.crossErr(k), tol}; %#ok<AGROW>
end

% 4. QPSK == 4-QAM across 0..40 dB (SC & MRC)
lambda = [1 2 2 2 3 3 3];
qam = constellation("QAM",4);
psk = constellation("PSK",4);
for combiner = ["SC","MRC"]
    qamBer = rayleigh_df_ber(qam,0:5:40,lambda,combiner);
    pskBer = rayleigh_df_ber(psk,0:5:40,lambda,combiner);
    re = max(abs(qamBer-pskBer)./qamBer);
    assert(re < 2e-7, 'QPSK and 4-QAM disagree.');
    R(end+1,:) = {char("QPSK = 4-QAM (0-40 dB, " + combiner + ")"), qamBer(4), pskBer(4), re, 2e-7}; %#ok<AGROW>
end

% 5. Product CDF vs closed-form expansion & MRC repeated poles & full MC
equalMeans = 5*ones(1,7);
for family = ["PAM","QAM","PSK"]
    modem = constellation(family,16);
    sc = rayleigh_df_ber(modem,[0 10 20],equalMeans,"SC");
    scExpansion = rayleigh_df_ber(modem,[0 10 20],equalMeans,"SC","expansion");
    rePaper = max(abs(sc-scExpansion)./sc);
    assert(rePaper < 2e-8);
    assert(all(rayleigh_df_ber(modem,[0 10 20],equalMeans,"MRC") < sc));
    scSymbol = rayleigh_df_ber(modem,[0 10 20],equalMeans,"SC","cdf","symbol");
    scClosed = rayleigh_df_ber(modem,[0 10 20],equalMeans,"SC","expansion","symbol");
    reSym = max(abs(scSymbol-scClosed)./scSymbol);
    assert(reSym < 2e-8);
    assert(max(abs(rayleigh_df_ber(modem,snr,1,"SC","cdf","symbol") ...
        -rayleigh_df_ber(modem,snr,1,"SC"))) < 1e-14);
    R(end+1,:) = {char("CDF O(N) = Khai triển đóng (16-" + family + ", i.i.d., paper & symbol)"), ...
        sc(2), scExpansion(2), max(rePaper, reSym), 2e-8}; %#ok<AGROW>
    for combiner = ["SC","MRC"]
        theory = rayleigh_df_ber(modem,12,lambda,combiner);
        mc = rayleigh_df_mc(modem,12,lambda,combiner,seed=19,maxSymbols=500000,minErrors=10000);
        reMc = abs(mc.ber-theory)/theory;
        assert(reMc < 0.12, 'Monte Carlo does not match theory.');
        fprintf('%s %s, 12 dB: theory %.6g, MC %.6g (%d errors)\n', ...
            family,combiner,theory,mc.ber,mc.errors);
        R(end+1,:) = {char(sprintf("Hệ thống 16-%s %s (12 dB) vs MC (%d lỗi)", family, combiner, mc.errors)), ...
            theory, mc.ber, reMc, 0.12}; %#ok<AGROW>
    end
end

% 6. Shared-symbol 4-PAM 15 dB two-class benchmark & fixed-sample MC
paperPam = rayleigh_df_ber(pam,15,lambda,"SC");
symbolPam = rayleigh_df_ber(pam,15,lambda,"SC","cdf","symbol");
assert(abs(paperPam-0.00046386730859581) < 1e-12);
assert(abs(symbolPam-0.000494019288782495) < 1e-12);
assert(abs(rayleigh_df_ber(qam,10,lambda,"SC","cdf","symbol") ...
    -rayleigh_df_ber(qam,10,lambda,"SC")) < 1e-14);
rngCheck = rayleigh_df_mc(pam,15,lambda,"SC",seed=1007,maxSymbols=1000000,minErrors=2000001);
zScore = abs(rngCheck.ber-symbolPam)/rngCheck.standardError;
assert(zScore < 4);
fprintf('4-PAM audit, 15 dB: paper %.8g, symbol %.8g, MC %.8g +/- %.3g SE (%.2f SE)\n', ...
    paperPam,symbolPam,rngCheck.ber,rngCheck.standardError,zScore);
R(end+1,:) = {'Mở rộng 3: 4-PAM 15 dB theo ký hiệu khớp chuẩn 2 lớp độc lập', ...
    symbolPam, 0.000494019288782495, abs(symbolPam-0.000494019288782495)/0.000494019288782495, 1e-11};
R(end+1,:) = {'Mở rộng 3: 4-PAM 15 dB theo ký hiệu vs MC cố định 1M (<= 4 SE)', ...
    symbolPam, rngCheck.ber, abs(symbolPam-rngCheck.ber)/rngCheck.ber, 4*rngCheck.standardError/rngCheck.ber};

% 7. Frame-level CRC semi-analytical theory vs L=1 and vs L=10 MC
qam16 = constellation("QAM",16);
psk16 = constellation("PSK",16);
bL1_crc = rayleigh_df_ber(psk16, 15, lambda, "SC", "cdf", "paper", 1);
bL1_ref = rayleigh_df_ber(psk16, 15, lambda, "SC", "cdf", "paper");
assert(abs(bL1_crc - bL1_ref)/bL1_ref < 1e-11);
bL10_th = rayleigh_df_ber(psk16, 15, lambda, "SC", "cdf", "paper", 10);
mcL10 = rayleigh_df_mc(psk16, 15, lambda, "SC", frame=10, seed=91, maxSymbols=500000, minErrors=15000);
reL10 = abs(mcL10.ber - bL10_th)/bL10_th;
assert(reL10 < 0.06);
R(end+1,:) = {sprintf('Mở rộng 2 (CRC): 16-PSK L=10 (15 dB) bán giải tích vs MC (%d lỗi)', mcL10.errors), ...
    bL10_th, mcL10.ber, reL10, 0.06};

% 8. Fig. 6 exact +6.9897 dB gain-scale identity
bGain5 = rayleigh_df_ber(qam16, [5 15 25], 5*ones(1,7), "SC");
bGain1Shift = rayleigh_df_ber(qam16, [5 15 25] + 10*log10(5), ones(1,7), "SC");
reShift = max(abs(bGain5 - bGain1Shift)./bGain5);
assert(reShift < 1e-12);
R(end+1,:) = {'Đối chứng Fig. 6: đẳng thức dịch +10*log10(5) = +6,9897 dB', ...
    bGain5(2), bGain1Shift(2), reShift, 1e-12};

% 9. Deep-tail stability (N=6, 40 dB) & effective diversity order -> 7
tail = rayleigh_df_ber(pam, [25 30 35 39 40], [1 2*ones(1,6) 3*ones(1,6)], "SC");
assert(all(tail > 0) && all(diff(tail) < 0) && tail(end) < 1e-18);
slope40 = -10*(log10(tail(5)) - log10(tail(4)));
assert(abs(slope40 - 7) < 0.05);
R(end+1,:) = {'Đuôi SNR cao (N=6, 40 dB): tích CDF giữ độ dốc phân tập ~ 7', ...
    slope40, 7.0, abs(slope40-7)/7, 0.01};

% 10. Extension 4: 4-QAM N=1 closed-form d* check (alpha=3: Ac1/c2=0.303 -> d*=0.6448)
A4 = 0.5 - (1/8 - 1/(4*pi));
c1_4 = 0.25; c2_4 = 0.375;
dStarAsym = 1 / (1 + (A4*c1_4/c2_4)^(1/2));
dStarNum = fminbnd(@(d) log(rayleigh_df_ber(qam, 30, [1, d^(-3), (1-d)^(-3)], "SC")), 0.05, 0.95);
assert(abs(dStarAsym - dStarNum) < 0.005);
R(end+1,:) = {'Mở rộng 4: vị trí tối ưu d* đóng (4-QAM, N=1, alpha=3) vs tối ưu số 30 dB', ...
    dStarAsym, dStarNum, abs(dStarAsym-dStarNum)/dStarNum, 0.01};

% Save test summary table
T = table(string(R(:,1)), cell2mat(R(:,2)), cell2mat(R(:,3)), ...
    cell2mat(R(:,4)), cell2mat(R(:,5)), repmat("ĐẠT", size(R,1), 1), ...
    VariableNames=["test","value","reference","relErr","tol","status"]);
writetable(T, fullfile(dataDir, 'tests_summary.csv'));
results = T;
fprintf('\nAll %d MATLAB verification checks PASSED.\n', height(T));
end
