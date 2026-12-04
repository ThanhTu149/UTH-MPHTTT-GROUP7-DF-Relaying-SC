function generate_tables()
% GENERATE_TABLES  Auto-generate all Vietnamese and English LaTeX tables
%   in report/tables/ directly from results/data/*.csv.
root = fileparts(fileparts(mfilename('fullpath')));
dataDir = fullfile(root, 'results', 'data');
tabDir  = fullfile(root, 'report', 'tables');
if ~isfolder(tabDir), mkdir(tabDir); end

% Helper formatters
    function s = vn(x, fmt)
        s = strrep(sprintf(fmt, x), '.', '{,}');
    end
    function s = scifmt(x, comma)
        if x == 0, s = '0'; return; end
        e = floor(log10(abs(x)));
        m = x / 10^e;
        if abs(m) >= 9.9995
            m = m / 10; e = e + 1;
        end
        if abs(e) <= 1
            s = sprintf('$%.4f$', x);
        else
            s = sprintf('$%.3f\\times10^{%d}$', m, e);
        end
        if comma, s = strrep(s, '.', '{,}'); end
    end
    function s = sci2fmt(x, comma)
        if x == 0, s = '0'; return; end
        e = floor(log10(abs(x)));
        m = x / 10^e;
        if abs(m) >= 9.95
            m = m / 10; e = e + 1;
        end
        s = sprintf('$%.1f\\times10^{%d}$', m, e);
        if comma, s = strrep(s, '.', '{,}'); end
    end
    function snr = snr_at_target(snrCol, berCol, target)
        snr = NaN;
        k = find(berCol <= target & berCol > 0, 1);
        if isempty(k) || k == 1, return; end
        snr = snrCol(k-1) + (log10(target) - log10(berCol(k-1))) * ...
            (snrCol(k) - snrCol(k-1)) / (log10(berCol(k)) - log10(berCol(k-1)));
    end
    function s = esc_tex(str)
        s = strrep(char(str), '_', '\_');
        s = strrep(s, '#', '\#');
        s = strrep(s, '%', '\%');
        s = strrep(s, '&', '\&');
        s = strrep(s, '~', '$\approx$');
    end

% (1) Trap #1 table (VN & EN)
t1 = readtable(fullfile(dataDir, 'trap1_qam.csv'));
for lang = ["vi", "en"]
    fn = fullfile(tabDir, "trap1_" + lang + ".tex");
    fid = fopen(fn, 'w', 'n', 'UTF-8');
    comma = (lang == "vi");
    fprintf(fid, '\\begin{tabular}{@{}rcccr@{}}\n\\toprule\n');
    if comma
        fprintf(fid, '$M$ & (16) bản in ($V_u, V_v$) & (16) đã sửa ($V_{l_1}, V_{l_2}$) & Monte Carlo & Số lỗi MC\\\\\n\\midrule\n');
    else
        fprintf(fid, '$M$ & Printed (16) ($V_u, V_v$) & Corrected (16) ($V_{l_1}, V_{l_2}$) & Monte Carlo & MC errors\\\\\n\\midrule\n');
    end
    for r = 1:height(t1)
        fprintf(fid, '%d & %s & %s & %s & %d\\\\\n', t1.M(r), ...
            scifmt(t1.berPrinted(r), comma), scifmt(t1.berCorrected(r), comma), ...
            scifmt(t1.berMc(r), comma), t1.bitErrors(r));
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fclose(fid);
end

% (2) Trap #2 table (VN & EN)
t2 = readtable(fullfile(dataDir, 'trap2_psk.csv'));
for lang = ["vi", "en"]
    fn = fullfile(tabDir, "trap2_" + lang + ".tex");
    fid = fopen(fn, 'w', 'n', 'UTF-8');
    comma = (lang == "vi");
    fprintf(fid, '\\begin{tabular}{@{}rrcccc@{}}\n\\toprule\n');
    if comma
        fprintf(fid, '$M$ & $K$ & $\\sum\\Pr$, $\\sin$ & $\\sum\\Pr$, $\\cos$ (bản in) & $B_D$, $\\sin$ & $B_D$, $\\cos$ (bản in)\\\\\n\\midrule\n');
    else
        fprintf(fid, '$M$ & $K$ & $\\sum\\Pr$, $\\sin$ & $\\sum\\Pr$, $\\cos$ (printed) & $B_D$, $\\sin$ & $B_D$, $\\cos$ (printed)\\\\\n\\midrule\n');
    end
    for r = 1:height(t2)
        s1 = sprintf('$%.4f$', t2.sumPrSin(r)); s2 = sprintf('$%.4f$', t2.sumPrCos(r));
        if comma, s1 = strrep(s1,'.','{,}'); s2 = strrep(s2,'.','{,}'); end
        fprintf(fid, '%d & %d & %s & %s & %s & %s\\\\\n', t2.M(r), t2.K(r), ...
            s1, s2, scifmt(t2.bdSin(r), comma), scifmt(t2.bdCos(r), comma));
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fclose(fid);
end

% (3) SNR @ BER = 1e-4 for Figs. 2-4
f2 = readtable(fullfile(dataDir, 'fig2.csv'), TextType="string");
f3 = readtable(fullfile(dataDir, 'fig3.csv'), TextType="string");
f4 = readtable(fullfile(dataDir, 'fig4.csv'), TextType="string");
for lang = ["vi", "en"]
    fn = fullfile(tabDir, "snr1e4_" + lang + ".tex");
    fid = fopen(fn, 'w', 'n', 'UTF-8');
    comma = (lang == "vi");
    fprintf(fid, '\\begin{tabular}{@{}llccc@{}}\n\\toprule\n');
    spec = {f2, "Fig.~2", "PAM", [4 8 16], [0 3 6]; ...
            f3, "Fig.~3", "QAM", [4 16 64], [0 2 4]; ...
            f4, "Fig.~4", "PSK", [4 16 64], [3 4 5]};
    for b = 1:3
        [tb, flab, fam, Ms, Ns] = spec{b, :};
        if b > 1, fprintf(fid, '\\midrule\n'); end
        if comma
            fprintf(fid, 'Hình & Điều chế & $N=%d$ & $N=%d$ & $N=%d$\\\\\n\\midrule\n', Ns);
        else
            fprintf(fid, 'Fig. & Modulation & $N=%d$ & $N=%d$ & $N=%d$\\\\\n\\midrule\n', Ns);
        end
        for M = Ms
            mlab = sprintf('%d-%s', M, fam);
            if fam == "PSK" && M == 4, mlab = 'QPSK'; end
            fprintf(fid, '%s & %s', flab, mlab);
            for N = Ns
                rows = sortrows(tb(tb.order == M & tb.nRelays == N, :), "snrDb");
                x = snr_at_target(rows.snrDb, rows.berTheory, 1e-4);
                if isnan(x)
                    fprintf(fid, ' & --');
                elseif comma
                    fprintf(fid, ' & %s', vn(x, '%.1f'));
                else
                    fprintf(fid, ' & %.1f', x);
                end
            end
            fprintf(fid, '\\\\\n');
        end
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fclose(fid);
end

% (4) Ext 2 CRC SNR requirement & loss table (VN & EN)
ext2 = readtable(fullfile(dataDir, 'ext2.csv'), TextType="string");
for lang = ["vi", "en"]
    fn = fullfile(tabDir, "ext2_crc_" + lang + ".tex");
    fid = fopen(fn, 'w', 'n', 'UTF-8');
    comma = (lang == "vi");
    fprintf(fid, '\\begin{tabular}{@{}lrrrr@{}}\n\\toprule\n');
    if comma
        fprintf(fid, 'Điều chế & $L$ & $\\rho_{DT}$ tại $10^{-3}$ [dB] & $\\rho_{DT}$ tại $10^{-5}$ [dB] & Tổn thất tại $10^{-5}$ [dB]\\\\\n\\midrule\n');
    else
        fprintf(fid, 'Modulation & $L$ & $\\rho_{DT}$ at $10^{-3}$ [dB] & $\\rho_{DT}$ at $10^{-5}$ [dB] & Loss at $10^{-5}$ [dB]\\\\\n\\midrule\n');
    end
    for fam = ["QAM", "PSK"]
        baseRows = sortrows(ext2(ext2.family == fam & ext2.frameLength == 1, :), "snrDb");
        base5 = snr_at_target(baseRows.snrDb, baseRows.berTheory, 1e-5);
        for L = [1 10 100]
            rows = sortrows(ext2(ext2.family == fam & ext2.frameLength == L, :), "snrDb");
            s3 = snr_at_target(rows.snrDb, rows.berTheory, 1e-3);
            s5 = snr_at_target(rows.snrDb, rows.berTheory, 1e-5);
            loss5 = s5 - base5;
            if comma
                fprintf(fid, '16-%s & %d & %s & %s & %s\\\\\n', fam, L, vn(s3,'%.1f'), vn(s5,'%.1f'), vn(loss5,'%.1f'));
            else
                fprintf(fid, '16-%s & %d & %.1f & %.1f & %.1f\\\\\n', fam, L, s3, s5, loss5);
            end
        end
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fclose(fid);
end

% (5) Ext 4 constants table (VN & EN)
C4 = readtable(fullfile(dataDir, 'ext4_const.csv'), TextType="string");
for lang = ["vi", "en"]
    fn = fullfile(tabDir, "ext4_const_" + lang + ".tex");
    fid = fopen(fn, 'w', 'n', 'UTF-8');
    comma = (lang == "vi");
    fprintf(fid, '\\begin{tabular}{@{}lccccccc@{}}\n\\toprule\n');
    if comma
        fprintf(fid, 'Điều chế & $A$ & $c_1$ & $c_2$ & $Ac_1/c_2$ & $d^*_{\\alpha=2}$ & $d^*_{\\alpha=3}$ & $d^*_{\\alpha=4}$\\\\\n\\midrule\n');
    else
        fprintf(fid, 'Modulation & $A$ & $c_1$ & $c_2$ & $Ac_1/c_2$ & $d^*_{\\alpha=2}$ & $d^*_{\\alpha=3}$ & $d^*_{\\alpha=4}$\\\\\n\\midrule\n');
    end
    for r = 1:height(C4)
        if comma
            fprintf(fid, '%s & %s & %s & %s & %s & %s & %s & %s\\\\\n', C4.modulation(r), ...
                vn(C4.A(r),'%.3f'), vn(C4.c1(r),'%.3f'), vn(C4.c2(r),'%.3f'), vn(C4.ratio(r),'%.3f'), ...
                vn(C4.dstarA2(r),'%.2f'), vn(C4.dstarA3(r),'%.2f'), vn(C4.dstarA4(r),'%.2f'));
        else
            fprintf(fid, '%s & %.3f & %.3f & %.3f & %.3f & %.2f & %.2f & %.2f\\\\\n', C4.modulation(r), ...
                C4.A(r), C4.c1(r), C4.c2(r), C4.ratio(r), C4.dstarA2(r), C4.dstarA3(r), C4.dstarA4(r));
        end
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fclose(fid);
end

% (6) Ext 4 optimal placement d* table (VN & EN)
D4 = readtable(fullfile(dataDir, 'ext4_dopt.csv'));
for lang = ["vi", "en"]
    fn = fullfile(tabDir, "ext4_dopt_" + lang + ".tex");
    fid = fopen(fn, 'w', 'n', 'UTF-8');
    comma = (lang == "vi");
    fprintf(fid, '\\begin{tabular}{@{}ccccccc@{}}\n\\toprule\n');
    if comma
        fprintf(fid, '$N$ & $\\alpha$ & $d^*$ tiệm cận & \\multicolumn{3}{c}{$d^*$ tối ưu số} & $\\mathrm{BER}(0{,}5)/\\mathrm{BER}(d^*)$\\\\\n');
    else
        fprintf(fid, '$N$ & $\\alpha$ & Asympt.\\ $d^*$ & \\multicolumn{3}{c}{Numerical $d^*$} & $\\mathrm{BER}(0.5)/\\mathrm{BER}(d^*)$\\\\\n');
    end
    fprintf(fid, '\\cmidrule(lr){4-6}\n & & & 10~dB & 20~dB & 30~dB & 20~dB\\\\\n\\midrule\n');
    for r = 1:height(D4)
        if comma
            fprintf(fid, '%d & %d & %s & %s & %s & %s & %s\\\\\n', D4.N(r), D4.alpha(r), ...
                vn(D4.dstarAsym(r),'%.2f'), vn(D4.dstar10(r),'%.2f'), vn(D4.dstar20(r),'%.2f'), ...
                vn(D4.dstar30(r),'%.2f'), vn(D4.gain20(r),'%.2f'));
        else
            fprintf(fid, '%d & %d & %.2f & %.2f & %.2f & %.2f & %.2f\\\\\n', D4.N(r), D4.alpha(r), ...
                D4.dstarAsym(r), D4.dstar10(r), D4.dstar20(r), D4.dstar30(r), D4.gain20(r));
        end
        if r < height(D4) && D4.N(r+1) ~= D4.N(r), fprintf(fid, '\\midrule\n'); end
    end
    fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
    fclose(fid);
end

% (7) Full automated tests table (VN) for Appendix A
Ttests = readtable(fullfile(dataDir, 'tests_summary.csv'), TextType="string");
fid = fopen(fullfile(tabDir, 'tests_full_vi.tex'), 'w', 'n', 'UTF-8');
fprintf(fid, '\\begin{tabular}{@{}p{8.4cm}rrrl@{}}\n\\toprule\n');
fprintf(fid, 'Kiểm thử & Giá trị & Tham chiếu & Sai số t.đ. & KQ\\\\\n\\midrule\n');
for r = 1:height(Ttests)
    fprintf(fid, '%s & %s & %s & %s & Đạt\\\\\n', esc_tex(Ttests.test(r)), ...
        scifmt(Ttests.value(r), true), scifmt(Ttests.reference(r), true), ...
        sci2fmt(Ttests.relErr(r), true));
end
fprintf(fid, '\\bottomrule\n\\end{tabular}\n');
fclose(fid);

fprintf('Generated all LaTeX tables in %s (%d tests recorded).\n', tabDir, height(Ttests));
end
