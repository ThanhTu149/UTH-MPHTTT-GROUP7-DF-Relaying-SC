# English IEEE Journal Manuscript (Group 7)

This directory contains the English-language `IEEEtran` (`journal, a4paper, 10pt`) version of the Group 7 paper reproducing Bao & Kong (JCN 2009, DOI: `10.1109/JCN.2009.6388392`).

## Build

From `report/ieee_en/`, run XeLaTeX twice (Windows Times New Roman + Cambria Math via `unicode-math`):

```powershell
xelatex --disable-installer -interaction=nonstopmode paper.tex
xelatex --disable-installer -interaction=nonstopmode paper.tex
```

The manuscript shares figures in `../../results/figures/` and IEEE-ordered references `[1]–[12]` in `../references.tex`.
