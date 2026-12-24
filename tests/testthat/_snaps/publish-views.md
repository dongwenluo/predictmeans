# LaTeX and Markdown views are stable (snapshots)

    Code
      cat(format(tb$wide, "latex"), sep = "\n")
    Output
      % needs \usepackage{booktabs, multirow, graphicx, threeparttable}
      \begin{table}[htbp]
      \centering
      \begin{threeparttable}
      \caption{Grain yield}
      \begin{tabular}{lrrr}
      \toprule
       & \multicolumn{3}{c}{Variety} \\
      \cmidrule(lr){2-4}
      nitro & Golden Rain & Marvellous & Victory \\
      \midrule
      0 & 80.00\textsuperscript{ab} & 86.67\textsuperscript{abc} & 71.50\textsuperscript{a} \\
      0.2 & 98.50\textsuperscript{abcde} & 108.50\textsuperscript{bcde} & 89.67\textsuperscript{abcd} \\
      0.4 & 114.67\textsuperscript{cde} & 117.17\textsuperscript{cde} & 110.83\textsuperscript{bcde} \\
      0.6 & 124.83\textsuperscript{e} & 126.83\textsuperscript{e} & 118.50\textsuperscript{de} \\
      \midrule
      SE & 6.51 &  &  \\
      SED & 9.21 &  &  \\
      LSD (5\%, tukey) & 31.41 &  &  \\
      \bottomrule
      \end{tabular}
      \begin{tablenotes}[flushleft]\footnotesize
      \item Each mean: averaged over Block with equal weights.
      \item Degrees of freedom of the means (residual): 55.
      \item Means sharing a letter: no difference detected at the 5\% level, p adjusted by 'tukey' (not evidence that they are equal).
      \item Confidence limits of the means: layout = "long".
      \item SE, SED and LSD in the rows under the means.
      \end{tablenotes}
      \end{threeparttable}
      \end{table}

---

    Code
      cat(format(tb$nested, "latex"), sep = "\n")
    Output
      % needs \usepackage{booktabs, multirow, graphicx, threeparttable}
      \begin{table}[htbp]
      \centering
      \begin{threeparttable}
      \begin{tabular}{lrrrr}
      \toprule
      nitro & Mean & SE & Lower 95\% & Upper 95\% \\
      \midrule
      \multicolumn{5}{l}{\textit{Golden Rain}} \\
      0 & 80.00\textsuperscript{a} & 6.51 & 66.96 & 93.04 \\
      0.2 & 98.50\textsuperscript{ab} & 6.51 & 85.46 & 111.54 \\
      0.4 & 114.67\textsuperscript{bc} & 6.51 & 101.62 & 127.71 \\
      0.6 & 124.83\textsuperscript{c} & 6.51 & 111.79 & 137.88 \\
      \addlinespace
      \multicolumn{5}{l}{\textit{Marvellous}} \\
      0 & 86.67\textsuperscript{a} & 6.51 & 73.62 & 99.71 \\
      0.2 & 108.50\textsuperscript{ab} & 6.51 & 95.46 & 121.54 \\
      0.4 & 117.17\textsuperscript{b} & 6.51 & 104.12 & 130.21 \\
      0.6 & 126.83\textsuperscript{b} & 6.51 & 113.79 & 139.88 \\
      \addlinespace
      \multicolumn{5}{l}{\textit{Victory}} \\
      0 & 71.50\textsuperscript{a} & 6.51 & 58.46 & 84.54 \\
      0.2 & 89.67\textsuperscript{ab} & 6.51 & 76.62 & 102.71 \\
      0.4 & 110.83\textsuperscript{bc} & 6.51 & 97.79 & 123.88 \\
      0.6 & 118.50\textsuperscript{c} & 6.51 & 105.46 & 131.54 \\
      \bottomrule
      \end{tabular}
      \begin{tablenotes}[flushleft]\footnotesize
      \item Each mean: averaged over Block with equal weights.
      \item Degrees of freedom of the means (residual): 55.
      \item Means sharing a letter: no difference detected at the 5\% level, p adjusted by 'tukey' within each level of Variety (not evidence that they are equal).
      \item SED: 9.21; LSD (5\%, tukey): 24.39.
      \end{tablenotes}
      \end{threeparttable}
      \end{table}

---

    Code
      cat(format(tb$one, "markdown", letters = "column", ci = "joined"), sep = "\n")
    Output
      | nitro | Mean |   | SE | 95% CI |
      | :-- | --: | :-- | --: | --: |
      | 0 | 79.39 | a | 3.76 | (71.86, 86.92) |
      | 0.2 | 98.89 | b | 3.76 | (91.36, 106.42) |
      | 0.4 | 114.22 | c | 3.76 | (106.69, 121.75) |
      | 0.6 | 123.39 | c | 3.76 | (115.86, 130.92) |
      
      Each mean: averaged over Variety, Block with equal weights.\
      Degrees of freedom of the means (residual): 55.\
      Means sharing a letter: no difference detected at the 5% level, p adjusted by 'tukey' (not evidence that they are equal).\
      SED: 5.31; LSD (5%, tukey): 14.08.

---

    Code
      cat(pv_ascii(capture.output(print(tb$nested))), sep = "\n")
    Output
      ---------------------------------------------------------
      Variety      nitro       Mean    SE  Lower 95%  Upper 95%
      ---------------------------------------------------------
      Golden Rain  0       80.00 a   6.51      66.96      93.04
                   0.2     98.50 ab  6.51      85.46     111.54
                   0.4    114.67 bc  6.51     101.62     127.71
                   0.6    124.83 c   6.51     111.79     137.88
      Marvellous   0       86.67 a   6.51      73.62      99.71
                   0.2    108.50 ab  6.51      95.46     121.54
                   0.4    117.17 b   6.51     104.12     130.21
                   0.6    126.83 b   6.51     113.79     139.88
      Victory      0       71.50 a   6.51      58.46      84.54
                   0.2     89.67 ab  6.51      76.62     102.71
                   0.4    110.83 bc  6.51      97.79     123.88
                   0.6    118.50 c   6.51     105.46     131.54
      ---------------------------------------------------------
      Each mean: averaged over Block with equal weights.
      Degrees of freedom of the means (residual): 55.
      Means sharing a letter: no difference detected at the 5% level, p adjusted by 'tukey' within each level of Variety (not evidence that they are equal).
      SED: 9.21; LSD (5%, tukey): 24.39.

