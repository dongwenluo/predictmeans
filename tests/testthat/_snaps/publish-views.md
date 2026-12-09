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
      0 & 80.00\textsuperscript{AB} & 86.67\textsuperscript{ABC} & 71.50\textsuperscript{A} \\
      0.2 & 98.50\textsuperscript{ABCDE} & 108.50\textsuperscript{BCDE} & 89.67\textsuperscript{ABCD} \\
      0.4 & 114.67\textsuperscript{CDE} & 117.17\textsuperscript{CDE} & 110.83\textsuperscript{BCDE} \\
      0.6 & 124.83\textsuperscript{E} & 126.83\textsuperscript{E} & 118.50\textsuperscript{DE} \\
      \midrule
      SE & 6.51 &  &  \\
      SED & 9.21 &  &  \\
      LSD (5\%, tukey) & 31.41 &  &  \\
      \bottomrule
      \end{tabular}
      \begin{tablenotes}[flushleft]\footnotesize
      \item Degrees of freedom (residual): 55.
      \item Means sharing a letter do not differ at the 5\% level, p adjusted by 'tukey'.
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
      \begin{tabular}{llrrrr}
      \toprule
      Variety & nitro & Mean & SE & Lower 95\% & Upper 95\% \\
      \midrule
      \multirow{4}{*}{\rotatebox[origin=c]{90}{Golden Rain}} & 0 & 80.00\textsuperscript{A} & 6.51 & 66.96 & 93.04 \\
       & 0.2 & 98.50\textsuperscript{AB} & 6.51 & 85.46 & 111.54 \\
       & 0.4 & 114.67\textsuperscript{BC} & 6.51 & 101.62 & 127.71 \\
       & 0.6 & 124.83\textsuperscript{C} & 6.51 & 111.79 & 137.88 \\
      \addlinespace
      \multirow{4}{*}{\rotatebox[origin=c]{90}{Marvellous}} & 0 & 86.67\textsuperscript{A} & 6.51 & 73.62 & 99.71 \\
       & 0.2 & 108.50\textsuperscript{AB} & 6.51 & 95.46 & 121.54 \\
       & 0.4 & 117.17\textsuperscript{B} & 6.51 & 104.12 & 130.21 \\
       & 0.6 & 126.83\textsuperscript{B} & 6.51 & 113.79 & 139.88 \\
      \addlinespace
      \multirow{4}{*}{\rotatebox[origin=c]{90}{Victory}} & 0 & 71.50\textsuperscript{A} & 6.51 & 58.46 & 84.54 \\
       & 0.2 & 89.67\textsuperscript{AB} & 6.51 & 76.62 & 102.71 \\
       & 0.4 & 110.83\textsuperscript{BC} & 6.51 & 97.79 & 123.88 \\
       & 0.6 & 118.50\textsuperscript{C} & 6.51 & 105.46 & 131.54 \\
      \bottomrule
      \end{tabular}
      \begin{tablenotes}[flushleft]\footnotesize
      \item Degrees of freedom (residual): 55.
      \item Means sharing a letter do not differ at the 5\% level, p adjusted by 'tukey' within each level of Variety.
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
      | 0 | 79.39 | A | 3.76 | (71.86, 86.92) |
      | 0.2 | 98.89 | B | 3.76 | (91.36, 106.42) |
      | 0.4 | 114.22 | C | 3.76 | (106.69, 121.75) |
      | 0.6 | 123.39 | C | 3.76 | (115.86, 130.92) |
      
      Degrees of freedom (residual): 55.\
      Means sharing a letter do not differ at the 5% level, p adjusted by 'tukey'.\
      SED: 5.31; LSD (5%, tukey): 14.08.

---

    Code
      print(tb$nested)
    Output
      ---------------------------------------------------------
      Variety      nitro       Mean    SE  Lower 95%  Upper 95%
      ---------------------------------------------------------
      Golden Rain  0       80.00 A   6.51      66.96      93.04
                   0.2     98.50 AB  6.51      85.46     111.54
                   0.4    114.67 BC  6.51     101.62     127.71
                   0.6    124.83 C   6.51     111.79     137.88
      Marvellous   0       86.67 A   6.51      73.62      99.71
                   0.2    108.50 AB  6.51      95.46     121.54
                   0.4    117.17 B   6.51     104.12     130.21
                   0.6    126.83 B   6.51     113.79     139.88
      Victory      0       71.50 A   6.51      58.46      84.54
                   0.2     89.67 AB  6.51      76.62     102.71
                   0.4    110.83 BC  6.51      97.79     123.88
                   0.6    118.50 C   6.51     105.46     131.54
      ---------------------------------------------------------
      Degrees of freedom (residual): 55.
      Means sharing a letter do not differ at the 5% level, p adjusted by 'tukey' within each level of Variety.
      SED: 9.21; LSD (5%, tukey): 24.39.

