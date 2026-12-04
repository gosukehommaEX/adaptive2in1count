# Scripts for the Supporting Information

Run both scripts from the package root, in the order below. The exhibits of the
main text are produced by the pair of scripts in `inst/scripts`, which are
independent of these.

1. `data_generate.R` evaluates the operating characteristics and writes one
   `.rds` file per exhibit to `data/`.
2. `table_and_figure_supplementary.R` reads those files and writes the figures
   as `.pdf` and `.eps` and the tables as `.tex` to `results/`.

Step 3 of `data_generate.R` generates fifteen thousand replicate trials for
each of eight settings and fits the negative binomial model to each of them,
which takes several minutes. Step 4 simulates ten thousand trials for each of
eight scenarios under the design alternatives and takes about an hour. The
rest of the script takes seconds.

The trial run and the production run, and the saving of each simulated
scenario so that a stopped run continues where it stopped, work as described
in `inst/scripts/README.md`: a trial run writes to `../trial_run/` and a
production run, chosen by `options(adaptive2in1count.production = TRUE)`,
writes to `data/` and `results/`.

## Exhibits

| File | Content |
| --- | --- |
| `figureS1_required_size` | Patients required in the large trial and expected sample size against the dropout proportion, for the COPD design in both configurations |
| `figureS2_statistic_correlation` | Correlation of the interim statistic with the three final statistics against the size of the large trial, for both reference designs |
| `tableS1_correlation_check.tex` | Closed-form correlations of the interim statistic with the final statistics, in both configurations, against the correlations of statistics computed from generated patients |
| `tableS2_power_check.tex` | Power by simulation with the dispersion known and estimated, for both designs and both configurations |
| `supplementary_numbers.txt` | Every number the Supporting Information quotes, and the numbers of the main text that come from these files, written as plain text |

Step 5 writes `supplementary_numbers.txt`. The main text quotes the required
sizes of Figure S1 and the gaps of Tables S1 and S2, so that file is the
reference for those sentences as well.

Table S1 compares the closed-form correlations of the three statistics with
the correlations of statistics computed from generated patients. Each simulated
statistic is the log rate ratio of the negative binomial model with an offset
for the exposure and the dispersion held at its design value, which is the
analysis the closed forms describe, and the table reports each gap in units of
its Monte Carlo standard error.

## Conventions

The design parameters at the head of `data_generate.R` are the same as those of
the main text, so the two scripts describe the same two reference designs. The
`dispersion` argument is the shape of the gamma frailty, as in Homma and Daimon
(2019) and as in the `size` argument of `rnbinom()`, and is the reciprocal of
the dispersion parameter reported by Tang (2015) and by Zhu and Lakkis (2014).

Figures are written twelve inches wide with twenty point type, so that
`\includegraphics[width=\textwidth]` scales them to about six inches and leaves
roughly ten point type on the page.
