# Scripts for the main text

Run both scripts from the package root, in the order below. The exhibits of the
Supporting Information are produced by the pair of scripts in
`inst/supplementary`, which are independent of these.

1. `data_generate.R` evaluates the operating characteristics and writes one
   `.rds` file per exhibit to `data/`.
2. `table_and_figure_manuscript.R` reads those files and writes the figures as
   `.pdf` and `.eps` and the tables as `.tex` to `results/`.

Separating the two steps means that a change to a figure or a table does not
require the operating characteristics to be evaluated again.

## Trial run and production run

Step 7 of `data_generate.R` simulates trials, one hundred thousand per scenario,
and takes hours; the rest of the script takes about a minute. Both scripts
therefore have two modes, chosen by an option set before they are sourced.

- Trial run (the default). Every scenario is simulated with one hundred
  replications and everything is written to `../trial_run/` beside the package
  root, so that the whole pipeline is checked in a few minutes and nothing it
  writes can be mistaken for a result of the article.
- Production run. `options(adaptive2in1count.production = TRUE)` before
  sourcing the scripts writes to `data/` and `results/`.

In a production run each simulated scenario is saved to `data/simulation/` as
soon as it is finished, and a line with its running time is added to
`data/simulation/simulation_log.csv`. A run that is stopped therefore continues
from the first unfinished scenario when the script is sourced again. Setting
`options(adaptive2in1count.simulation_hours = 6)` stops a run from starting a
new scenario after six hours, so that a run started at night ends by itself;
the steps after the simulation then wait for the next run. The seeds are fixed,
so a saved scenario is the result a new run would give. Setting
`rerun_simulations <- TRUE` at the top of the script simulates every scenario
again.

## Reference designs

| Design | Endpoints | Structure |
| --- | --- | --- |
| Chronic obstructive pulmonary disease (COPD) | Moderate or severe exacerbations over the first half year at the interim analysis and over the year at both final analyses | Shared: the half-year count is part of the one-year count |
| Relapsing multiple sclerosis (MS) | New lesions on magnetic resonance imaging over half a year (Phase 2) and relapses over a year (Phase 3) | Distinct: the two endpoints count different events |

The parameters and their sources are given at the top of `data_generate.R`.

## Exhibits

| File | Content |
| --- | --- |
| `figure1_type_one_error` | Maximum type I error rate against the cutpoint, by design, configuration and dropout, with the false rejection rate under the partial null hypothesis for MS |
| `figure2_power` | Power against the cutpoint for MS in configuration A, by treatment effect and dropout |
| `figure3_endpoint_correlation` | Within-patient correlation of the two MS counts, separated into its frailty and follow-up sources, against the correlation of the two estimated log rate ratios |
| `figure4_real_trial` | Power of the tezepelumab design against the cutpoint, by interim window, dropout and set of design assumptions |
| `table1_operating_characteristics.tex` | Operating characteristics of COPD at cutpoints calibrated to a target probability of expansion, with the limit the cutpoint places on the power and the required size of the large trial |
| `table2_validation.tex` | Type I error rates by simulation with the dispersion known and estimated, for both designs, both configurations and the MS partial null hypothesis |
| `table3_real_trial.tex` | The tezepelumab design at calibrated cutpoints, under the assumptions of each of the two trials |
| `manuscript_numbers.txt` | Every number the main text quotes, written as plain text |

Step 10 writes `manuscript_numbers.txt`, which collects every number the main
text quotes in the order in which the text uses them. Checking a sentence
against that file is the same as checking it against the evaluation, so no
number in the manuscript rests on a transcription. Statements about the shape
of a curve (a rise, a fall, a trough, or one curve lying above another) are
checked there on grids finer than the ones the figures are drawn from:
cutpoints in steps of 0.001 for Figures 2 and 4 and for the COPD design, and
dropout proportions in steps of 0.0025 for Figure 3.

Each `.tex` file is a complete `table` environment that uses only standard
LaTeX commands, so it can be uploaded to the manuscript source without further
editing.

## Figures and type size

Figures are written twelve inches wide with twenty point type, so that
`\includegraphics[width=\textwidth]` scales them to about six inches and leaves
roughly ten point type on the page, which matches the body text. Changing
`save_fig()` therefore requires `base_size` in `theme_ms` to be changed in the
same proportion, otherwise the printed type no longer matches the body text.

## The dispersion parameter

The package and the manuscript write the negative binomial as in Homma and
Daimon (2019), so `dispersion` is the shape of the gamma frailty and the
variance of a count with mean `mu` is `mu + mu^2 / dispersion`. This is the
`size` argument of `rnbinom()`. Tang (2015) and Zhu and Lakkis (2014) instead
report the variance of the frailty, which is the reciprocal. A protocol that
states a dispersion of 2.4 in their sense therefore enters these scripts as
`dispersion = 1 / 2.4`, which step 9 of `data_generate.R` does for the
tezepelumab design.
