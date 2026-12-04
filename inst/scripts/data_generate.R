# Generates the operating characteristics shown by the figures and tables of the
# main text. Run from the package root. Results are written as .rds files to
# inst/scripts/data. The exhibits of the Supporting Information are produced by
# the pair of scripts in inst/supplementary.

library(adaptive2in1count)

# A trial run checks the whole pipeline in a few minutes before the run that
# produces the article, which takes hours. It simulates every scenario with
# trial_nsim replications and writes to trial_run/ beside the package root, so
# that nothing it writes can be mistaken for a result of the article. The run
# that produces the article sets
#   options(adaptive2in1count.production = TRUE)
# before sourcing this script.
production <- isTRUE(getOption("adaptive2in1count.production", FALSE))
trial_nsim <- 100
data_dir <- if (production) {
  file.path("inst", "scripts", "data")
} else {
  file.path("..", "trial_run", "scripts", "data")
}
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
message(if (production) "production run" else "trial run", ", writing to ",
        data_dir)

alpha <- 0.025
window2 <- 1
target_power <- 0.85

# The exponential follow-up period is not defined at a dropout proportion of
# zero, where the period is complete by definition.
shape_for <- function(dropout) {
  if (dropout <= 0) "complete" else "exponential"
}

# Two reference designs, one for each endpoint structure. Each is a list of the
# arguments the functions of the package take, so that a scenario is the design
# with some of its entries replaced.
#
# Chronic obstructive pulmonary disease. One process of moderate or severe
# exacerbations is read over the first half year at the interim analysis and
# over the year at both final analyses, so the half-year count is part of the
# one-year count and the shared structure applies. The rate lies within the
# negative binomial estimates that Keene et al. (2007) report for the TRISTAN
# study, 1.16 to 1.71 exacerbations per year. Their dispersion estimate of 0.46
# for the variance of the frailty corresponds to a dispersion of about 2.2 here,
# so the dispersion below describes a more heterogeneous population. That study
# lost 39 per cent of the placebo group before the end of the trial, so a
# dropout proportion of 0.3 is taken as the reference.
copd <- list(rate1 = 1.3, rate2 = 1.3, dispersion1 = 0.8, dispersion2 = 0.8,
             shared = 0.8, n1 = 80, n2 = 120, n3 = 750, window1 = 0.5,
             window2 = window2, dropout = 0.3, dropout_shape = "exponential",
             alpha = alpha, ratio1 = 1, ratio2 = 1, small_endpoint = "phase2",
             endpoints = "shared")
copd_alternative <- list(ratio1 = 0.75, ratio2 = 0.75)
#
# Relapsing multiple sclerosis. The Phase 2 endpoint is the number of new
# lesions on magnetic resonance imaging over half a year and the Phase 3
# endpoint is the number of relapses over a year, so the two endpoints count
# different events and the distinct structure applies. The lesion rate of 10
# per year and the dispersion of 1 / 3 follow the scenarios of Mutze et al.
# (2019, Table 3) and Friede and Schmidli (2010). The relapse rate of 0.6 per
# year and the dispersion of 1 follow the placebo group of AFFIRM (Wang et al.,
# 2009), whose mean follow-up of 1.80 of 2 years corresponds to a dropout
# proportion of 0.2. No published value describes how lesions and relapses
# share a frailty, so the shared shape of 0.2 is varied in Figure 3.
ms <- list(rate1 = 10, rate2 = 0.6, dispersion1 = 1 / 3, dispersion2 = 1,
           shared = 0.2, n1 = 50, n2 = 100, n3 = 800, window1 = 0.5,
           window2 = window2, dropout = 0.2, dropout_shape = "exponential",
           alpha = alpha, ratio1 = 1, ratio2 = 1, small_endpoint = "phase2",
           endpoints = "distinct")
ms_alternative <- list(ratio1 = 0.5, ratio2 = 0.7)

# A design with some of its entries replaced. The follow-up period follows the
# dropout proportion, so that a scenario cannot pair a proportion of zero with
# the exponential period.
with_design <- function(design, ...) {
  out <- utils::modifyList(design, list(...))
  out$dropout_shape <- shape_for(out$dropout)
  out
}

# Calls a function of the package with the entries of a design that it takes.
# The functions differ in whether they take alpha and the sizes, and a design
# carries all of them.
call_with <- function(fun, arguments) {
  do.call(fun, arguments[intersect(names(arguments), names(formals(fun)))])
}

cutpoints <- seq(0.4, 2, by = 0.05)

# Step 7 simulates trials and takes hours, most of it in the fits that estimate
# the dispersion. Each scenario is saved to its own file as soon as it is
# finished and read back on the next run, so a run that is stopped continues
# from the first unfinished scenario. Their seeds are fixed, so a saved result
# is the result a new run would give. Set rerun_simulations to TRUE to simulate
# every scenario again. A trial run always simulates again, since it is quick.
# simulation_hours stops the run from starting a new scenario once that many
# hours have passed, so that a run started at night can be left to end by
# itself; the steps after the simulation then wait for the next run.
rerun_simulations <- FALSE
simulation_hours <- getOption("adaptive2in1count.simulation_hours", Inf)
run_start <- Sys.time()

## (1) Maximum type I error rate against the cutpoint, for both designs and
## both configurations. The maximum is taken over a grid of nuisance rates and
## dispersions. For the multiple sclerosis design the same maximum is taken of
## the false rejection rate under the partial null hypothesis in which the
## lesions carry the design effect and the relapses none. With the small trial
## on the Phase 2 endpoint only a rejection by the large trial is then false,
## and with the small trial on the Phase 3 endpoint every rejection is.
message("(1/10) maximum type I error rate against the cutpoint")
nuisance <- list(
  copd = expand.grid(rate2 = c(0.8, 1.3, 2), dispersion2 = c(0.5, 0.8, 1.5)),
  ms = expand.grid(rate1 = c(5, 10, 20), rate2 = c(0.3, 0.6, 1.2),
                   dispersion2 = c(0.5, 1, 2)))
designs <- list(copd = copd, ms = ms)
panel1 <- expand.grid(design = c("copd", "ms"), dropout = c(0, 0.2, 0.4),
                      endpoint = c("phase2", "phase3"),
                      hypothesis = c("global", "partial"),
                      stringsAsFactors = FALSE)
panel1 <- panel1[!(panel1$design == "copd" & panel1$hypothesis == "partial"), ]
typeI_all <- do.call(rbind, lapply(seq_len(nrow(panel1)), function(i) {
  p <- panel1[i, ]
  grid <- nuisance[[p$design]]
  do.call(rbind, lapply(seq_len(nrow(grid)), function(k) {
    arguments <- utils::modifyList(
      with_design(designs[[p$design]], dropout = p$dropout,
                  small_endpoint = p$endpoint, cutpoint = cutpoints),
      as.list(grid[k, , drop = FALSE]))
    if (p$design == "copd") {
      arguments$rate1 <- arguments$rate2
      arguments$dispersion1 <- arguments$dispersion2
      arguments$shared <- arguments$dispersion2
    }
    if (p$hypothesis == "partial") {
      arguments$ratio1 <- ms_alternative$ratio1
    }
    fit <- call_with(adaptive2in1count, arguments)$results
    data.frame(p, rate1 = arguments$rate1, rate2 = arguments$rate2,
               dispersion2 = arguments$dispersion2, cutpoint = fit$cutpoint,
               type1 = if (p$hypothesis == "partial" &&
                           p$endpoint == "phase2") {
                 fit$rejection_large
               } else {
                 fit$rejection
               }, stringsAsFactors = FALSE, row.names = NULL)
  }))
}))
typeI_key <- interaction(typeI_all$design, typeI_all$dropout,
                         typeI_all$endpoint, typeI_all$hypothesis,
                         round(typeI_all$cutpoint, 3), drop = TRUE)
typeI_curve <- do.call(rbind, lapply(split(typeI_all, typeI_key), function(b) {
  b[which.max(b$type1), c("design", "dropout", "endpoint", "hypothesis",
                          "cutpoint", "type1")]
}))
typeI_curve <- typeI_curve[order(typeI_curve$design, typeI_curve$hypothesis,
                                 typeI_curve$endpoint, typeI_curve$dropout,
                                 typeI_curve$cutpoint), ]
rownames(typeI_curve) <- NULL
saveRDS(typeI_curve, file.path(data_dir, "typeI_curve.rds"))

## (2) Power against the cutpoint, by treatment effect and dropout, for the
## multiple sclerosis design with the small trial on the lesions. A strong
## effect on the lesions makes the small trial a reliable winner, which is the
## situation in which expansion can lower the power.
message("(2/10) power against the cutpoint")
panel2 <- expand.grid(ratio2 = c(0.7, 0.8), ratio1 = c(0.4, 0.5, 0.6),
                      dropout = c(0, 0.2, 0.4))
power_curve <- do.call(rbind, lapply(seq_len(nrow(panel2)), function(i) {
  fit <- call_with(adaptive2in1count_power,
                   with_design(ms, cutpoint = cutpoints,
                               ratio1 = panel2$ratio1[i],
                               ratio2 = panel2$ratio2[i],
                               dropout = panel2$dropout[i]))
  data.frame(dropout = panel2$dropout[i], fit$results)
}))
saveRDS(power_curve, file.path(data_dir, "power_curve.rds"))

## (3) Within-patient correlation of the two counts, by its two sources, and
## the correlation of the two estimated log rate ratios on the same patients,
## for the multiple sclerosis design.
message("(3/10) within-patient correlation of the two endpoints")
panel4 <- expand.grid(dropout = seq(0, 0.6, by = 0.05),
                      shared = c(0, 0.1, 0.2, 1 / 3),
                      window1 = c(0.25, 0.5, 1))
correlation_endpoint <- do.call(rbind, lapply(seq_len(nrow(panel4)), function(i) {
  arguments <- with_design(ms, dropout = panel4$dropout[i],
                           shared = panel4$shared[i],
                           window1 = panel4$window1[i])
  data.frame(dropout = panel4$dropout[i], shared = panel4$shared[i],
             window1 = panel4$window1[i],
             correlation = call_with(endpoint_correlation, arguments),
             # With the same patients behind the interim and the large trial
             # statistics, their correlation is rho_0 of the article. The
             # number of patients cancels, so any common value serves.
             statistic = call_with(
               design_components,
               utils::modifyList(arguments, list(n1 = 100, n2 = 100, n3 = 100))
             )$correlation[["interim_large"]])
}))
saveRDS(correlation_endpoint, file.path(data_dir, "correlation_endpoint.rds"))
# A setting outside Figure 3 in which rho_0 exceeds the correlation of the
# counts: a short interim window, a shared component at its upper bound and
# higher rates.
ordering_example <- list(rate1 = 5, rate2 = 5, dispersion1 = 0.7,
                         dispersion2 = 0.8, shared = 0.7, window1 = 0.25,
                         window2 = window2, dropout = 0.4,
                         dropout_shape = "exponential")
ordering_counts <- do.call(endpoint_correlation, ordering_example)
ordering_statistic <- do.call(
  design_components, c(ordering_example, list(n1 = 100, n2 = 100, n3 = 100))
)$correlation[["interim_large"]]
# The same comparison along the curves of Figure 3 on a grid of dropout
# proportions finer than the one the figure is drawn from, so that the ordering
# stated in Section 3.4 is checked along the curves and not only at the points
# of the figure. Both correlations coincide under complete follow-up, so an
# excess below the tolerance is treated as equality.
fine_step <- 0.0025
fine_tolerance <- 1e-9
ordering_excess <- function(dropout, shared, window1) {
  arguments <- with_design(ms, dropout = dropout, shared = shared,
                           window1 = window1)
  call_with(design_components,
            utils::modifyList(arguments, list(n1 = 100, n2 = 100, n3 = 100))
  )$correlation[["interim_large"]] -
    call_with(endpoint_correlation, arguments)
}
fine_grid <- expand.grid(dropout = seq(0, 0.6, by = fine_step),
                         shared = c(0, 0.1, 0.2, 1 / 3),
                         window1 = c(0.25, 0.5, 1))
fine_grid$excess <- vapply(seq_len(nrow(fine_grid)), function(i) {
  ordering_excess(fine_grid$dropout[i], fine_grid$shared[i],
                  fine_grid$window1[i])
}, numeric(1))
fine_key <- interaction(fine_grid$shared, fine_grid$window1, drop = TRUE)
# For each curve on which rho_0 exceeds the counts, the run of grid points where
# it does and the upper end of that run located by root finding.
fine_curves <- split(fine_grid, fine_key)
fine_reversals <- do.call(rbind, lapply(fine_curves, function(b) {
  b <- b[order(b$dropout), ]
  above <- which(b$excess > fine_tolerance)
  if (length(above) == 0L) {
    return(NULL)
  }
  last <- max(above)
  upper <- if (last < nrow(b)) {
    stats::uniroot(function(d) {
      ordering_excess(d, b$shared[1], b$window1[1])
    }, b$dropout[c(last, last + 1L)], tol = 1e-10)$root
  } else {
    NA_real_
  }
  data.frame(shared = b$shared[1], window1 = b$window1[1],
             first = b$dropout[min(above)],
             last = b$dropout[last], runs = sum(diff(above) > 1) + 1L,
             upper = upper, largest = max(b$excess))
}))

## (4) Correlation of the interim statistic with the two final statistics in
## the two reference designs, quoted in Section 3.4. Figure S2 of the
## Supporting Information shows them against the size of the large trial.
message("(4/10) correlation between the statistics")
correlation_reference <- do.call(rbind, lapply(names(designs), function(nm) {
  do.call(rbind, lapply(c("phase2", "phase3"), function(ep) {
    rho <- call_with(adaptive2in1count_correlation,
                     with_design(designs[[nm]], small_endpoint = ep))
    data.frame(design = nm, endpoint = ep, interim_small = rho$interim_small,
               interim_large = rho$interim_large, stringsAsFactors = FALSE)
  }))
}))
saveRDS(correlation_reference, file.path(data_dir, "correlation_reference.rds"))

## (5) Operating characteristics at cutpoints calibrated to a target
## probability of expansion, with the limit that the cutpoint places on the
## power and the size of the large trial that the target power requires.
message("(5/10) operating characteristics at calibrated cutpoints")
targets <- seq(0.3, 0.95, by = 0.05)
operating_rows <- function(design, alternative, endpoint) {
  base <- with_design(design, small_endpoint = endpoint)
  do.call(rbind, lapply(targets, function(target) {
    cutpoint <- call_with(adaptive2in1count_cutpoint,
                          c(utils::modifyList(base, alternative),
                            list(target = target)))$cutpoint
    at_cut <- utils::modifyList(base, list(cutpoint = cutpoint))
    under_null <- call_with(adaptive2in1count, at_cut)$results
    under_alternative <- call_with(adaptive2in1count,
                                   utils::modifyList(at_cut,
                                                     alternative))$results
    # The limit is the closed form of the power of an arbitrarily large trial.
    # A target power at or above it has no size, which the size function
    # reports as an error.
    solved <- try(call_with(adaptive2in1count_size,
                            c(utils::modifyList(at_cut, alternative),
                              list(target = target_power))),
                  silent = TRUE)
    data.frame(endpoint = endpoint, target = target, cutpoint = cutpoint,
               go_null = under_null$go_probability,
               type1 = under_null$rejection,
               size_null = under_null$expected_size,
               go_alternative = under_alternative$go_probability,
               power = under_alternative$rejection,
               power_small = under_alternative$rejection_small,
               power_large = under_alternative$rejection_large,
               limit = under_alternative$limit,
               required = if (inherits(solved, "try-error")) {
                 NA_real_
               } else {
                 sum(solved$n3)
               },
               size_alternative = under_alternative$expected_size,
               stringsAsFactors = FALSE)
  }))
}
# Table 1 shows the chronic obstructive pulmonary disease design with the small
# trial on the interim window. The other configuration and the multiple
# sclerosis design are quoted in the text.
operating_table <- rbind(operating_rows(copd, copd_alternative, "phase2"),
                         operating_rows(copd, copd_alternative, "phase3"))
saveRDS(operating_table, file.path(data_dir, "operating_table.rds"))
operating_ms <- rbind(operating_rows(ms, ms_alternative, "phase2"),
                      operating_rows(ms, ms_alternative, "phase3"))
saveRDS(operating_ms, file.path(data_dir, "operating_ms.rds"))

## (6) The partial null hypothesis of the multiple sclerosis design at the
## cutpoints calibrated in step 5.
message("(6/10) the partial null hypothesis at calibrated cutpoints")
partial_table <- do.call(rbind, lapply(c("phase2", "phase3"), function(ep) {
  rows <- operating_ms[operating_ms$endpoint == ep, ]
  out <- call_with(adaptive2in1count,
                   with_design(ms, small_endpoint = ep,
                               cutpoint = rows$cutpoint,
                               ratio1 = ms_alternative$ratio1))$results
  data.frame(endpoint = ep, target = rows$target, cutpoint = rows$cutpoint,
             go_probability = out$go_probability,
             false_rejection = if (ep == "phase2") {
               out$rejection_large
             } else {
               out$rejection
             }, stringsAsFactors = FALSE)
}))
saveRDS(partial_table, file.path(data_dir, "partial_table.rds"))

## (7) Type I error rates by simulation, with the dispersion held at its design
## value and with the dispersion estimated from the data (Table 2). The power
## under the alternatives is simulated by the scripts of the Supporting
## Information (Table S2).
message("(7/10) type I error rates by simulation")
validation_cutpoints <- c(0.8, 1.2, 1.6)
# A type I error rate near 0.025 has a binomial standard error of about 0.0005
# at one hundred thousand replications.
null_nsim <- if (production) 100000 else trial_nsim
simulation_seed <- 20260806
small_sizes <- list(copd = c(30, 45, 200), ms = c(25, 50, 200))
simulation_scenarios <- list()
for (sizes in c("reference", "small")) {
  for (nm in c("copd", "ms")) {
    hypotheses <- if (nm == "copd") {
      "global"
    } else if (sizes == "reference") {
      c("global", "partial")
    } else {
      "partial"
    }
    for (h in hypotheses) {
      for (ep in c("phase2", "phase3")) {
        simulation_scenarios[[length(simulation_scenarios) + 1L]] <- list(
          key = paste(nm, sizes, h, ep, sep = "_"), design = nm,
          sizes = sizes, hypothesis = h, endpoint = ep, nsim = null_nsim)
      }
    }
  }
}
sim_dir <- file.path(data_dir, "simulation")
dir.create(sim_dir, recursive = TRUE, showWarnings = FALSE)
resimulate <- rerun_simulations || !production
# A scenario is the design with the sizes, the configuration and the hypothesis
# of the scenario. Under the partial null hypothesis the lesions carry the
# design effect and the relapses none, and with the small trial on the lesions
# only a rejection by the large trial is false.
scenario_arguments <- function(z) {
  design <- designs[[z$design]]
  sizes <- if (z$sizes == "small") {
    small_sizes[[z$design]]
  } else {
    c(design$n1, design$n2, design$n3)
  }
  with_design(design, n1 = sizes[1], n2 = sizes[2], n3 = sizes[3],
              small_endpoint = z$endpoint, cutpoint = validation_cutpoints,
              ratio1 = if (z$hypothesis == "partial") {
                ms_alternative$ratio1
              } else {
                1
              }, ratio2 = 1)
}
false_part <- function(z) {
  if (z$hypothesis == "partial" && z$endpoint == "phase2") "large" else "all"
}
# Runs a list of scenarios, reading back every scenario whose file exists and
# saving each new one as soon as it is finished. Returns NULL when the time
# allowed by simulation_hours ran out before every scenario was finished.
run_scenarios <- function(scenarios, simulate_one) {
  rows <- vector("list", length(scenarios))
  for (k in seq_along(scenarios)) {
    z <- scenarios[[k]]
    file <- file.path(sim_dir, paste0(z$key, ".rds"))
    if (!resimulate && file.exists(file)) {
      rows[[k]] <- readRDS(file)
      next
    }
    hours <- as.numeric(difftime(Sys.time(), run_start, units = "hours"))
    if (hours >= simulation_hours) {
      message("    stopped before ", z$key, " after ", round(hours, 2),
              " hours; run the script again to continue")
      return(NULL)
    }
    message("    ", z$key, ", ",
            format(z$nsim, big.mark = ",", scientific = FALSE),
            " replications, started ", format(Sys.time(), "%H:%M"))
    elapsed <- system.time(row <- simulate_one(z))[["elapsed"]]
    row$seconds <- elapsed
    saveRDS(row, file)
    utils::write.table(
      data.frame(key = z$key, nsim = z$nsim, seconds = round(elapsed, 1),
                 finished = format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
      file.path(sim_dir, "simulation_log.csv"), sep = ",",
      append = file.exists(file.path(sim_dir, "simulation_log.csv")),
      col.names = !file.exists(file.path(sim_dir, "simulation_log.csv")),
      row.names = FALSE)
    rows[[k]] <- row
  }
  do.call(rbind, rows)
}
validation_table <- run_scenarios(simulation_scenarios, function(z) {
  arguments <- scenario_arguments(z)
  approximate <- call_with(adaptive2in1count, arguments)$results
  known <- call_with(adaptive2in1count_simulate,
                     c(arguments, list(method = "known", nsim = z$nsim,
                                       seed = simulation_seed)))
  estimated <- call_with(adaptive2in1count_simulate,
                         c(arguments, list(method = "estimated", nsim = z$nsim,
                                           seed = simulation_seed)))
  pick <- function(x, se = FALSE) {
    column <- if (false_part(z) == "large") "rejection_large" else "rejection"
    x[[if (se) paste0("se_", column) else column]]
  }
  data.frame(key = z$key, design = z$design, sizes = z$sizes,
             hypothesis = z$hypothesis, endpoint = z$endpoint,
             n1 = arguments$n1, n2 = arguments$n2, n3 = arguments$n3,
             cutpoint = validation_cutpoints,
             approximate = if (false_part(z) == "large") {
               approximate$rejection_large
             } else {
               approximate$rejection
             },
             known = pick(known), se_known = pick(known, TRUE),
             estimated = pick(estimated), se_estimated = pick(estimated, TRUE),
             nsim = z$nsim, usable_known = known$nsim,
             usable_estimated = estimated$nsim, stringsAsFactors = FALSE)
})
if (!is.null(validation_table)) {
  saveRDS(validation_table, file.path(data_dir, "validation_table.rds"))
}

## (8) The scenario of the chronic obstructive pulmonary disease design under
## the global null hypothesis with the small trial on the interim window,
## repeated with three further seeds and the dispersion held at its design
## value. The submitted version found the largest discrepancy of its simulation
## table in this scenario, and the repetition shows whether it recurs.
message("(8/10) the reference scenario repeated with further seeds")
rerun_seeds <- c(20261101, 20261102, 20261103)
rerun_scenarios <- lapply(rerun_seeds, function(s) {
  list(key = paste0("copd_reference_global_phase2_seed", s), design = "copd",
       sizes = "reference", hypothesis = "global", endpoint = "phase2",
       nsim = null_nsim, seed = s)
})
shared_rerun <- if (is.null(validation_table)) {
  NULL
} else {
  run_scenarios(rerun_scenarios, function(z) {
    known <- call_with(adaptive2in1count_simulate,
                       c(scenario_arguments(z),
                         list(method = "known", nsim = z$nsim, seed = z$seed)))
    data.frame(seed = z$seed, cutpoint = validation_cutpoints,
               known = known$rejection, nsim = known$nsim)
  })
}
if (!is.null(shared_rerun)) {
  saveRDS(shared_rerun, file.path(data_dir, "shared_rerun.rds"))
}
simulations_complete <- !is.null(validation_table) && !is.null(shared_rerun)

## (9) The tezepelumab development programme in severe asthma, evaluated as a
## single 2-in-1 trial. Every parameter is a design assumption taken from the
## two trials rather than a result of either of them. The protocols state the
## dispersion as the variance of the frailty, in the sense of Tang (2015) and
## Zhu and Lakkis (2014), so it enters here as its reciprocal. The interim
## analysis reads the endpoint on the enrolled patients before their year is
## complete and both final analyses read it at the year, so the small trial and
## the large trial share an endpoint and the interim does not.
message("(9/10) the tezepelumab design")
real_settings <- list(
  list(label = "Phase 3 assumptions", rate = 0.9, dispersion = 1 / 2.4,
       ratio = 0.5),
  list(label = "Phase 2 assumptions", rate = 0.7, dispersion = 1 / 0.7,
       ratio = 0.6))
real_n1 <- 138
real_n2 <- 138
real_n3 <- 530
real_dropout <- 0.1
real_alpha <- 0.025
real_power <- 0.9
# The interim analysis reads the endpoint before the final analysis does, so
# the interim window stays strictly below the year.
real_windows <- c(0.25, 0.5, 0.75)
real_targets <- seq(0.3, 0.95, by = 0.05)

real_arguments <- function(z, window1, dropout, n3, ratio = z$ratio) {
  list(rate1 = z$rate, rate2 = z$rate, dispersion1 = z$dispersion,
       dispersion2 = z$dispersion, shared = z$dispersion, n1 = real_n1,
       n2 = real_n2, n3 = n3, window1 = window1, window2 = 1,
       dropout = dropout, dropout_shape = "uniform", alpha = real_alpha,
       ratio1 = ratio, ratio2 = ratio, small_endpoint = "phase3",
       endpoints = "shared")
}

## (9a) Power against the cutpoint.
panel_real <- expand.grid(dropout = c(0, 0.1, 0.2), window1 = real_windows,
                          label = vapply(real_settings, function(z) z$label,
                                         character(1)),
                          stringsAsFactors = FALSE)
real_power_curve <- do.call(rbind, lapply(seq_len(nrow(panel_real)),
                                          function(i) {
  z <- real_settings[[match(panel_real$label[i],
                            vapply(real_settings, function(w) w$label,
                                   character(1)))]]
  arguments <- real_arguments(z, panel_real$window1[i], panel_real$dropout[i],
                              real_n3)
  fit <- do.call(adaptive2in1count, c(arguments, list(cutpoint = cutpoints)))
  data.frame(label = panel_real$label[i], dropout = panel_real$dropout[i],
             window1 = panel_real$window1[i], fit$results,
             stringsAsFactors = FALSE)
}))
saveRDS(real_power_curve, file.path(data_dir, "real_power_curve.rds"))

## (9b) Operating characteristics at calibrated cutpoints, with the ceiling the
## cutpoint places on the power and the size of the large trial the target power
## requires.
real_table <- do.call(rbind, lapply(real_settings, function(z) {
  arguments <- real_arguments(z, 0.5, real_dropout, real_n3)
  do.call(rbind, lapply(real_targets, function(target) {
    cutpoint <- do.call(adaptive2in1count_cutpoint,
                        c(arguments[setdiff(names(arguments), "alpha")],
                          list(target = target)))$cutpoint
    alternative <- do.call(adaptive2in1count,
                           c(arguments, list(cutpoint = cutpoint)))$results
    null <- do.call(adaptive2in1count,
                    c(real_arguments(z, 0.5, real_dropout, real_n3, ratio = 1),
                      list(cutpoint = cutpoint)))$results
    solved <- try(do.call(adaptive2in1count_size,
                          c(arguments[setdiff(names(arguments), "n3")],
                            list(cutpoint = cutpoint, target = real_power))),
                  silent = TRUE)
    data.frame(label = z$label, target = target, cutpoint = cutpoint,
               type1 = null$rejection, size_null = null$expected_size,
               power = alternative$rejection,
               power_small = alternative$rejection_small,
               # The closed form of the power of an arbitrarily large trial.
               ceiling = alternative$limit,
               required = if (inherits(solved, "try-error")) {
                 NA_real_
               } else {
                 sum(solved$n3)
               },
               size_alternative = alternative$expected_size,
               stringsAsFactors = FALSE)
  }))
}))
saveRDS(real_table, file.path(data_dir, "real_table.rds"))

## (10) Every number the main text quotes, written as plain text so that the
## manuscript can be checked against the evaluation that produced it rather
## than against a transcription of it.
message("(10/10) numbers quoted by the main text")
res_dir <- if (production) {
  file.path("inst", "scripts", "results")
} else {
  file.path("..", "trial_run", "scripts", "results")
}
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
report <- file.path(res_dir, "manuscript_numbers.txt")
con <- file(report, "w")
say <- function(...) writeLines(paste0(...), con)
fmt <- function(x, digits = 4) formatC(x, format = "f", digits = digits)

say("Numbers quoted by the main text")
say("Written by inst/scripts/data_generate.R on ", format(Sys.Date()),
    if (production) "" else
      paste0(", TRIAL RUN with ", trial_nsim, " replications per scenario"))
say("")

say("Section 3.1  Settings")
for (nm in names(designs)) {
  for (ep in c("phase2", "phase3")) {
    rho <- correlation_reference[correlation_reference$design == nm &
                                   correlation_reference$endpoint == ep, ]
    say("  ", nm, ", small trial on ", ep, ": rho_XY ",
        fmt(rho$interim_small, 3), ", rho_XZ ", fmt(rho$interim_large, 3))
  }
}
for (nm in names(designs)) {
  table_nm <- if (nm == "copd") operating_table else operating_ms
  for (ep in c("phase2", "phase3")) {
    row <- table_nm[table_nm$endpoint == ep &
                      abs(table_nm$target - 0.9) < 1e-8, ]
    say("  ", nm, ", small trial on ", ep, ", target expansion probability ",
        "0.90: cutpoint ", fmt(row$cutpoint, 3), ", power ", fmt(row$power),
        ", limit ", fmt(row$limit), ", type I error rate ", fmt(row$type1),
        ", E(N) under H1 ", fmt(row$size_alternative, 0), ", under H0 ",
        fmt(row$size_null, 0))
  }
}
say("")

say("Section 3.2  Type I error rate  (Figure 1)")
say("  curves evaluated                           ",
    nrow(unique(typeI_curve[c("design", "dropout", "endpoint",
                              "hypothesis")])))
say("  largest maximum type I error rate          ",
    fmt(max(typeI_curve$type1[typeI_curve$hypothesis == "global"])))
say("  largest maximum false rejection rate, partial null ",
    fmt(max(typeI_curve$type1[typeI_curve$hypothesis == "partial"])))
# The largest maxima print as 0.0250 at four decimals, so the points above
# the level are counted on the unrounded values.
for (h in c("global", "partial")) {
  rates <- typeI_curve$type1[typeI_curve$hypothesis == h]
  say("  points above the level of ", alpha, ", ", h, " null ",
      sum(rates > alpha), " of ", length(rates))
}
for (nm in names(designs)) {
  for (h in unique(typeI_curve$hypothesis[typeI_curve$design == nm])) {
    for (ep in c("phase2", "phase3")) {
      block <- typeI_curve[typeI_curve$design == nm &
                             typeI_curve$hypothesis == h &
                             typeI_curve$endpoint == ep, ]
      low <- block[which.min(block$type1), ]
      say("  ", nm, ", ", h, " null, small trial on ", ep, ": smallest ",
          fmt(low$type1), " at C = ", fmt(low$cutpoint, 2), " (dropout ",
          low$dropout, "), largest ", fmt(max(block$type1)))
    }
  }
}
key <- interaction(typeI_curve$design, typeI_curve$hypothesis,
                   typeI_curve$endpoint, round(typeI_curve$cutpoint, 3),
                   drop = TRUE)
relative <- vapply(split(typeI_curve$type1, key), function(v) {
  if (length(v) < 2) NA_real_ else (max(v) - min(v)) / min(v)
}, numeric(1))
say("  relative change of the maximum across dropout, median     ",
    fmt(median(relative, na.rm = TRUE)))
say("  relative change of the maximum across dropout, largest    ",
    fmt(max(relative, na.rm = TRUE)))
# The same relative change at a single combination of nuisance parameters,
# which is the type I error rate of a design whose parameters are known.
key_all <- interaction(typeI_all$design, typeI_all$hypothesis,
                       typeI_all$endpoint, typeI_all$rate1, typeI_all$rate2,
                       typeI_all$dispersion2, round(typeI_all$cutpoint, 3),
                       drop = TRUE)
relative_all <- vapply(split(typeI_all$type1, key_all), function(v) {
  if (length(v) < 2) NA_real_ else (max(v) - min(v)) / min(v)
}, numeric(1))
top_rows <- typeI_all[key_all == names(which.max(relative_all)), ]
top_rows <- top_rows[order(top_rows$dropout), ]
say("  relative change across dropout at a single combination of nuisance ",
    "parameters, combinations ", sum(!is.na(relative_all)))
say("  relative change across dropout at a single combination, median  ",
    fmt(median(relative_all, na.rm = TRUE)))
say("  relative change across dropout at a single combination, largest ",
    fmt(max(relative_all, na.rm = TRUE)))
say("    at ", top_rows$design[1], ", ", top_rows$hypothesis[1],
    " null, small trial on ", top_rows$endpoint[1], ", rates ",
    top_rows$rate1[1], " and ", top_rows$rate2[1], ", dispersion2 ",
    top_rows$dispersion2[1], ", C = ", fmt(top_rows$cutpoint[1], 2), ": ",
    paste(fmt(top_rows$type1, 5), collapse = " "), " at dropout ",
    paste(top_rows$dropout, collapse = " "))
say("  largest type I error rate at a single combination ",
    fmt(max(typeI_all$type1)))
say("")

say("Section 3.3  Power and the cutpoint  (Figure 2, Table 1)")
# Statements about the shape of a power curve are checked on a grid of
# cutpoints fifty times finer than the one the figures are drawn from, so that
# a dip or a fall between two points of a figure is not missed. A step down
# smaller than fall_tolerance is taken as numerical noise of integrate().
fine_cutpoints <- seq(0.4, 2, by = 0.001)
fall_tolerance <- 1e-12
# The stretch of cutpoints over which a curve falls: its first and last
# cutpoints, the number of separate runs and the total fall, or NULL when the
# curve never falls.
fall_of <- function(cutpoint, value) {
  o <- order(cutpoint)
  cutpoint <- cutpoint[o]
  value <- value[o]
  step <- diff(value)
  down <- which(step < -fall_tolerance)
  if (length(down) == 0L) {
    return(NULL)
  }
  data.frame(from = cutpoint[min(down)], to = cutpoint[max(down) + 1L],
             runs = sum(diff(down) > 1) + 1L, fall = -sum(step[down]))
}
no_falls <- data.frame(from = numeric(0), to = numeric(0), runs = integer(0),
                       fall = numeric(0))
say_falls <- function(falls, label) {
  for (i in seq_len(nrow(falls))) {
    say("  fall on a cutpoint step of 0.001: ", label(falls[i, ]), " from C = ",
        fmt(falls$from[i], 3), " to ", fmt(falls$to[i], 3), " in ",
        falls$runs[i], " run(s), fall ",
        formatC(falls$fall[i], format = "e", digits = 2))
  }
}
fig2_fine <- lapply(seq_len(nrow(panel2)), function(i) {
  call_with(adaptive2in1count_power,
            with_design(ms, cutpoint = fine_cutpoints,
                        ratio1 = panel2$ratio1[i], ratio2 = panel2$ratio2[i],
                        dropout = panel2$dropout[i]))$results
})
for (i in seq_len(nrow(panel2))) {
  block <- fig2_fine[[i]]
  block <- block[order(block$cutpoint), ]
  trough <- which.min(block$power)
  if (block$power[1] - block$power[trough] > 1e-4) {
    say("  dip: ratio1 ", panel2$ratio1[i], " ratio2 ", panel2$ratio2[i],
        " dropout ", panel2$dropout[i],
        "  from ", fmt(block$power[1], 3), " at C = ",
        fmt(block$cutpoint[1], 2), " to ", fmt(block$power[trough], 3),
        " at C = ", fmt(block$cutpoint[trough], 3), ", ",
        fmt(block$power[nrow(block)], 3), " at C = ",
        fmt(block$cutpoint[nrow(block)], 2),
        ", largest power ", fmt(max(block$power), 3))
  }
}
fig2_falls <- do.call(rbind, lapply(seq_len(nrow(panel2)), function(i) {
  f <- fall_of(fig2_fine[[i]]$cutpoint, fig2_fine[[i]]$power)
  if (is.null(f)) NULL else data.frame(panel2[i, ], f)
}))
if (is.null(fig2_falls)) {
  fig2_falls <- data.frame(panel2[0, ], no_falls)
}
say_falls(fig2_falls, function(z) {
  paste0("ratio1 ", z$ratio1, " ratio2 ", z$ratio2, " dropout ", z$dropout)
})
# The upper row of Figure 2, which the text describes as rising.
upper_row <- abs(panel2$ratio2 - 0.7) < 1e-9
upper_falls <- fig2_falls[abs(fig2_falls$ratio2 - 0.7) < 1e-9, ]
say("  upper row of Figure 2 (ratio2 0.7), cutpoint step 0.001: curves that ",
    "fall ", nrow(upper_falls), " of ", sum(upper_row),
    if (nrow(upper_falls) > 0L) {
      paste0(", ratio1 ", paste(sort(unique(upper_falls$ratio1)),
                                collapse = " "),
             ", falls start at C = ",
             paste(fmt(sort(unique(upper_falls$from)), 3), collapse = " "),
             " and end by C = ", fmt(max(upper_falls$to), 3),
             ", largest fall ",
             formatC(max(upper_falls$fall), format = "e", digits = 2))
    } else {
      ""
    })
# The chronic obstructive pulmonary disease design, whose power the text
# describes as rising in the cutpoint for every effect and dropout proportion.
copd_rising <- expand.grid(ratio = c(0.65, 0.7, 0.75, 0.8),
                           dropout = c(0, 0.3, 0.5),
                           endpoint = c("phase2", "phase3"),
                           stringsAsFactors = FALSE)
copd_falls <- do.call(rbind, lapply(seq_len(nrow(copd_rising)), function(i) {
  fit <- call_with(adaptive2in1count,
                   with_design(copd, cutpoint = fine_cutpoints,
                               ratio1 = copd_rising$ratio[i],
                               ratio2 = copd_rising$ratio[i],
                               dropout = copd_rising$dropout[i],
                               small_endpoint = copd_rising$endpoint[i]))$results
  f <- fall_of(fit$cutpoint, fit$rejection)
  if (is.null(f)) NULL else data.frame(copd_rising[i, ], f)
}))
say("  chronic obstructive pulmonary disease design, rate ratios ",
    paste(unique(copd_rising$ratio), collapse = " "), ", dropout ",
    paste(unique(copd_rising$dropout), collapse = " "), ", both ",
    "configurations, cutpoint step 0.001: curves that fall ",
    if (is.null(copd_falls)) 0L else nrow(copd_falls), " of ",
    nrow(copd_rising),
    if (is.null(copd_falls)) "" else
      paste0(", largest fall ",
             formatC(max(copd_falls$fall), format = "e", digits = 2)))
table1 <- operating_table[operating_table$endpoint == "phase2", ]
say("  Table 1, type I error rate over the calibrated cutpoints, smallest ",
    fmt(min(table1$type1)), " largest ", fmt(max(table1$type1)))
say("  Table 1, contribution of the small trial, largest    ",
    fmt(max(table1$power_small), 3), " smallest ",
    fmt(min(table1$power_small), 3))
for (tg in c(0.8, 0.9)) {
  row <- table1[which.min(abs(table1$target - tg)), ]
  say("  Table 1, target ", fmt(tg, 2), ": cutpoint ", fmt(row$cutpoint, 3),
      ", power ", fmt(row$power, 3), ", E(N) under H1 ",
      fmt(row$size_alternative, 0), ", E(N) under H0 ", fmt(row$size_null, 0))
}
say("  Table 1, largest limit among targets of 0.80 or less ",
    fmt(max(table1$limit[table1$target <= 0.8]), 4))
attained <- table1[!is.na(table1$required), ]
for (i in seq_len(nrow(attained))) {
  say("  Table 1, target ", fmt(attained$target[i], 2),
      ": patients in the large trial for a power of ", fmt(target_power, 2),
      " ", format(attained$required[i], big.mark = ",", scientific = FALSE))
}
# The configuration that Table 1 does not show, at the same targets.
other <- operating_table[operating_table$endpoint == "phase3", ]
say("  small trial on phase3, largest gap in power from Table 1 over the ",
    "targets ", fmt(max(abs(other$power - table1$power))), ", in type I error ",
    "rate ", fmt(max(abs(other$type1 - table1$type1))))
for (ep in c("phase2", "phase3")) {
  row <- partial_table[partial_table$endpoint == ep &
                         abs(partial_table$target - 0.9) < 1e-8, ]
  say("  multiple sclerosis, partial null, lesion ratio ",
      ms_alternative$ratio1, " and relapse ratio 1, at the cutpoint ",
      fmt(row$cutpoint, 3), " of target 0.90: false rejection with the small ",
      "trial on ", ep, " ", fmt(row$false_rejection))
}
say("")

say("Section 3.4  The two sources of correlation  (Figure 3)")
for (w in unique(correlation_endpoint$window1)) {
  block <- correlation_endpoint[correlation_endpoint$window1 == w, ]
  none <- block[block$shared == 0, ]
  say("  window1 ", w, ": correlation with no shared frailty rises from ",
      fmt(min(none$correlation), 3), " to ", fmt(max(none$correlation), 3))
  top <- block[block$shared == max(block$shared), ]
  say("            with the largest shared frailty, from ",
      fmt(top$correlation[order(top$dropout)][1], 3), " to ",
      fmt(top$correlation[order(top$dropout)][nrow(top)], 3))
  say("            statistics with no shared frailty, largest absolute value ",
      fmt(max(abs(none$statistic)), 3))
  for (sh in sort(unique(block$shared[block$shared > 0]))) {
    part <- block[abs(block$shared - sh) < 1e-8, ]
    part <- part[order(part$dropout), ]
    say("            statistics with a shared frailty of ", fmt(sh, 3),
        ", from ", fmt(part$statistic[1], 3), " to ",
        fmt(part$statistic[nrow(part)], 3), "; counts from ",
        fmt(part$correlation[1], 3), " to ",
        fmt(part$correlation[nrow(part)], 3))
  }
}
excess <- correlation_endpoint$statistic - correlation_endpoint$correlation
say("  rho_0 against the correlation of the counts over Figure 3: largest ",
    "excess of rho_0 ", formatC(max(excess), format = "e", digits = 1),
    ", points with rho_0 above at four decimals ",
    sum(round(correlation_endpoint$statistic, 4) >
          round(correlation_endpoint$correlation, 4)),
    " of ", nrow(correlation_endpoint),
    ", largest excess of the counts ", fmt(max(-excess), 3))
say("  rho_0 against the correlation of the counts along the curves of ",
    "Figure 3, dropout step ", fine_step, ": curves with rho_0 above ",
    if (is.null(fine_reversals)) 0L else nrow(fine_reversals), " of ",
    nlevels(fine_key))
for (i in seq_len(if (is.null(fine_reversals)) 0L else nrow(fine_reversals))) {
  r <- fine_reversals[i, ]
  say("    shared ", fmt(r$shared, 3), ", window1 ",
      r$window1, ": above from dropout ", fmt(r$first), " to ", fmt(r$last),
      " on the grid in ", r$runs, " run(s), up to ", fmt(r$upper),
      " by root finding, largest excess ",
      formatC(r$largest, format = "e", digits = 1))
}
say("  ordering example, rates 5, dispersions 0.7 and 0.8, shared 0.7, ",
    "window1 0.25, exponential dropout 0.4: counts ",
    fmt(ordering_counts, 3), ", rho_0 ", fmt(ordering_statistic, 3))
say("")

say("Section 3.5  Type I error rate by simulation  (Table 2)")
if (!simulations_complete) {
  say("  the simulations are not finished; run the script again to continue")
} else {
  gap_known <- abs(validation_table$known - validation_table$approximate) /
    validation_table$se_known
  gap_estimated <- abs(validation_table$estimated -
                         validation_table$approximate) /
    validation_table$se_estimated
  say("  cells                                      ", nrow(validation_table))
  say("  replications per scenario                  ",
      format(unique(validation_table$nsim), big.mark = ",",
             scientific = FALSE),
      ", usable at least ",
      format(min(validation_table$usable_known,
                 validation_table$usable_estimated), big.mark = ",",
             scientific = FALSE))
  say("  largest gap in standard errors, dispersion known     ",
      fmt(max(gap_known), 2), " in ",
      validation_table$key[which.max(gap_known)], " at C = ",
      fmt(validation_table$cutpoint[which.max(gap_known)], 1))
  say("  largest gap in standard errors, dispersion estimated ",
      fmt(max(gap_estimated), 2), " in ",
      validation_table$key[which.max(gap_estimated)], " at C = ",
      fmt(validation_table$cutpoint[which.max(gap_estimated)], 1))
  say("  largest absolute gap, dispersion known ",
      fmt(max(abs(validation_table$known - validation_table$approximate))),
      ", estimated ",
      fmt(max(abs(validation_table$estimated - validation_table$approximate))))
  say("  largest simulated rate, dispersion known ",
      fmt(max(validation_table$known)), ", estimated ",
      fmt(max(validation_table$estimated)))
  say("  cells above 0.025 by more than two standard errors, dispersion ",
      "known ", sum(validation_table$known - 2 * validation_table$se_known >
                      alpha),
      ", estimated ",
      sum(validation_table$estimated - 2 * validation_table$se_estimated >
            alpha))
  say("  cells in which estimating the dispersion raises the rate ",
      sum(validation_table$estimated > validation_table$known), " of ",
      nrow(validation_table))
  for (sz in c("reference", "small")) {
    block <- validation_table[validation_table$sizes == sz, ]
    say("  ", sz, " sizes, change from estimating the dispersion, smallest ",
        fmt(min(block$estimated - block$known)), " largest ",
        fmt(max(block$estimated - block$known)))
  }
  rerun_pooled <- vapply(validation_cutpoints, function(cc) {
    part <- shared_rerun[abs(shared_rerun$cutpoint - cc) < 1e-8, ]
    sum(part$known * part$nsim) / sum(part$nsim)
  }, numeric(1))
  rerun_total <- sum(shared_rerun$nsim[abs(shared_rerun$cutpoint -
                                             validation_cutpoints[1]) < 1e-8])
  rerun_closed <- validation_table$approximate[
    validation_table$key == "copd_reference_global_phase2"]
  say("  copd_reference_global_phase2, ", length(rerun_seeds),
      " further seeds and ",
      format(rerun_total, big.mark = ",", scientific = FALSE),
      " replications, dispersion known: ",
      paste(fmt(rerun_pooled), collapse = " "), "; closed form ",
      paste(fmt(rerun_closed), collapse = " "))
  say("  same re-run, binomial standard error, dispersion known: ",
      paste(fmt(sqrt(rerun_pooled * (1 - rerun_pooled) / rerun_total)),
            collapse = " "))
}
say("")

say("Section 4  The tezepelumab design  (Figure 4, Table 3)")
for (lab in unique(real_table$label)) {
  block <- real_table[real_table$label == lab, ]
  say("  ", lab)
  say("    power with the smallest target          ",
      fmt(block$power[which.min(block$target)], 3))
  # Power of the small trial on its own, which the text compares with the
  # power of the design.
  setting <- real_settings[[match(lab, vapply(real_settings,
                                              function(w) w$label,
                                              character(1)))]]
  design <- real_arguments(setting, 0.5, real_dropout, real_n3)
  parts <- do.call(design_components, design[names(design) != "alpha"])
  small_alone <- pnorm(-qnorm(1 - real_alpha) -
                         parts$mean[["small"]] /
                         sqrt(parts$variance[["small"]]))
  say("    power of the small trial alone          ", fmt(small_alone, 3))
  say("    type I error rate, smallest and largest ",
      fmt(min(block$type1)), " ", fmt(max(block$type1)))
  say("    largest target with no attainable size  ",
      fmt(max(block$target[is.na(block$required)]), 2))
  say("    expected sample size, smallest and largest target ",
      fmt(block$size_alternative[which.min(block$target)], 0), " ",
      fmt(block$size_alternative[which.max(block$target)], 0))
  reached <- block[!is.na(block$required), ]
  for (i in seq_len(nrow(reached))) {
    say("    target ", fmt(reached$target[i], 2), ": power ",
        fmt(reached$power[i], 3), ", patients in the large trial for a power ",
        "of ", fmt(real_power, 2), " ", format(reached$required[i],
                                               big.mark = ",",
                                               scientific = FALSE),
        ", E(N) ", fmt(reached$size_alternative[i], 0))
  }
}
say("")
# Information about the log rate ratio per pair of patients, one per group.
pair_information <- function(z, dropout) {
  shape <- if (dropout > 0) "uniform" else "complete"
  1 / sum(1 / vapply(c(z$rate * z$ratio, z$rate), function(r) {
    information_factor(r, z$dispersion, 1, 1, dropout, shape)
  }, numeric(1)))
}
for (z in real_settings) {
  for (dd in c(0.1, 0.2)) {
    say("  ", z$label, ": information lost to a uniform dropout proportion ",
        "of ", dd, " ", fmt(1 - pair_information(z, dd) /
                              pair_information(z, 0), 3))
  }
}
say("")
# Figure 4 on the fine grid of cutpoints of Section 3.3, for the statement that
# its curves rise with the cutpoint.
fig5_falls <- do.call(rbind, lapply(seq_len(nrow(panel_real)), function(i) {
  z <- real_settings[[match(panel_real$label[i],
                            vapply(real_settings, function(w) w$label,
                                   character(1)))]]
  fit <- do.call(adaptive2in1count,
                 c(real_arguments(z, panel_real$window1[i],
                                  panel_real$dropout[i], real_n3),
                   list(cutpoint = fine_cutpoints)))$results
  f <- fall_of(fit$cutpoint, fit$rejection)
  if (is.null(f)) NULL else data.frame(panel_real[i, ], f)
}))
if (is.null(fig5_falls)) {
  fig5_falls <- data.frame(panel_real[0, ], no_falls)
}
say_falls(fig5_falls, function(z) {
  paste0(z$label, ", dropout ", z$dropout, ", window1 ", z$window1)
})
say("  Figure 4, cutpoint step 0.001: curves that fall ", nrow(fig5_falls),
    " of ", nrow(panel_real),
    if (nrow(fig5_falls) > 0L) {
      paste0(", window1 ", paste(sort(unique(fig5_falls$window1)),
                                 collapse = " "),
             ", falls start at C = ",
             paste(fmt(sort(unique(fig5_falls$from)), 3), collapse = " "),
             " and end by C = ", fmt(max(fig5_falls$to), 3),
             ", largest fall ",
             formatC(max(fig5_falls$fall), format = "e", digits = 2))
    } else {
      ""
    })
say("")
say("  cutpoint at which the power crosses ", fmt(real_power, 2))
for (lab in unique(real_power_curve$label)) {
  setting <- real_settings[[match(lab, vapply(real_settings,
                                              function(w) w$label,
                                              character(1)))]]
  for (dd in unique(real_power_curve$dropout)) {
    crossing <- vapply(sort(unique(real_power_curve$window1)), function(w) {
      block <- real_power_curve[real_power_curve$label == lab &
                                  real_power_curve$dropout == dd &
                                  real_power_curve$window1 == w, ]
      block <- block[order(block$cutpoint), ]
      above <- which(block$rejection >= real_power)[1]
      if (is.na(above) || above == 1) {
        return(NA_real_)
      }
      # The grid brackets the crossing, and the closed form locates it.
      gap <- function(cutpoint) {
        do.call(adaptive2in1count,
                c(real_arguments(setting, w, dd, real_n3),
                  list(cutpoint = cutpoint)))$results$rejection - real_power
      }
      stats::uniroot(gap, block$cutpoint[c(above - 1L, above)],
                     tol = 1e-10)$root
    }, numeric(1))
    say("    ", lab, ", dropout ", dd, ": ",
        paste(fmt(crossing, 3), collapse = " "), " for window1 ",
        paste(sort(unique(real_power_curve$window1)), collapse = " "))
  }
}
close(con)
message("numbers quoted by the main text written to ", report)

if (simulations_complete) {
  message("data generation complete")
} else {
  message("data generation stopped before the end of the simulations; ",
          "run the script again to continue")
}
