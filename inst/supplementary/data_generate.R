# Generates the operating characteristics shown by the figures and tables of the
# Supporting Information. Run from the package root. Results are written as .rds
# files to inst/supplementary/data. The exhibits of the main text are produced
# by the pair of scripts in inst/scripts.

library(adaptive2in1count)

# A trial run checks the whole pipeline in a few minutes, as in
# inst/scripts/data_generate.R, whose header explains the option below.
production <- isTRUE(getOption("adaptive2in1count.production", FALSE))
trial_nsim <- 100
data_dir <- if (production) {
  file.path("inst", "supplementary", "data")
} else {
  file.path("..", "trial_run", "supplementary", "data")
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

# The two reference designs of the main text; inst/scripts/data_generate.R
# gives the sources of their parameters.
copd <- list(rate1 = 1.3, rate2 = 1.3, dispersion1 = 0.8, dispersion2 = 0.8,
             shared = 0.8, n1 = 80, n2 = 120, n3 = 750, window1 = 0.5,
             window2 = window2, dropout = 0.3, dropout_shape = "exponential",
             alpha = alpha, ratio1 = 1, ratio2 = 1, small_endpoint = "phase2",
             endpoints = "shared")
copd_alternative <- list(ratio1 = 0.75, ratio2 = 0.75)
ms <- list(rate1 = 10, rate2 = 0.6, dispersion1 = 1 / 3, dispersion2 = 1,
           shared = 0.2, n1 = 50, n2 = 100, n3 = 800, window1 = 0.5,
           window2 = window2, dropout = 0.2, dropout_shape = "exponential",
           alpha = alpha, ratio1 = 1, ratio2 = 1, small_endpoint = "phase2",
           endpoints = "distinct")
ms_alternative <- list(ratio1 = 0.5, ratio2 = 0.7)
designs <- list(copd = copd, ms = ms)
alternatives <- list(copd = copd_alternative, ms = ms_alternative)

# A design with some of its entries replaced. The follow-up period follows the
# dropout proportion.
with_design <- function(design, ...) {
  out <- utils::modifyList(design, list(...))
  out$dropout_shape <- shape_for(out$dropout)
  out
}

# Calls a function of the package with the entries of a design that it takes.
call_with <- function(fun, arguments) {
  do.call(fun, arguments[intersect(names(arguments), names(formals(fun)))])
}

# Step 4 simulates trials under the alternatives and takes about an hour. Its
# scenarios are saved one by one and read back, as in step 7 of
# inst/scripts/data_generate.R.
rerun_simulations <- FALSE
simulation_hours <- getOption("adaptive2in1count.simulation_hours", Inf)
run_start <- Sys.time()

## (1) Required size of the large trial and expected sample size against the
## dropout proportion, for the chronic obstructive pulmonary disease design.
## The cutpoint is recalibrated at each point to an expansion probability of
## 0.90 under the alternative.
message("(1/5) required size against the dropout proportion")
dropout_grid <- seq(0, 0.5, by = 0.05)
panel3 <- expand.grid(dropout = dropout_grid, ratio = c(0.7, 0.75, 0.8),
                      endpoint = c("phase2", "phase3"),
                      stringsAsFactors = FALSE)
size_curve <- do.call(rbind, lapply(seq_len(nrow(panel3)), function(i) {
  arguments <- with_design(copd, dropout = panel3$dropout[i],
                           ratio1 = panel3$ratio[i], ratio2 = panel3$ratio[i],
                           small_endpoint = panel3$endpoint[i])
  cutpoint <- call_with(adaptive2in1count_cutpoint,
                        c(arguments, list(target = 0.9)))$cutpoint
  solved <- try(call_with(adaptive2in1count_size,
                          c(arguments, list(cutpoint = cutpoint,
                                            target = target_power))),
                silent = TRUE)
  if (inherits(solved, "try-error")) {
    return(data.frame(dropout = panel3$dropout[i], ratio = panel3$ratio[i],
                      endpoint = panel3$endpoint[i], cutpoint = cutpoint,
                      required = NA_real_, expected_size = NA_real_,
                      power = NA_real_, stringsAsFactors = FALSE))
  }
  data.frame(dropout = panel3$dropout[i], ratio = panel3$ratio[i],
             endpoint = panel3$endpoint[i], cutpoint = cutpoint,
             required = sum(solved$n3), expected_size = solved$expected_size,
             power = solved$power, stringsAsFactors = FALSE)
}))
saveRDS(size_curve, file.path(data_dir, "size_curve.rds"))

## (2) Correlation of the interim statistic with the two final statistics
## against the size of the large trial, for both reference designs and both
## configurations.
message("(2/5) correlation between the interim and the final statistics")
panel5 <- expand.grid(design = c("copd", "ms"), n3 = seq(100, 900, by = 20),
                      dropout = c(0, 0.2, 0.4), stringsAsFactors = FALSE)
panel5 <- panel5[panel5$n3 >= vapply(panel5$design, function(nm) {
  designs[[nm]]$n2
}, numeric(1)), ]
correlation_statistic <- do.call(rbind, lapply(seq_len(nrow(panel5)), function(i) {
  arguments <- with_design(designs[[panel5$design[i]]], n3 = panel5$n3[i],
                           dropout = panel5$dropout[i])
  rho_a <- call_with(adaptive2in1count_correlation,
                     utils::modifyList(arguments,
                                       list(small_endpoint = "phase2")))
  rho_b <- call_with(adaptive2in1count_correlation,
                     utils::modifyList(arguments,
                                       list(small_endpoint = "phase3")))
  data.frame(design = panel5$design[i], n3 = panel5$n3[i],
             dropout = panel5$dropout[i], small_a = rho_a$interim_small,
             small_b = rho_b$interim_small, large = rho_a$interim_large,
             stringsAsFactors = FALSE)
}))
saveRDS(correlation_statistic, file.path(data_dir, "correlation_statistic.rds"))

## (3) Discrepancy between the closed-form correlations of the three
## statistics and the correlations of statistics computed from generated
## patients. The generator repeats the model rather than calling the closed
## forms, so the measured discrepancy is an independent check. Each statistic is
## the log rate ratio of the negative binomial model with an offset for the
## exposure and the dispersion held at its design value, which is the analysis
## that the closed forms describe. The small trial statistic is computed on
## both endpoints, which gives both configurations from the same patients.
message("(3/5) measured discrepancy of the closed-form correlations")
set.seed(20260808)
# Fifteen thousand replications leave a Monte Carlo error of at most about
# 0.008 on each sample correlation. The interim analysis and the small trial
# have the sizes of the reference designs, so that the error of the normal
# approximation at a smaller number of patients does not enter the check.
replications <- if (production) 15000 else 300
check_n3 <- 300
draw_follow_up_check <- function(size, dropout, shape) {
  if (shape == "complete" || dropout == 0) {
    return(rep(window2, size))
  }
  if (shape == "uniform") {
    early <- stats::runif(size) < dropout
    return(ifelse(early, stats::runif(size, 0, window2), window2))
  }
  pmin(stats::rexp(size, rate = -log(1 - dropout) / window2), window2)
}
draw_check <- function(design, size, w1, dropout, shape) {
  follow_up <- draw_follow_up_check(size, dropout, shape)
  exposure1 <- pmin(follow_up, w1)
  if (design$endpoints == "shared") {
    frailty <- stats::rgamma(size, shape = design$dispersion2,
                             rate = design$dispersion2)
    count1 <- stats::rpois(size, design$rate2 * exposure1 * frailty)
    count2 <- count1 + stats::rpois(size, design$rate2 *
                                      (follow_up - exposure1) * frailty)
  } else {
    base <- stats::rgamma(size, shape = design$shared, rate = 1)
    count1 <- stats::rpois(size, design$rate1 * exposure1 *
                             (base + stats::rgamma(size,
                                                   shape = design$dispersion1 -
                                                     design$shared,
                                                   rate = 1)) /
                             design$dispersion1)
    count2 <- stats::rpois(size, design$rate2 * follow_up *
                             (base + stats::rgamma(size,
                                                   shape = design$dispersion2 -
                                                     design$shared,
                                                   rate = 1)) /
                             design$dispersion2)
  }
  list(count1 = count1, count2 = count2, exposure1 = exposure1,
       exposure2 = follow_up)
}
check_settings <- expand.grid(design = c("ms", "copd"),
                              dropout = c(0, 0.4), window1 = c(0.5, 1),
                              stringsAsFactors = FALSE)
correlation_check <- do.call(rbind, lapply(seq_len(nrow(check_settings)),
                                           function(i) {
  z <- check_settings[i, ]
  design <- designs[[z$design]]
  sizes <- c(design$n1, design$n2, check_n3)
  shape <- shape_for(z$dropout)
  groups <- lapply(seq_len(2), function(g) {
    patients <- draw_check(design, replications * sizes[3], z$window1,
                           z$dropout, shape)
    lapply(patients, function(x) matrix(x, nrow = replications))
  })
  contrast <- function(size, endpoint) {
    count <- paste0("count", endpoint)
    exposure <- paste0("exposure", endpoint)
    piece <- function(g, field) {
      groups[[g]][[field]][, seq_len(size), drop = FALSE]
    }
    dispersion <- c(design$dispersion1, design$dispersion2)[endpoint]
    negative_binomial_contrast(piece(1L, count), piece(1L, exposure),
                               piece(2L, count), piece(2L, exposure),
                               dispersion = dispersion)$estimate
  }
  # Columns: the interim statistic, the small trial on the Phase 2 endpoint
  # (configuration A), the small trial on the Phase 3 endpoint (configuration
  # B) and the large trial.
  statistic <- cbind(contrast(sizes[1], 1L), contrast(sizes[2], 1L),
                     contrast(sizes[2], 2L), contrast(sizes[3], 2L))
  usable <- apply(is.finite(statistic), 1, all)
  observed <- stats::cor(statistic[usable, ])
  closed <- function(ep) {
    call_with(design_components,
              with_design(design, n1 = sizes[1], n2 = sizes[2], n3 = sizes[3],
                          window1 = z$window1, dropout = z$dropout,
                          small_endpoint = ep))$correlation
  }
  expected_a <- closed("phase2")
  expected_b <- closed("phase3")
  expected <- c(small_a = expected_a[["interim_small"]],
                small_b = expected_b[["interim_small"]],
                large = expected_a[["interim_large"]])
  simulated <- c(small_a = observed[1, 2], small_b = observed[1, 3],
                 large = observed[1, 4])
  # Monte Carlo standard error of a sample correlation.
  error <- (1 - expected^2) / sqrt(sum(usable))
  standardized <- (simulated - expected) / error
  data.frame(design = z$design, structure = design$endpoints,
             dropout = z$dropout, window1 = z$window1, planned = replications,
             replications = sum(usable), rate1 = design$rate1,
             rate2 = design$rate2, dispersion1 = design$dispersion1,
             dispersion2 = design$dispersion2, shared = design$shared,
             n1 = sizes[1], n2 = sizes[2], n3 = sizes[3],
             observed_small_a = simulated[["small_a"]],
             observed_small_b = simulated[["small_b"]],
             observed_large = simulated[["large"]],
             closed_small_a = expected[["small_a"]],
             closed_small_b = expected[["small_b"]],
             closed_large = expected[["large"]],
             discrepancy = max(abs(simulated - expected)),
             largest_z = max(abs(standardized)),
             stringsAsFactors = FALSE)
}))
saveRDS(correlation_check, file.path(data_dir, "correlation_check.rds"))

## (4) The power under the design alternatives by simulation, with the
## dispersion held at its design value and estimated from the data.
message("(4/5) power by simulation")
validation_cutpoints <- c(0.8, 1.2, 1.6)
alternative_nsim <- if (production) 10000 else trial_nsim
simulation_seed <- 20260806
small_sizes <- list(copd = c(30, 45, 200), ms = c(25, 50, 200))
power_scenarios <- list()
for (sizes in c("reference", "small")) {
  for (nm in c("copd", "ms")) {
    for (ep in c("phase2", "phase3")) {
      power_scenarios[[length(power_scenarios) + 1L]] <- list(
        key = paste(nm, sizes, "alternative", ep, sep = "_"), design = nm,
        sizes = sizes, endpoint = ep, nsim = alternative_nsim)
    }
  }
}
sim_dir <- file.path(data_dir, "simulation")
dir.create(sim_dir, recursive = TRUE, showWarnings = FALSE)
resimulate <- rerun_simulations || !production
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
power_table <- run_scenarios(power_scenarios, function(z) {
  design <- designs[[z$design]]
  sizes <- if (z$sizes == "small") {
    small_sizes[[z$design]]
  } else {
    c(design$n1, design$n2, design$n3)
  }
  arguments <- utils::modifyList(
    with_design(design, n1 = sizes[1], n2 = sizes[2], n3 = sizes[3],
                small_endpoint = z$endpoint, cutpoint = validation_cutpoints),
    alternatives[[z$design]])
  approximate <- call_with(adaptive2in1count, arguments)$results
  known <- call_with(adaptive2in1count_simulate,
                     c(arguments, list(method = "known", nsim = z$nsim,
                                       seed = simulation_seed)))
  estimated <- call_with(adaptive2in1count_simulate,
                         c(arguments, list(method = "estimated", nsim = z$nsim,
                                           seed = simulation_seed)))
  data.frame(key = z$key, design = z$design, sizes = z$sizes,
             endpoint = z$endpoint, n1 = sizes[1], n2 = sizes[2],
             n3 = sizes[3], cutpoint = validation_cutpoints,
             approximate = approximate$rejection, known = known$rejection,
             se_known = known$se_rejection, estimated = estimated$rejection,
             se_estimated = estimated$se_rejection, nsim = z$nsim,
             usable_known = known$nsim, usable_estimated = estimated$nsim,
             stringsAsFactors = FALSE)
})
if (!is.null(power_table)) {
  saveRDS(power_table, file.path(data_dir, "power_table.rds"))
}

## (5) Every number the Supporting Information quotes, written as plain text so
## that the document can be checked against the evaluation that produced it.
message("(5/5) numbers quoted by the Supporting Information")
res_dir <- if (production) {
  file.path("inst", "supplementary", "results")
} else {
  file.path("..", "trial_run", "supplementary", "results")
}
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
report <- file.path(res_dir, "supplementary_numbers.txt")
con <- file(report, "w")
say <- function(...) writeLines(paste0(...), con)
fmt <- function(x, digits = 4) formatC(x, format = "f", digits = digits)

say("Numbers quoted by the Supporting Information")
say("Written by inst/supplementary/data_generate.R on ", format(Sys.Date()),
    if (production) "" else
      paste0(", TRIAL RUN with ", trial_nsim, " replications per scenario"))
say("")

say("Figure S1  Required size against the dropout proportion")
for (ep in unique(size_curve$endpoint)) {
  for (r in unique(size_curve$ratio)) {
    block <- size_curve[size_curve$endpoint == ep & size_curve$ratio == r, ]
    block <- block[order(block$dropout), ]
    # The dropout grid is built by seq(), so a value is matched by distance
    # rather than by equality.
    at <- function(value) which.min(abs(block$dropout - value))
    base <- block$required[at(0)]
    say("  small trial on ", ep, ", ratio ", r, ": large trial from ",
        format(base, big.mark = ",", scientific = FALSE),
        " with no dropout to ",
        format(block$required[at(0.3)], big.mark = ",", scientific = FALSE),
        " at a dropout proportion of 0.3 and ",
        format(block$required[nrow(block)], big.mark = ",",
               scientific = FALSE), " at ",
        block$dropout[nrow(block)], ", a rise of ",
        fmt(100 * (block$required[at(0.3)] / base - 1), 0),
        " and ", fmt(100 * (block$required[nrow(block)] / base - 1), 0),
        " per cent")
    say("            expected sample size from ",
        format(round(block$expected_size[at(0)]), big.mark = ",",
               scientific = FALSE), " to ",
        format(round(block$expected_size[at(0.3)]), big.mark = ",",
               scientific = FALSE), " and ",
        format(round(block$expected_size[nrow(block)]), big.mark = ",",
               scientific = FALSE))
  }
}
say("")

say("Figure S2  Correlation of the interim with the two final statistics")
for (nm in unique(correlation_statistic$design)) {
  for (dd in unique(correlation_statistic$dropout)) {
    block <- correlation_statistic[correlation_statistic$design == nm &
                                     correlation_statistic$dropout == dd, ]
    block <- block[order(block$n3), ]
    say("  ", nm, ", dropout ", dd, ": rho_XY ", fmt(block$small_a[1], 3),
        " (A) and ", fmt(block$small_b[1], 3), " (B), rho_XZ from ",
        fmt(block$large[1], 3), " at n3 ", block$n3[1], " to ",
        fmt(block$large[nrow(block)], 3), " at n3 ", block$n3[nrow(block)])
  }
}
say("")

say("Table S1  Measured gap between the closed forms and the simulation")
for (i in seq_len(nrow(correlation_check))) {
  say("  ", correlation_check$design[i], ", window1 ",
      correlation_check$window1[i], ", dropout ",
      correlation_check$dropout[i], ": largest gap ",
      fmt(correlation_check$discrepancy[i]), ", largest gap in standard ",
      "errors ", fmt(correlation_check$largest_z[i], 2))
}
say("  largest gap                                ",
    fmt(max(correlation_check$discrepancy)))
say("  largest gap in standard errors             ",
    fmt(max(correlation_check$largest_z), 2))
say("  replications per setting                   ",
    min(correlation_check$planned), ", usable at least ",
    min(correlation_check$replications))
say("")

say("Table S2  Power by simulation")
if (is.null(power_table)) {
  say("  the simulations are not finished; run the script again to continue")
} else {
  gap_known <- abs(power_table$known - power_table$approximate)
  gap_estimated <- abs(power_table$estimated - power_table$approximate)
  say("  cells                                      ", nrow(power_table))
  say("  largest gap, dispersion known ", fmt(max(gap_known)), " (",
      fmt(max(gap_known / power_table$se_known), 2), " standard errors), ",
      "estimated ", fmt(max(gap_estimated)), " (",
      fmt(max(gap_estimated / power_table$se_estimated), 2),
      " standard errors)")
  say("  cells in which estimating the dispersion raises the power ",
      sum(power_table$estimated > power_table$known), " of ",
      nrow(power_table), ", largest increase ",
      fmt(max(power_table$estimated - power_table$known)))
}
close(con)
message("numbers quoted by the Supporting Information written to ", report)

if (is.null(power_table)) {
  message("data generation stopped before the end of the simulations; ",
          "run the script again to continue")
} else {
  message("data generation complete")
}
