# Builds the exhibits of the Supporting Information from the data written by
# data_generate.R in this directory. Run from the package root. Figures are
# written as .pdf and .eps and tables as .tex to inst/supplementary/results.
# The exhibits of the main text are built by the pair of scripts in
# inst/scripts.

library(ggplot2)

# A trial run reads from and writes to trial_run/ beside the package root, as
# data_generate.R does (see the top of inst/scripts/data_generate.R).
production <- isTRUE(getOption("adaptive2in1count.production", FALSE))
data_dir <- if (production) {
  file.path("inst", "supplementary", "data")
} else {
  file.path("..", "trial_run", "supplementary", "data")
}
res_dir <- if (production) {
  file.path("inst", "supplementary", "results")
} else {
  file.path("..", "trial_run", "supplementary", "results")
}
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

pal2 <- c("#1B9E77", "#D95F02")
pal3 <- c("#1B9E77", "#D95F02", "#7570B3")
pal4 <- c("#1B9E77", "#D95F02", "#7570B3", "#E7298A")
lty2 <- c("solid", "dashed")
lty3 <- c("solid", "dashed", "dotdash")
lty4 <- c("solid", "dashed", "dotdash", "dotted")
shape3 <- c(16, 17, 15)
shape4 <- c(16, 17, 15, 18)

# The journal prints a figure across a text width of about six inches, so the
# canvas is kept close to that width and the type is set relative to it. A
# figure saved twelve inches wide at twenty point therefore carries about ten
# point type once it is scaled to the text width, which matches the body text.
theme_ms <- theme_bw(base_size = 20) +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        legend.key.size = grid::unit(1.2, "cm"),
        legend.text = element_text(size = rel(0.95)),
        legend.margin = margin(0, 0, 0, 0),
        axis.title = element_text(size = rel(1.0)),
        axis.text = element_text(size = rel(0.9)),
        strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(size = rel(0.85)),
        panel.grid.minor = element_blank(),
        plot.margin = margin(6, 12, 6, 6))

# Graphs are supplied as .eps at 600 dpi or better, which is the minimum the
# journal accepts for line art, and as .pdf for the working manuscript.
save_fig <- function(plot, name, width = 12, height = 9) {
  ggsave(file.path(res_dir, paste0(name, ".pdf")), plot, width = width,
         height = height, units = "in", device = cairo_pdf)
  ggsave(file.path(res_dir, paste0(name, ".eps")), plot, width = width,
         height = height, units = "in", device = cairo_ps,
         fallback_resolution = 600)
}

reference_line <- function(y) {
  geom_hline(yintercept = y, colour = "grey45", linewidth = 0.7,
             linetype = "twodash")
}

scale_cutpoint <- scale_x_continuous(limits = c(0.4, 2),
                                     breaks = seq(0.5, 2, by = 0.5))

# Writes a table environment that can be uploaded to the manuscript source
# without further editing. Only standard LaTeX commands are used, so no
# additional package is required.
write_tex_table <- function(mat, headers, aligns, file, caption, label,
                            clines = character(0), size = "\\small",
                            colsep = "4pt") {
  con <- file(file, "w")
  on.exit(close(con))
  caption <- sub("[.[:space:]]*$", "", caption)
  writeLines("\\begin{table}[htbp]", con)
  writeLines("\\centering", con)
  writeLines(paste0("\\caption{", caption, ".}"), con)
  writeLines(paste0("\\label{", label, "}"), con)
  writeLines("\\vspace{0.6em}", con)
  writeLines(size, con)
  writeLines(paste0("\\setlength{\\tabcolsep}{", colsep, "}"), con)
  writeLines(paste0("\\begin{tabular}{", aligns, "}"), con)
  writeLines("\\hline", con)
  for (k in seq_along(headers)) {
    writeLines(paste0(paste(headers[[k]], collapse = " & "), " \\\\"), con)
    if (k <= length(clines) && nzchar(clines[k])) {
      writeLines(clines[k], con)
    }
  }
  writeLines("\\hline", con)
  for (i in seq_len(nrow(mat))) {
    writeLines(paste0(paste(mat[i, ], collapse = " & "), " \\\\"), con)
  }
  writeLines("\\hline", con)
  writeLines("\\end{tabular}", con)
  writeLines("\\end{table}", con)
}

fmt <- function(x, digits) formatC(x, format = "f", digits = digits)

## Figure S1. Required size of the large trial and expected sample size against
## the dropout proportion, for the chronic obstructive pulmonary disease design.
d3 <- readRDS(file.path(data_dir, "size_curve.rds"))
keys3 <- d3[c("dropout", "ratio", "endpoint")]
d3_long <- rbind(
  data.frame(keys3, metric = "Large~trial~size",
             value = d3$required),
  data.frame(keys3, metric = "Expected~sample~size",
             value = d3$expected_size))
d3_long$metric <- factor(d3_long$metric,
                         levels = c("Large~trial~size",
                                    "Expected~sample~size"))
d3_long$effect <- factor(d3_long$ratio, levels = c(0.7, 0.75, 0.8))
d3_long$col <- factor(d3_long$endpoint, levels = c("phase2", "phase3"),
                      labels = c("Configuration~A", "Configuration~B"))
lab_effect <- parse(text = c("Rate~ratio == 0.70", "Rate~ratio == 0.75",
                             "Rate~ratio == 0.80"))
fig3 <- ggplot(d3_long, aes(dropout, value, colour = effect, linetype = effect,
                            shape = effect)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3.2) +
  facet_grid(metric ~ col, scales = "free_y", labeller = label_parsed) +
  scale_colour_manual(values = pal3, labels = lab_effect) +
  scale_linetype_manual(values = lty3, labels = lab_effect) +
  scale_shape_manual(values = shape3, labels = lab_effect) +
  labs(x = expression("Dropout proportion " * italic(d)), y = NULL) +
  theme_ms
save_fig(fig3, "figureS1_required_size")

## Figure S2. Correlation of the interim statistic with the two final
## statistics against the size of the large trial, for both reference designs.
d5 <- readRDS(file.path(data_dir, "correlation_statistic.rds"))
keys5 <- d5[c("design", "n3", "dropout")]
d5_long <- rbind(
  data.frame(keys5, statistic = "small_a", value = d5$small_a),
  data.frame(keys5, statistic = "small_b", value = d5$small_b),
  data.frame(keys5, statistic = "large", value = d5$large))
d5_long$statistic <- factor(d5_long$statistic,
                            levels = c("small_a", "small_b", "large"))
d5_long$row <- factor(d5_long$design, levels = c("copd", "ms"),
                      labels = c("COPD~(one~endpoint)", "MS~(two~endpoints)"))
d5_long$col <- factor(d5_long$dropout, levels = c(0, 0.2, 0.4),
                      labels = c("No~dropout", "italic(d) == 0.2",
                                 "italic(d) == 0.4"))
lab_stat <- expression(rho[XY] * " (A)", rho[XY] * " (B)", rho[XZ])
fig5 <- ggplot(d5_long, aes(n3, value, colour = statistic,
                            linetype = statistic)) +
  geom_line(linewidth = 1.2) +
  facet_grid(row ~ col, labeller = label_parsed) +
  scale_colour_manual(values = pal3, labels = lab_stat) +
  scale_linetype_manual(values = lty3, labels = lab_stat) +
  expand_limits(y = 0) +
  labs(x = expression("Patients per group in the large trial, " *
                        italic(n)[3 * "," * italic(j)]),
       y = "Correlation with the interim statistic") +
  theme_ms
save_fig(fig5, "figureS2_statistic_correlation")

## Table S1. Measured discrepancy of the closed-form correlations.
s1 <- readRDS(file.path(data_dir, "correlation_check.rds"))
s1 <- s1[order(match(s1$design, c("copd", "ms")), s1$window1, s1$dropout), ,
         drop = FALSE]
design_label <- c(copd = "COPD", ms = "MS")[s1$design]
matS1 <- cbind(ifelse(duplicated(design_label), "", design_label),
               fmt(s1$window1, 2), fmt(s1$dropout, 1),
               fmt(s1$closed_small_a, 4), fmt(s1$observed_small_a, 4),
               fmt(s1$closed_small_b, 4), fmt(s1$observed_small_b, 4),
               fmt(s1$closed_large, 4), fmt(s1$observed_large, 4),
               fmt(s1$largest_z, 1))
headS1 <- list(
  c("", "", "", "\\multicolumn{2}{c}{$\\rho_{XY}$, A}",
    "\\multicolumn{2}{c}{$\\rho_{XY}$, B}",
    "\\multicolumn{2}{c}{$\\rho_{XZ}$}", ""),
  c("Design", "$\\tau_1$", "$d$", "Formula", "Simulated", "Formula",
    "Simulated", "Formula", "Simulated", "$|z|$"))
# The design of the check is read from the data, so that the caption cannot
# drift from the values that were simulated.
sizes1 <- unique(s1[c("design", "n1", "n2", "n3")])
stopifnot(nrow(sizes1) == 2)
planned <- unique(s1$planned)
stopifnot(length(planned) == 1)
usable_text <- if (all(s1$replications == planned)) {
  ""
} else {
  paste0(", of which at least ",
         format(min(s1$replications), big.mark = ",", scientific = FALSE),
         " gave all four statistics")
}
size_text <- function(nm) {
  s <- sizes1[sizes1$design == nm, ]
  paste0(s$n1, ", ", s$n2, " and ", s$n3)
}
capS1 <- paste(
  "Correlations of the interim statistic with the three final statistics",
  "obtained in closed form (formula) and from generated patients, for the two",
  "reference designs of the main text with both groups at the control rates.",
  "The",
  "generator repeats the model rather than calling the closed forms. Each",
  "statistic is the log rate ratio of the negative binomial model with an",
  "offset for the exposure and the dispersion held at its design value, and the",
  "small trial statistic is computed on each endpoint from the same patients,",
  "which gives $\\rho_{XY}$ in configurations A and B.",
  paste0("Each value uses ", format(planned, big.mark = ",",
                                    scientific = FALSE),
         " replications", usable_text, " of a trial that randomizes ",
         size_text("copd"), " (COPD) and ", size_text("ms"),
         " (MS) patients per group"),
  "before the interim analysis, in the small trial and in the large trial. The",
  "follow-up period is complete when $d = 0$ and exponential truncated at the",
  "year otherwise. The column headed $|z|$ is the largest of the three absolute",
  "differences between the simulation and the closed form, each divided by the",
  "Monte Carlo standard error $(1 - \\rho^2) / \\sqrt{R}$ of a sample",
  "correlation $\\rho$ at $R$ replications")
write_tex_table(matS1, headS1, "lrrrrrrrrr",
                file.path(res_dir, "tableS1_correlation_check.tex"),
                capS1, "tab:check",
                clines = c("\\cline{4-5}\\cline{6-7}\\cline{8-9}", ""),
                size = "\\footnotesize", colsep = "3pt")

## Table S2. Power by simulation.
power_file <- file.path(data_dir, "power_table.rds")
if (!file.exists(power_file)) {
  message("Table S2 skipped: the simulations of data_generate.R are not ",
          "finished")
} else {
  s2 <- readRDS(power_file)
  label2 <- paste0(c(copd = "COPD", ms = "MS")[s2$design],
                   ifelse(s2$sizes == "small", " small", ""), ", ",
                   c(phase2 = "A", phase3 = "B")[s2$endpoint])
  nsim2 <- unique(s2$nsim)
  stopifnot(length(nsim2) == 1)
  sizes2 <- unique(s2[s2$sizes == "small", c("design", "n1", "n2", "n3")])
  stopifnot(nrow(sizes2) == 2)
  small2 <- vapply(c("copd", "ms"), function(nm) {
    s <- sizes2[sizes2$design == nm, ]
    paste0(s$n1, ", ", s$n2, " and ", s$n3, " (",
           c(copd = "COPD", ms = "MS")[[nm]], ")")
  }, character(1))
  matS2 <- cbind(ifelse(duplicated(label2), "", label2), fmt(s2$cutpoint, 1),
                 fmt(s2$approximate, 4), fmt(s2$known, 4), fmt(s2$se_known, 4),
                 fmt(s2$estimated, 4), fmt(s2$se_estimated, 4))
  headS2 <- list(
    c("", "", "", "\\multicolumn{2}{c}{Dispersion known}",
      "\\multicolumn{2}{c}{Dispersion estimated}"),
    c("Scenario", "$C$", "Normal", "Simulated", "SE", "Simulated", "SE"))
  capS2 <- paste(
    "Power of the 2-in-1 adaptive design from the normal approximation",
    "(normal) and by simulation, for the two reference designs of the main",
    "text and for smaller versions of them that randomize",
    paste0(small2[["copd"]], " and ", small2[["ms"]]),
    "patients per group before the interim analysis, in the small trial and in",
    "the large trial. The rate ratio is 0.75 for COPD, and 0.5 for the lesions",
    "and 0.7 for the relapses for MS. Every generated trial is analyzed by the",
    "negative binomial model with the dispersion held at its design value or",
    "estimated, on the same generated trials. Each value uses",
    paste0(format(nsim2, big.mark = ",", scientific = FALSE),
           " replications and the standard error (SE) is binomial"))
  write_tex_table(matS2, headS2, "lrrrrrr",
                  file.path(res_dir, "tableS2_power_check.tex"),
                  capS2, "tab:power_check",
                  clines = c("\\cline{4-5}\\cline{6-7}", ""),
                  size = "\\footnotesize", colsep = "3pt")
}

message("exhibits of the Supporting Information written to ", res_dir)
