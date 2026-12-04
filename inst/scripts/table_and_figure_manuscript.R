# Builds the exhibits of the main text from the data written by
# data_generate.R. Run from the package root. Figures are written as .pdf and
# .eps and tables as .tex to inst/scripts/results. The exhibits of the
# Supporting Information are built by the pair of scripts in
# inst/supplementary.

library(ggplot2)

# A trial run reads from and writes to trial_run/ beside the package root, as
# data_generate.R does (see the top of that script).
production <- isTRUE(getOption("adaptive2in1count.production", FALSE))
data_dir <- if (production) {
  file.path("inst", "scripts", "data")
} else {
  file.path("..", "trial_run", "scripts", "data")
}
res_dir <- if (production) {
  file.path("inst", "scripts", "results")
} else {
  file.path("..", "trial_run", "scripts", "results")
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
                            colsep = "4pt", stretch = NULL) {
  con <- file(file, "w")
  on.exit(close(con))
  caption <- sub("[.[:space:]]*$", "", caption)
  writeLines("\\begin{table}[htbp]", con)
  writeLines("\\centering", con)
  writeLines(paste0("\\caption{", caption, ".}"), con)
  writeLines(paste0("\\label{", label, "}"), con)
  writeLines("\\vspace{0.6em}", con)
  writeLines(size, con)
  if (!is.null(stretch)) {
    writeLines(paste0("\\renewcommand{\\arraystretch}{", stretch, "}"), con)
  }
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

## Figure 1. Maximum type I error rate against the cutpoint, for both
## reference designs and both configurations, with the false rejection rate
## under the partial null hypothesis for the multiple sclerosis design.
d1 <- readRDS(file.path(data_dir, "typeI_curve.rds"))
d1$loss <- factor(d1$dropout, levels = c(0, 0.2, 0.4))
d1$null <- factor(d1$hypothesis, levels = c("global", "partial"))
d1$row <- factor(d1$endpoint, levels = c("phase2", "phase3"),
                 labels = c("Configuration~A", "Configuration~B"))
d1$col <- factor(d1$design, levels = c("copd", "ms"),
                 labels = c("COPD~(one~endpoint)", "MS~(two~endpoints)"))
lab_loss <- parse(text = c("No~dropout", "italic(d) == 0.2",
                           "italic(d) == 0.4"))
lab_null <- c("Global null", "Partial null")
fig1 <- ggplot(d1, aes(cutpoint, type1, colour = loss, linetype = null,
                       group = interaction(loss, null))) +
  reference_line(0.025) +
  geom_line(linewidth = 1.2) +
  facet_grid(row ~ col, labeller = label_parsed) +
  scale_colour_manual(values = pal3, labels = lab_loss) +
  scale_linetype_manual(values = c("solid", "dashed"), labels = lab_null) +
  scale_cutpoint +
  guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2)) +
  labs(x = expression("Cutpoint " * italic(C) *
                        " for the observed rate ratio"),
       y = "Maximum type I error rate") +
  theme_ms +
  theme(legend.box = "vertical")
save_fig(fig1, "figure1_type_one_error")

## Figure 2. Power against the cutpoint, by treatment effect and dropout, for
## the multiple sclerosis design in configuration A.
d2 <- readRDS(file.path(data_dir, "power_curve.rds"))
d2$loss <- factor(d2$dropout, levels = c(0, 0.2, 0.4))
d2$row <- factor(d2$ratio2, levels = c(0.7, 0.8),
                 labels = c("Relapse~ratio == 0.70",
                            "Relapse~ratio == 0.80"))
d2$col <- factor(d2$ratio1, levels = c(0.4, 0.5, 0.6),
                 labels = c("Lesion~ratio == 0.40",
                            "Lesion~ratio == 0.50",
                            "Lesion~ratio == 0.60"))
fig2 <- ggplot(d2, aes(cutpoint, power, colour = loss, linetype = loss)) +
  reference_line(0.9) +
  geom_line(linewidth = 1.2) +
  facet_grid(row ~ col, labeller = label_parsed) +
  scale_colour_manual(values = pal3, labels = lab_loss) +
  scale_linetype_manual(values = lty3, labels = lab_loss) +
  scale_cutpoint +
  labs(x = expression("Cutpoint " * italic(C) *
                        " for the observed rate ratio"),
       y = "Power") +
  theme_ms
save_fig(fig2, "figure2_power")

## Figure 3. Within-patient correlation of the two counts, by its two
## sources, against the correlation of the two estimated log rate ratios, for
## the multiple sclerosis design.
d3 <- readRDS(file.path(data_dir, "correlation_endpoint.rds"))
keys3 <- d3[c("dropout", "shared", "window1")]
d3_long <- rbind(
  data.frame(keys3, quantity = "counts", value = d3$correlation),
  data.frame(keys3, quantity = "statistics", value = d3$statistic))
d3_long$quantity <- factor(d3_long$quantity,
                           levels = c("counts", "statistics"))
d3_long$frailty <- factor(round(d3_long$shared, 4),
                          levels = round(c(0, 0.1, 0.2, 1 / 3), 4))
d3_long$col <- factor(d3_long$window1, levels = c(0.25, 0.5, 1),
                      labels = c("tau[1] == 0.25", "tau[1] == 0.50",
                                 "tau[1] == 1.00"))
lab_frailty <- parse(text = c("gamma == 0", "gamma == 0.1", "gamma == 0.2",
                              "gamma == 1/3"))
lab_quantity <- c("Counts", "Estimated log rate ratios")
fig3 <- ggplot(d3_long, aes(dropout, value, colour = frailty,
                            shape = frailty, linetype = quantity,
                            group = interaction(frailty, quantity))) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3,
             data = subset(d3_long, quantity == "counts" &
                             round(dropout * 100) %% 10 == 0)) +
  facet_grid(. ~ col, labeller = label_parsed) +
  scale_colour_manual(values = pal4, labels = lab_frailty) +
  scale_shape_manual(values = shape4, labels = lab_frailty) +
  scale_linetype_manual(values = lty2, labels = lab_quantity) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 1),
         linetype = guide_legend(order = 2,
                                 override.aes = list(colour = "grey30",
                                                     shape = NA))) +
  labs(x = expression("Dropout proportion " * italic(d)),
       y = "Within-patient correlation") +
  theme_ms +
  theme(legend.box = "vertical")
save_fig(fig3, "figure3_endpoint_correlation", height = 6.5)

## Figure 4. Power of the tezepelumab design against the cutpoint.
d5 <- readRDS(file.path(data_dir, "real_power_curve.rds"))
d5$loss <- factor(d5$dropout, levels = c(0, 0.1, 0.2))
d5$row <- factor(d5$label, levels = c("Phase 3 assumptions",
                                      "Phase 2 assumptions"),
                 labels = c("Phase~3~assumptions", "Phase~2~assumptions"))
d5$col <- factor(d5$window1, levels = c(0.25, 0.5, 0.75),
                 labels = c("tau[1] == 0.25", "tau[1] == 0.50",
                            "tau[1] == 0.75"))
lab_loss5 <- parse(text = c("No~dropout", "italic(d) == 0.1",
                            "italic(d) == 0.2"))
fig5 <- ggplot(d5, aes(cutpoint, rejection, colour = loss, linetype = loss)) +
  reference_line(0.9) +
  geom_line(linewidth = 1.2) +
  facet_grid(row ~ col, labeller = label_parsed) +
  scale_colour_manual(values = pal3, labels = lab_loss5) +
  scale_linetype_manual(values = lty3, labels = lab_loss5) +
  scale_cutpoint +
  labs(x = expression("Cutpoint " * italic(C) *
                        " for the observed rate ratio"),
       y = "Power") +
  theme_ms
save_fig(fig5, "figure4_real_trial")

## Table 1. Operating characteristics at calibrated cutpoints, with the limit
## that the cutpoint places on the power and the size of the large trial that a
## power of 0.85 requires.
t1 <- readRDS(file.path(data_dir, "operating_table.rds"))
t1 <- t1[t1$endpoint == "phase2", ]
mat1 <- cbind(fmt(t1$target, 2), fmt(t1$cutpoint, 3), fmt(t1$go_null, 3),
              fmt(t1$type1, 4), fmt(t1$size_null, 0), fmt(t1$power, 3),
              fmt(t1$power_small, 3), fmt(t1$limit, 3),
              fmt(t1$size_alternative, 0),
              ifelse(is.na(t1$required), "---",
                     formatC(t1$required, format = "d", big.mark = ",")))
head1 <- list(
  c("\\multicolumn{2}{c}{Cutpoint}", "\\multicolumn{3}{c}{Under $\\mathrm{H}_0$}",
    "\\multicolumn{5}{c}{Under $\\mathrm{H}_1$}"),
  c("Target", "$C$", "$\\Pr(\\mathrm{expand})$", "Type I", "$\\mathrm{E}(N)$",
    "Power", "Small", "Limit", "$\\mathrm{E}(N)$", "$N$ for 0.85"))
cap1 <- paste(
  "Operating characteristics of the chronic obstructive pulmonary disease",
  "design of Section~\\ref{sec:settings} in configuration A. The cutpoint $C$",
  "is chosen so that the probability of expansion under $\\mathrm{H}_1$ equals",
  "the target. $\\mathrm{H}_0$ sets the rate ratio to one and",
  "$\\mathrm{H}_1$ to 0.75. Small is the part of the power contributed by the",
  "small trial, limit is the power of an arbitrarily large trial",
  "\\eqref{eq:limit}, $\\mathrm{E}(N)$ is the expected total number of",
  "patients, and $N$ for 0.85 is the total size of the large trial that a power",
  "of 0.85 requires, a dash marking a cutpoint whose limit lies below 0.85")
write_tex_table(mat1, head1, "rrrrrrrrrr",
                file.path(res_dir, "table1_operating_characteristics.tex"),
                cap1, "tab:operating",
                clines = c("\\cline{1-2}\\cline{3-5}\\cline{6-10}", ""),
                size = "\\footnotesize", colsep = "3pt")

## Table 2. Type I error rates by simulation, with the dispersion held at its
## design value and estimated from the data.
validation_file <- file.path(data_dir, "validation_table.rds")
t3 <- if (file.exists(validation_file)) readRDS(validation_file) else NULL
# The submitted version saved a table of another layout under the same name,
# which is not read.
if (is.null(t3) || !all(c("design", "sizes", "hypothesis") %in% names(t3))) {
  message("Table 2 skipped: the simulations of data_generate.R are not ",
          "finished")
} else {
  design3 <- c(copd = "COPD", ms = "MS")
  hypothesis3 <- c(global = "$\\mathrm{H}_0$", partial = "partial null")
  config3 <- c(phase2 = "A", phase3 = "B")
  label3 <- paste0(design3[t3$design],
                   ifelse(t3$sizes == "small", " small", ""), ", ",
                   hypothesis3[t3$hypothesis], ", ", config3[t3$endpoint])
  # The numbers of replications and the sizes are read from the data, so that
  # the caption cannot drift from the values that were simulated.
  count3 <- function(x) format(x, big.mark = ",", scientific = FALSE)
  nsim3 <- unique(t3$nsim)
  stopifnot(length(nsim3) == 1)
  sizes3 <- unique(t3[t3$sizes == "small", c("design", "n1", "n2", "n3")])
  stopifnot(nrow(sizes3) == 2)
  small_text <- vapply(c("copd", "ms"), function(nm) {
    s <- sizes3[sizes3$design == nm, ]
    paste0(s$n1, ", ", s$n2, " and ", s$n3, " (", design3[[nm]], ")")
  }, character(1))
  mat3 <- cbind(ifelse(duplicated(label3), "", label3), fmt(t3$cutpoint, 1),
                fmt(t3$approximate, 4), fmt(t3$known, 4), fmt(t3$se_known, 4),
                fmt(t3$estimated, 4), fmt(t3$se_estimated, 4))
  head3 <- list(
    c("", "", "", "\\multicolumn{2}{c}{Dispersion known}",
      "\\multicolumn{2}{c}{Dispersion estimated}"),
    c("Scenario", "$C$", "Normal", "Simulated", "SE", "Simulated", "SE"))
  cap3 <- paste(
    "Type I error rate of the 2-in-1 adaptive design from the normal",
    "approximation (normal) and by simulation, for the two reference designs of",
    "Section~\\ref{sec:settings} and for smaller versions of them that",
    "randomize",
    paste0(small_text[["copd"]], " and ", small_text[["ms"]]),
    "patients per group before the interim analysis, in the small trial and in",
    "the large trial. $\\mathrm{H}_0$ sets every rate ratio to one. The partial",
    "null sets the lesion rate ratio to 0.5 and the relapse rate ratio to one,",
    "and the false rejections it counts are those of the large trial in",
    "configuration A and all rejections in configuration B. Every generated",
    "trial is analyzed by the negative binomial model with the dispersion held",
    "at its design value or estimated, on the same generated trials. Each value",
    paste0("uses ", count3(nsim3), " replications and the standard error (SE)"),
    "is binomial")
  write_tex_table(mat3, head3, "lrrrrrr",
                  file.path(res_dir, "table2_validation.tex"),
                  cap3, "tab:validation",
                  clines = c("\\cline{4-5}\\cline{6-7}", ""),
                  size = "\\footnotesize", colsep = "3pt", stretch = "0.85")
}

## Table 3. The tezepelumab design at calibrated cutpoints.
t4 <- readRDS(file.path(data_dir, "real_table.rds"))
mat4 <- cbind(ifelse(duplicated(t4$label), "", t4$label), fmt(t4$target, 2),
              fmt(t4$cutpoint, 3), fmt(t4$type1, 4), fmt(t4$power, 3),
              fmt(t4$power_small, 3), fmt(t4$ceiling, 3),
              ifelse(is.na(t4$required), "---",
                     formatC(t4$required, format = "d", big.mark = ",")),
              fmt(t4$size_alternative, 0))
head4 <- list(
  c("", "\\multicolumn{2}{c}{Cutpoint}", "",
    "\\multicolumn{5}{c}{Under $\\mathrm{H}_1$}"),
  c("Assumptions", "Target", "$C$", "Type I", "Power", "Small", "Limit",
    "$N$ for 0.9", "$\\mathrm{E}(N)$"))
cap4 <- paste(
  "The tezepelumab program in severe asthma evaluated as a single 2-in-1",
  "trial. The annualized rate of asthma exacerbations is read at an interim",
  "analysis over half a year and at the final analysis over a year, so one",
  "endpoint serves all three analyses. The Phase 3 assumptions are those of the",
  "protocol of the confirmatory trial, a placebo rate of 0.9 events per year, a",
  "dispersion parameter of 2.4 in the sense of Keene et al.\\ and of Zhu and",
  "Lakkis and",
  "therefore $\\nu = 1 / 2.4$ here, a rate ratio of 0.5 and a dropout",
  "proportion of 0.1 spread uniformly over the year. The Phase 2 assumptions",
  "are those of the earlier trial, a placebo rate of 0.7 events per year,",
  "$\\nu = 1 / 0.7$, a rate ratio of 0.6 and the same dropout proportion.",
  "The trial randomizes 138 patients",
  "per group before the interim analysis and in the small trial and 530 per",
  "group in the large trial, and the Wald test is applied at a one-sided",
  "significance level of 0.025. The",
  "cutpoint $C$ is chosen so that the",
  "probability of expansion attains the value in the column headed target. The",
  "column headed limit is the power that an arbitrarily large trial would",
  "reach, the column headed $N$ for 0.9 is the total number of patients the",
  "large trial needs for a power of 0.9, a dash marks a cutpoint whose",
  "limit lies below that target, and $\\mathrm{E}(N)$ is the expected total",
  "number of patients")
write_tex_table(mat4, head4, "lrrrrrrrr",
                file.path(res_dir, "table3_real_trial.tex"),
                cap4, "tab:real",
                clines = c("\\cline{2-3}\\cline{5-9}", ""),
                size = "\\footnotesize", colsep = "3pt", stretch = "0.85")

message("exhibits of the main text written to ", res_dir)
