# Supplementary Figure 1. Benchmark performance and calibration ----
library(ggplot2)
library(dplyr)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
tables <- file.path(root, "new_benchmark/figures/tables")
recovery <- read.csv(file.path(root, "new_benchmark/figures/supp/tables/regulatory_recovery.csv"))
assays <- read.csv(file.path(root, "new_benchmark/direct_validation/tables/perturbation_performance.csv")) |>
  mutate(label = sub("MDA-MB-", "MB-", sub("TGFB1:", "TGF-β1:", experiment)))

theme_set(theme_minimal(base_size = 9, base_family = "sans") + theme(
  plot.title = element_blank(), plot.subtitle = element_blank(), plot.caption = element_blank(),
  axis.text = element_text(size = 8, colour = "#263445"), axis.title = element_text(size = 8.5),
  strip.text = element_text(size = 8, face = "bold"), panel.grid.minor = element_blank(),
  panel.grid.major = element_line(colour = "#E8EDF0", linewidth = 0.2),
  legend.position = "bottom", legend.box = "vertical", legend.text = element_text(size = 7.5),
  legend.title = element_text(size = 8), legend.key.height = grid::unit(2.5, "mm"),
  legend.key.width = grid::unit(4, "mm"), legend.margin = margin(0),
  legend.spacing.y = grid::unit(0.3, "mm"), plot.margin = margin(8, 2, 2, 2),
  panel.spacing = grid::unit(1.7, "mm")
))

# Both resolutions use the same methods and bootstrap intervals.
plot_recovery <- function(prefix, axis_label) {
  methods <- rev(c("SpaXTalk", "PEARSON", "PIDC", "GRNBOOST2", "SpaGRN", "PPCOR", "SpaCcLink", "SpaTalk"))
  d <- recovery |>
    filter(startsWith(metric, prefix)) |>
    mutate(metric = factor(sub(".*_", "", metric), c("AUROC", "AUPRC")),
           cohort = factor(cohort, c("fixed_true", "fixed_observed", "random_true"),
                           c("Fixed: true", "Fixed: noisy", "Random: true")),
           position = match(Method, methods) + c(0.2, 0, -0.2)[cohort])
  reference <- data.frame(metric = factor("AUROC", levels = levels(d$metric)), value = 0.5)

  print(ggplot(d, aes(mean, position, colour = cohort, shape = cohort)) +
    geom_vline(data = reference, aes(xintercept = value), linetype = 3, colour = "#9AA8B1") +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.12, linewidth = 0.45) +
    geom_point(size = 1.65) +
    facet_wrap(~metric, scales = "free_x", nrow = 1) +
    scale_y_continuous(breaks = seq_along(methods), labels = sub("PEARSON", "Pearson", methods)) +
    scale_x_continuous(breaks = scales::breaks_extended(n = 3), expand = expansion(mult = 0.08)) +
    scale_colour_manual(values = c("#126B71", "#B56643", "#7867A3"), name = NULL) +
    scale_shape_manual(values = c(16, 17, 15), name = NULL) +
    labs(x = axis_label, y = NULL) +
    guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
    theme(axis.text.y = element_text(size = 7.7), axis.text.x = element_text(size = 7.7),
          legend.text = element_text(size = 7.2), legend.key.width = grid::unit(2, "mm")))
}

# S1a  Regulatory recovery by cell ----
plot_recovery("cell_", "Cell recovery")

# S1b  Regulatory recovery by annotation ----
plot_recovery("type_", "Annotation recovery")

# S1c  Fidelity and specificity errors at two capture rates ----
errors <- read.csv(file.path(tables, "allocation_errors.csv")) |>
  mutate(Method = factor(Method, c("Equal", "CCC only", "Disrupted", "Constant", "SpaXTalk")),
         condition = factor(capture, c(1, 0.1), c("Full capture", "10% capture")),
         position = as.numeric(Method) + if_else(capture == 1, 0.13, -0.13))

print(ggplot(errors, aes(mean, position, colour = condition, shape = condition)) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.15, linewidth = 0.5) +
  geom_point(size = 2) + facet_wrap(~metric, nrow = 1) +
  scale_y_continuous(breaks = 1:5, labels = levels(errors$Method)) +
  scale_colour_manual(values = c("#126B71", "#B56643"), name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(x = "Mean absolute error (percentage points)", y = NULL) +
  theme(axis.text.y = element_text(size = 8.5)))

# S1d  False discovery rate and confidence interval coverage ----
settings <- rev(c("Poisson: null", "NB: null", "Poisson: mixed", "NB: mixed"))
calibration <- read.csv(file.path(tables, "joint_summary.csv")) |>
  filter(metric %in% c("fdp", "coverage")) |>
  mutate(setting = paste(if_else(noise == "Poisson", "Poisson", "NB"),
                         if_else(family == "All null", "null", "mixed"), sep = ": "),
         position = match(setting, settings) + if_else(Method == "SpaXTalk", 0.13, -0.13),
         Method = factor(Method, c("SpaXTalk", "No spatial baseline"), c("SpaXTalk", "Nonspatial reference")),
         metric = factor(metric, c("fdp", "coverage"), c("FDR", "95% CI\ncoverage")),
         across(c(mean, lo, hi), ~ .x * 100))
reference <- data.frame(metric = factor(c("FDR", "95% CI\ncoverage"), levels = levels(calibration$metric)),
                        value = c(5, 95))

print(ggplot(calibration, aes(mean, position, colour = Method, shape = Method)) +
  geom_vline(data = reference, aes(xintercept = value), linetype = 3, colour = "#94A2AC") +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.15, linewidth = 0.5) +
  geom_point(size = 1.8) +
  geom_blank(data = data.frame(metric = reference$metric[1], value = 0, position = 2),
             aes(x = value, y = position), inherit.aes = FALSE) +
  facet_wrap(~metric, scales = "free_x", nrow = 1) +
  scale_y_continuous(breaks = 1:4, labels = settings) +
  scale_x_continuous(breaks = scales::breaks_extended(n = 3), expand = expansion(mult = 0.1)) +
  scale_colour_manual(values = c("SpaXTalk" = "#126B71", "Nonspatial reference" = "#B56643"), name = NULL) +
  scale_shape_manual(values = c(16, 17), name = NULL) +
  labs(x = "Rate (%)", y = NULL) +
  guides(colour = guide_legend(ncol = 1), shape = guide_legend(ncol = 1)) +
  theme(axis.text.y = element_text(size = 7.7), strip.text = element_text(size = 8),
        panel.grid.major.y = element_blank(), panel.spacing = grid::unit(3, "mm")))

# S1e  Responsive transcription factors in each stimulation experiment ----
counts <- assays |>
  filter(Method == "SpaXTalk") |>
  mutate(label = factor(label, rev(unique(label))), ratio = paste0(n_positive, "/", n_targets))

print(ggplot(counts, aes(n_positive, label)) +
  geom_col(width = 0.55, fill = "#829AA3") +
  geom_text(aes(label = ratio), hjust = -0.15, size = 2.5) +
  scale_x_continuous(limits = c(0, 20), breaks = c(0, 5, 10, 15), expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Responsive TFs", y = NULL) +
  theme(axis.text.y = element_text(size = 7.5), panel.grid.major.y = element_blank()))

# S1f  Response rankings relative to prevalence ----
rankings <- assays |>
  filter(is.finite(AUPRC)) |>
  mutate(gain = AUPRC - prevalence, label = factor(label, rev(unique(label))),
         Method = factor(Method, c("SpaXTalk", "PPR", "Expression", "Detection", "Pearson")))

print(ggplot(rankings, aes(gain, label, colour = Method, shape = Method)) +
  geom_vline(xintercept = 0, linetype = 3, colour = "#91A1AB") +
  geom_point(position = position_dodge(width = 0.65), size = 1.9) +
  scale_colour_manual(values = c(SpaXTalk = "#126B71", PPR = "#B56643", Expression = "#7867A3",
                                 Detection = "#898963", Pearson = "#397BB0"), name = NULL) +
  scale_shape_manual(values = c(16, 17, 15, 3, 1), name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1), limits = c(-0.2, 1.05)) +
  labs(x = "AUPRC − response prevalence", y = NULL) +
  guides(colour = guide_legend(nrow = 2), shape = guide_legend(nrow = 2)) +
  theme(axis.text.y = element_text(size = 8), legend.text = element_text(size = 7.3),
        legend.key.width = grid::unit(3, "mm"), panel.grid.major.y = element_blank()))
