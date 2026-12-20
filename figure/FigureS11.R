# Supplementary Figure 11. Sensitivity and support for joint EGFR inputs ----
library(ggplot2)
library(dplyr)
library(tidyr)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
# The panel tables for this figure retain the S10 prefix.
tables <- file.path(root, "crc_figures/supp/tables")
read_table <- function(name) read.csv(file.path(tables, name))

theme_set(theme_minimal(base_size = 9.3) + theme(
  axis.text = element_text(size = 8.5, colour = "#283C4B"), axis.title = element_text(size = 9),
  legend.text = element_text(size = 8.5), legend.title = element_text(size = 8.5),
  strip.text = element_text(size = 9, face = "bold"), panel.grid.minor = element_blank(),
  panel.grid.major = element_blank(),
  legend.position = "bottom", legend.key.size = grid::unit(2.5, "mm"),
  legend.box.spacing = grid::unit(0.5, "mm"), legend.spacing.y = grid::unit(0, "mm"),
  panel.spacing = grid::unit(2, "mm"), plot.margin = margin(14, 12, 2, 4)))

populations <- c(Tumor = "#426F92", Epithelium = "#B67D61")
resolution <- c(`8 um` = "8 µm", `16 um` = "16 µm", cellbin = "Cell")
dodge <- position_dodge(width = 0.5)

# S11a  EGFR ligand pairs tested for association with EGR1 ----
d <- read_table("S10a_exact_hypothesis_status.csv") |>
  mutate(res = factor(res, c("8 um", "16 um", "cellbin")))

print(ggplot(d, aes(res, label, fill = result)) + geom_tile(colour = "white", linewidth = 0.3) +
  facet_grid(cell_type ~ patient, labeller = labeller(cell_type = c(Epithelium = "Epi.", Tumor = "Tumor"))) +
  scale_x_discrete(labels = resolution) +
  scale_fill_manual(values = c(`Not exported` = "white", Untested = "#D9DFE5",
                               Tested = "#BBD0E0", `q < 0.05` = "#2F6A84"), name = NULL) +
  labs(x = NULL, y = NULL) + theme(strip.text.y = element_text(angle = 0), panel.grid = element_blank()))

# S11b  Sensitivity to the neighborhood settings in P1 ----
d <- read_table("S10b_P1_sensitivity.csv")

print(ggplot(d, aes(g, setting, colour = cell_type, group = cell_type)) + geom_vline(xintercept = 0, colour = "#A7B6C1") +
  geom_errorbar(aes(xmin = g - 1.96 * se, xmax = g + 1.96 * se), orientation = "y", width = 0, position = dodge) +
  geom_point(aes(shape = significant), position = dodge, size = 1.8) +
  scale_colour_manual(values = populations, labels = c(Tumor = "Tumor", Epithelium = "Epi."), name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), labels = c(`FALSE` = "No", `TRUE` = "Yes"), name = "q < 0.05") +
  labs(x = "Joint coefficient (g)", y = NULL) + theme(legend.box = "vertical", panel.grid.major.y = element_blank()))

# S11c  Pooled AREG and BTC estimates after omitting each patient ----
d <- read_table("S10c_leave_one_patient_out.csv")

print(ggplot(d, aes(g, label)) + geom_vline(xintercept = 0, colour = "#A7B6C1") +
  geom_segment(aes(x = g - 1.96 * se, xend = g + 1.96 * se, yend = label), colour = "#467FAE") +
  geom_point(aes(shape = left_out == "none"), size = 2.2, colour = "#315F7E") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") +
  labs(x = "Pooled Tumor coefficient (g)", y = NULL) + theme(panel.grid.major.y = element_blank()))

# S11d  Joint coefficients at different spatial resolutions ----
d <- read_table("S10d_resolution_status.csv") |>
  filter(status %in% c("significant", "nonsignificant")) |>
  mutate(res = factor(res, c("cellbin", "16 um", "8 um")))

print(ggplot(d, aes(g, res, colour = cell_type, group = cell_type)) +
  geom_vline(xintercept = 0, colour = "#A7B6C1") +
  geom_errorbar(aes(xmin = g - 1.96 * se, xmax = g + 1.96 * se), orientation = "y", width = 0, position = dodge) +
  geom_point(aes(shape = significant), position = dodge, size = 1.8) + facet_wrap(~patient, nrow = 1) +
  scale_colour_manual(values = populations, labels = c(Tumor = "Tumor", Epithelium = "Epi."), name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), labels = c(`FALSE` = "No", `TRUE` = "Yes"), name = "q < 0.05") +
  scale_y_discrete(labels = resolution, drop = FALSE) +
  labs(x = "Joint coefficient (g)", y = NULL) + theme(panel.grid.major.y = element_blank()))

# S11e  Change in held-out deviance for all and coactive receivers ----
d <- read_table("S10e_cross_validation.csv") |>
  mutate(`Δ deviance` = delta_dev, `Coactive (%)` = 100 * rel_improve_co) |>
  pivot_longer(c(`Δ deviance`, `Coactive (%)`), names_to = "metric", values_to = "value")

print(ggplot(d, aes(value, label, colour = cell_type)) + geom_vline(xintercept = 0, colour = "#A7B6C1") +
  geom_segment(aes(x = 0, xend = value, yend = label), linewidth = 0.4) + geom_point(size = 1.8) +
  facet_wrap(~metric, scales = "free_x", labeller = as_labeller(
    c(`Coactive (%)` = "Deviance gain\n(coactive, %)",
    `Δ deviance` = "Deviance gain\n(all receivers)"))) +
  scale_x_continuous(n.breaks = 3) +
  scale_colour_manual(values = populations, labels = c(Tumor = "Tumor", Epithelium = "Epi."), name = NULL) +
  labs(x = NULL, y = NULL) + theme(panel.grid.major.y = element_blank()))

# S11f  Number of bins in each AREG and BTC activity group ----
d <- read_table("S10f_four_state_support.csv") |>
  mutate(group = factor(group, c("neither", "AREG only", "BTC only", "both")))
colour_bar <- guide_colourbar(title.position = "top", barwidth = grid::unit(30, "mm"), barheight = grid::unit(2, "mm"))

print(ggplot(d, aes(group, label, fill = n_bins)) + geom_tile(colour = "white", linewidth = 0.3) +
  geom_tile(data = filter(d, n_bins < 100), fill = NA, colour = "#B45335", linewidth = 0.5) +
  geom_text(aes(label = text, colour = n_bins >= 10000), size = 3) +
  scale_colour_manual(values = c(`FALSE` = "#203B4D", `TRUE` = "white"), guide = "none") +
  scale_fill_gradient(low = "#F0F4F7", high = "#285E82", trans = "log1p", breaks = c(100, 1000, 10000),
    labels = scales::label_number(scale_cut = scales::cut_short_scale()), name = "Bins", guide = colour_bar) +
  scale_x_discrete(labels = c(neither = "Neither", `AREG only` = "AREG", `BTC only` = "BTC", both = "Both")) +
  labs(x = NULL, y = NULL) + theme(panel.grid = element_blank()))
