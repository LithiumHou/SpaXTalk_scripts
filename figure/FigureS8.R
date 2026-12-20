# Supplementary Figure 8. Sensitivity of the developmental joint coefficients ----
library(ggplot2)
library(dplyr)
library(tidyr)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
# The panel tables for this figure retain the S7 prefix.
tables <- file.path(root, "mosta_figures/supp/tables")
read_table <- function(name) read.csv(file.path(tables, name))

theme_set(theme_minimal(base_size = 9.3) + theme(
  axis.text = element_text(size = 8.5, colour = "#283C4B"), axis.title = element_text(size = 9),
  legend.text = element_text(size = 8.5), legend.title = element_text(size = 8.5),
  strip.text = element_text(size = 9, face = "bold"), panel.grid.minor = element_blank(),
  panel.grid.major = element_blank(),
  legend.position = "bottom", legend.key.size = grid::unit(2.5, "mm"),
  legend.box.spacing = grid::unit(0.5, "mm"), legend.spacing.y = grid::unit(0, "mm"),
  panel.spacing = grid::unit(2, "mm"), plot.margin = margin(14, 12, 2, 4)))

pathway_labels <- c(FGF = "FGF → Sox2", WNT = "Wnt → Tcf7l2")
sections <- read_table("S5a_section_inventory.csv")$section
section_label <- function(x) gsub("_E", " · E", sub("S1$", "", x))

# S8a  Hypothesis eligibility across sections ----
d <- read_table("S7a_eligibility.csv")

print(ggplot(d, aes(day, series, fill = result)) +
  geom_tile(width = 0.9, height = 0.8, colour = "#C9D3DA", linewidth = 0.25) +
  facet_wrap(~id, nrow = 1, labeller = as_labeller(pathway_labels)) +
  scale_fill_manual(values = c(`No section` = "white", Untested = "#D9DFE5",
    Tested = "#BBD0E0", `q < 0.05` = "#2F6A84"), name = NULL) +
  scale_x_continuous(breaks = seq(9.5, 16.5), labels = function(x) paste0("E", x)) +
  labs(x = NULL, y = "Series") +
  theme(panel.grid = element_blank()))

# S8b  Pooling by section series and embryo ----
d <- read_table("S7b_pooling_sets.csv") |>
  mutate(label = factor(label, levels = rev(unique(label))))

print(ggplot(d, aes(g, label)) +
  geom_vline(xintercept = 0, colour = "#A5B3BF") +
  geom_segment(aes(x = g - 1.96 * se, xend = g + 1.96 * se, yend = label), colour = "#467FAE") +
  geom_point(size = 2, colour = "#315F7E") + facet_wrap(~id, ncol = 1, scales = "free_y") +
  labs(x = "Pooled coefficient (g)", y = NULL) +
  theme(panel.grid.major.y = element_blank()))

# S8c  Sensitivity to tied spatial distances ----
d <- read_table("S7c_tie_diagnostics.csv") |>
  mutate(section = factor(section, levels = sections))

print(ggplot(d, aes(y = section)) +
  geom_vline(xintercept = 0, colour = "#A5B3BF") +
  geom_segment(aes(x = g_random_min, xend = g_random_max, yend = section), linewidth = 1, colour = "#C3CDD5") +
  geom_point(aes(x = g_engine, colour = "Engine", shape = "Engine"), size = 1.8) +
  geom_point(aes(x = g_round_index, colour = "Rounded", shape = "Rounded"), size = 1.8) +
  facet_wrap(~id, scales = "free_x") +
  scale_y_discrete(labels = section_label) +
  scale_colour_manual(values = c(Engine = "#467FAE", Rounded = "#D55E00"),
    labels = c(Engine = "Original", Rounded = "Rounded distance"), name = NULL) +
  scale_shape_manual(values = c(Engine = 16, Rounded = 5), labels = c(Engine = "Original",
    Rounded = "Rounded distance"), name = NULL) +
  scale_x_continuous(breaks = c(-2, -1, 0, 1)) + labs(x = "Joint coefficient (g)", y = NULL) +
  theme(panel.grid.major.y = element_blank()))

# S8d  Sensitivity to neighbourhood radius and self inclusion ----
estimates <- read_table("S7d_selected_estimates.csv")

print(ggplot(estimates, aes(g, label, colour = setting, group = setting)) +
  geom_vline(xintercept = 0, colour = "#A5B3BF") +
  geom_errorbar(aes(xmin = g - 1.96 * se, xmax = g + 1.96 * se), orientation = "y", width = 0,
    position = position_dodge(width = 0.55), linewidth = 0.35) +
  geom_point(aes(shape = significant), position = position_dodge(width = 0.55), size = 1.7) +
  facet_wrap(~panel, nrow = 1, scales = "free") +
  scale_colour_manual(values = c(Original = "#3B6F94", `35 µm` = "#D55E00", `Self included` = "#009E73"),
    name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), labels = c(`FALSE` = "No", `TRUE` = "Yes"),
    name = "Reported significance") +
  labs(x = "Joint coefficient (g)", y = NULL) +
  theme(panel.grid.major.y = element_blank()))

# S8e  Cross-validation across sections ----
d <- read_table("S7e_cross_validation.csv") |>
  mutate(section = factor(section, levels = sections),
         "Δ deviance" = delta_dev, "Coactive (%)" = 100 * rel_improve_co) |>
  pivot_longer(c("Δ deviance", "Coactive (%)"), names_to = "metric", values_to = "value")

print(ggplot(d, aes(value, section, colour = id, shape = id)) +
  geom_vline(xintercept = 0, colour = "#A5B3BF") +
  geom_point(position = position_dodge(width = 0.4), size = 1.7) +
  facet_wrap(~metric, scales = "free_x", labeller = as_labeller(c(
    `Coactive (%)` = "Deviance gain\n(coactive, %)",
    `Δ deviance` = "Deviance gain\n(all receivers)"))) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 0.5),
    breaks = function(x) if (max(x) > 100) c(-200, 0, 200) else c(0, 40)) +
  scale_y_discrete(labels = section_label) +
  scale_colour_manual(values = c(FGF = "#329E9A", WNT = "#8465A6"), name = NULL) +
  scale_shape_manual(values = c(FGF = 16, WNT = 17), name = NULL) +
  labs(x = NULL, y = NULL) +
  theme(panel.spacing.x = grid::unit(5, "mm"), panel.grid.major.y = element_blank()))

# S8f  Observed and expected expression by input state ----
d <- read_table("S7f_four_state_values.csv") |>
  mutate(group = factor(group, levels = c("neither", "input 1 only", "input 2 only", "both")))
limit <- max(1, ceiling(max(abs(d$ratio), na.rm = TRUE)))

print(ggplot(d, aes(stage, group, fill = ratio)) +
  geom_tile(colour = "white", linewidth = 0.3) + geom_text(aes(label = mark), size = 3) +
  facet_wrap(~id, ncol = 1, labeller = as_labeller(pathway_labels)) +
  scale_y_discrete(labels = c(neither = "Neither", `input 1 only` = "Input 1", `input 2 only` = "Input 2", both = "Both")) +
  scale_fill_gradient2(low = "#2766A1", mid = "#FAFAF7", high = "#BD504B",
    limits = c(-limit, limit), na.value = "#D8DEE4",
    breaks = c(-2, -1, 0, 1, 2), labels = c("¼", "½", "1", "2", "4"),
    name = "Observed / expected", guide = guide_colourbar(title.position = "top",
      barwidth = grid::unit(30, "mm"), barheight = grid::unit(2, "mm"))) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank()))
