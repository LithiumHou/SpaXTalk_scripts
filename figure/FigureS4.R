# Supplementary Figure 4. MYB responses to LAMC1 and NRG1 ----
library(ggplot2)
library(dplyr)
library(patchwork)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
# The panel tables for this figure retain the S3 prefix.
tables <- file.path(root, "xenium_figures/supp/tables")
read_table <- function(name) read.csv(file.path(tables, name))

conditions <- c(HC = "#467FAE", ULCER = "#C18044", FISTULA = "#9873B1")
input_groups <- c("neither", "LAMC1 only", "NRG1 only", "both")
short_labels <- function(x) {
  x <- sub("Undifferentiated Epithelium", "Undiff. epith.", x)
  x <- sub("Squamous Epithelium", "Squamous epith.", x)
  x <- sub("Epithelium ", "Epith. ", x)
  x <- sub("Mature ", "M. ", x)
  sub("Enterocytes", "Enteroc.", x)
}
colour_bar <- guide_colourbar(title.position = "top", barwidth = grid::unit(30, "mm"),
                              barheight = grid::unit(2, "mm"))

theme_set(theme_minimal(base_size = 9.3) + theme(
  axis.text = element_text(size = 8.5, colour = "#283C4B"), axis.title = element_text(size = 9),
  legend.text = element_text(size = 8.5), legend.title = element_text(size = 8.5),
  strip.text = element_text(size = 9, face = "bold"), panel.grid.minor = element_blank(),
  panel.grid.major = element_blank(),
  legend.position = "bottom", legend.key.size = grid::unit(2.5, "mm"),
  legend.box.spacing = grid::unit(0.5, "mm"), legend.spacing.y = grid::unit(0, "mm"),
  panel.spacing = grid::unit(2, "mm"), plot.margin = margin(14, 12, 2, 4)))

# S4a  Joint coefficients for individual sections and the pooled estimate ----
d <- read_table("S3a_lead_estimates.csv") |> mutate(alias = factor(alias, rev(alias)))

print(ggplot(d, aes(g, alias, colour = condition)) +
  geom_vline(xintercept = 0, colour = "#9CABB6") +
  geom_segment(aes(x = lower, xend = upper, yend = alias), linewidth = 0.5) +
  geom_point(aes(shape = condition == "Pooled"), size = 2.1) +
  scale_colour_manual(values = c(conditions, Pooled = "#243C50"), labels = c(HC = "HC",
    ULCER = "UL", Pooled = "Pooled"), name = NULL) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") +
  labs(x = "Joint coefficient (g)", y = NULL) +
  theme(panel.grid.major.y = element_blank()))

# S4b  Pooled estimates for seven ligand combinations ----
d <- read_table("S3b_pooled_hypotheses.csv") |> mutate(label = factor(label, rev(label)))

print(ggplot(d, aes(all_g, label)) +
  geom_vline(xintercept = 0, colour = "#9CABB6") +
  geom_segment(aes(x = lower, xend = upper, yend = label), colour = "#718EA4") +
  geom_point(colour = "#315F7C", size = 2) +
  geom_text(aes(x = max(upper) + 0.2, label = note), size = 3, hjust = 0) +
  scale_x_continuous(expand = expansion(mult = c(0.05, 0.6))) +
  labs(x = "Pooled coefficient (g)", y = NULL) +
  theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(lineheight = 0.9)))

# S4c  Effects of section omission and pooling by condition ----
d <- read_table("S3c_dependence.csv") |> mutate(label = factor(label, rev(label)))

print(ggplot(d, aes(g, label, colour = kind)) +
  geom_vline(xintercept = 0, colour = "#9CABB6") +
  geom_segment(aes(x = g - 1.96 * se, xend = g + 1.96 * se, yend = label)) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = c(Omission = "#467FAE", Condition = "#C18044"), name = NULL) +
  labs(x = "Pooled coefficient (g)", y = NULL) +
  theme(panel.grid.major.y = element_blank()))

# S4d  Observed and expected MYB expression by input combination ----
d <- read_table("S3d_observed_expected.csv") |> mutate(group = factor(group, input_groups))
limit <- max(1, ceiling(max(abs(d$ratio[is.finite(d$ratio)]))))

print(ggplot(d, aes(alias, group, fill = ratio)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  geom_text(aes(label = mark), size = 3) +
  scale_fill_gradient2(low = "#2766A1", mid = "#FAFAF7", high = "#BD504B", limits = c(-limit, limit),
    name = "Observed / expected", breaks = c(-2, -1, 0, 1, 2), labels = c("¼", "½", "1", "2", "4"),
    na.value = "#D8DEE4", guide = colour_bar) +
  scale_y_discrete(labels = c(neither = "Neither", `LAMC1 only` = "LAMC1", `NRG1 only` = "NRG1", both = "Both")) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid = element_blank()))

# S4e  MYB expression by epithelial subtype ----
d <- read_table("S3e_subtype_summary.csv") |> mutate(activity = factor(activity, input_groups))
limit <- max(1, ceiling(max(abs(d$median), na.rm = TRUE)))

print(ggplot(d, aes(activity, level3, fill = median)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  geom_text(aes(label = mark), size = 3) +
  facet_wrap(~condition, nrow = 1, labeller = as_labeller(c(HC = "HC", ULCER = "UL"))) +
  scale_y_discrete(labels = short_labels) +
  scale_x_discrete(labels = c(neither = "N", `LAMC1 only` = "L", `NRG1 only` = "R", both = "B")) +
  scale_fill_gradient2(low = "#2766A1", mid = "#FAFAF7", high = "#BD504B",
    limits = c(-limit, limit), na.value = "#D8DEE4",
    breaks = c(-limit, 0, limit), name = "Median log₂(O/E)", guide = colour_bar) +
  labs(x = NULL, y = NULL) +
  theme(panel.grid = element_blank()))

# S4f  Cross-validation of the joint MYB model ----
d <- read_table("S3f_MYB_cross_validation.csv")

print(((ggplot(d, aes(100 * rel_improve_co, alias, colour = status)) +
  geom_vline(xintercept = 0, colour = "#9CABB6") +
  geom_segment(aes(x = 0, xend = 100 * rel_improve_co, yend = alias), linewidth = 0.4) +
  geom_point(size = 1.8) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 0.1), breaks = c(-5, 0, 50),
    expand = expansion(mult = c(0.08, 0.15))) +
  scale_colour_manual(values = c(nonsignificant = "#467FAE", unstable = "#C18044"),
    labels = c(nonsignificant = "Stable", unstable = "Unstable"), name = NULL) +
  labs(x = "Deviance gain\n(coactive, %)", y = NULL)) |
  (ggplot(d, aes(delta_dev, alias, colour = status)) +
  geom_vline(xintercept = 0, colour = "#9CABB6") +
  geom_segment(aes(x = 0, xend = delta_dev, yend = alias), linewidth = 0.4) +
  geom_point(size = 1.8) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 0.1), breaks = c(-3, 0, 10),
    expand = expansion(mult = c(0.08, 0.15))) +
  scale_colour_manual(values = c(nonsignificant = "#467FAE", unstable = "#C18044"),
    labels = c(nonsignificant = "Stable", unstable = "Unstable"), name = NULL) +
  labs(x = "Deviance gain\n(all receivers)", y = NULL) +
  theme(axis.text.y = element_blank()))) +
  plot_layout(guides = "collect", widths = c(1.2, 1)))
