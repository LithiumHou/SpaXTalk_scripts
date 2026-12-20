# Supplementary Figure 5. Pathway specificity and CXCR4 inputs ----
library(ggplot2)
library(dplyr)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
# The panel tables for this figure retain the S4 prefix.
tables <- file.path(root, "xenium_figures/supp/tables")
read_table <- function(name) read.csv(file.path(tables, name))

percent <- scales::label_percent(accuracy = 1)
conditions <- c(HC = "#467FAE", ULCER = "#C18044", FISTULA = "#9873B1")
colour_bar <- guide_colourbar(title.position = "top", barwidth = grid::unit(35, "mm"),
                              barheight = grid::unit(2, "mm"))

theme_set(theme_minimal(base_size = 9.3) + theme(
  axis.text = element_text(size = 8.5, colour = "#283C4B"), axis.title = element_text(size = 9),
  legend.text = element_text(size = 8.5), legend.title = element_text(size = 8.5),
  strip.text = element_text(size = 9, face = "bold"), panel.grid.minor = element_blank(),
  panel.grid.major = element_blank(),
  legend.position = "bottom", legend.key.size = grid::unit(2.5, "mm"),
  legend.box.spacing = grid::unit(0.5, "mm"), legend.spacing.y = grid::unit(0, "mm"),
  panel.spacing = grid::unit(2, "mm"), plot.margin = margin(14, 12, 2, 4)))

# S5a  Rankings by communication strength and total PRS ----
d <- read_table("S4a_LR_rankings.csv")

print(ggplot(d, aes(ccc_rank_common_lr_set, prs_rank_common_lr_set)) +
  geom_abline(slope = 1, intercept = 0, colour = "#D3DBE2") +
  geom_point(size = 0.7, colour = "#5B7E9B", alpha = 0.7) +
  labs(x = "CCC rank", y = "Total PRS rank") +
  theme(panel.grid.minor = element_blank()))

# S5b  Specificity for a ligand–receptor pair or a ligand ----
d <- read_table("S4b_complete_specificities.csv")

print(ggplot(d, aes(specificity_lr, specificity_ligand)) +
  geom_abline(slope = 1, intercept = 0, colour = "#B8C4CD") +
  geom_point(aes(size = weight), colour = "#467FAE", alpha = 0.3) +
  scale_size_area(max_size = 3, guide = "none") +
  scale_x_continuous(labels = percent, breaks = c(0, 0.5, 1)) +
  scale_y_continuous(labels = percent, breaks = c(0, 0.5, 1)) +
  labs(x = "Fixed-LR specificity", y = "Fixed-ligand specificity"))

# S5c  Pathway contributions to shared responses ----
d <- read_table("S4c_displayed_family_fidelities.csv")

print(ggplot(d, aes(context, family, fill = fidelity)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_x_discrete(labels = c(`Epi. HIF1A` = "Epi.\nHIF1A", `Epi. ATF4` = "Epi.\nATF4", `Epi. ARHGAP35` = "Epi.\nARHGAP35",
    `Mac. UL2` = "Mac. UL I\nATF4", `Mac. UL6` = "Mac. UL II\nATF4")) +
  scale_fill_viridis_c(labels = percent, name = "Family fidelity", limits = c(0, 1), guide = colour_bar) +
  labs(x = NULL, y = NULL) +
  theme(panel.grid = element_blank()))

# S5d  Numbers of active cells and pathway strengths ----
d <- read_table("S4d_route_support.csv")

print(ggplot(d, aes(tf, label)) +
  geom_tile(fill = "#F0F3F5", colour = "white", linewidth = 0.2) +
  geom_point(data = filter(d, is.finite(weight)), aes(size = n_active, fill = weight),
    shape = 21, colour = "#496172", stroke = 0.2) +
  facet_wrap(~context, nrow = 1, scales = "free",
    labeller = as_labeller(c(Epithelium = "Epithelium · UL II", `Mac. UL2` = "Mac. · UL I", `Mac. UL6` = "Mac. · UL II"))) +
  scale_y_discrete(labels = function(x) gsub("=", "–", x)) +
  scale_fill_viridis_c(trans = "log1p", option = "C", breaks = c(0, 1, 10, 100, 1000),
    labels = scales::label_number(scale_cut = scales::cut_short_scale()), name = "PRS",
    guide = guide_colourbar(title.position = "top",
      barwidth = grid::unit(30, "mm"), barheight = grid::unit(2, "mm"))) +
  scale_size_area(max_size = 4.5, breaks = c(10, 100, 1000), name = "Active cells") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank()))

# S5e  MIF input fidelity across sections ----
d <- read_table("S4e_cohort_receptor_fidelity.csv")

print(ggplot(d, aes(total, fidelity, colour = condition)) +
  geom_point(size = 2) +
  geom_point(data = filter(d, alias %in% c("UL2", "UL6")), shape = 21, fill = "white",
    colour = "#1F3445", size = 2.8) +
  scale_colour_manual(values = conditions, labels = c(HC = "HC", ULCER = "UL", FISTULA = "FI"), name = NULL) +
  scale_x_log10() +
  scale_y_continuous(labels = percent) +
  labs(x = "Mean CXCR4 CCC", y = "MIF input fidelity"))

# S5f  Maximum sender fidelity for MIF and CXCL12 ----
d <- read_table("S4f_leading_sender_fidelity.csv")

print(ggplot(d, aes(leading, colour = ligand, linetype = section)) + stat_ecdf(linewidth = 0.6, pad = TRUE) +
  scale_colour_manual(values = c(MIF = "#9A648B", CXCL12 = "#268F88"), name = NULL) +
  scale_linetype_manual(values = c(UL2 = "solid", UL6 = "longdash"),
    labels = c(UL2 = "UL I", UL6 = "UL II"), name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = percent) +
  scale_y_continuous(labels = percent) +
  coord_cartesian(xlim = c(0, 1)) +
  labs(x = "Maximum sender fidelity", y = "Receiver fraction") +
  theme(legend.box = "vertical"))
