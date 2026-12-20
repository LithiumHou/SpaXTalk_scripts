# Supplementary Figure 3. Epithelial inputs and their cellular sources ----
library(ggplot2)
library(dplyr)
library(patchwork)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
# The panel tables for this figure retain the S2 prefix.
tables <- file.path(root, "xenium_figures/supp/tables")
read_table <- function(name) read.csv(file.path(tables, name))

percent <- scales::label_percent(accuracy = 1)
sections <- read_table("S1a_inventory.csv")$alias
short_labels <- function(x) sub("Myofibroblasts", "Myofib.", sub("^Fib: ", "", x))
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

# S3a  Epithelial receivers of LAMC1 and NRG1 ----
d <- read_table("S2a_coverage.csv") |> mutate(alias = factor(alias, sections))

print(ggplot(d, aes(alias)) +
  geom_col(aes(y = active / n, fill = "Either"), width = 0.7) +
  geom_col(aes(y = coactive / n, fill = "Both"), width = 0.7) +
  geom_point(data = filter(d, status == "unstable"), aes(y = coactive / n),
    shape = 1, size = 2.4, colour = "#C18044") +
  geom_text(aes(y = active / n, label = scales::comma(coactive)), vjust = -0.4, size = 3) +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0, 0.25))) +
  scale_fill_manual(values = c(Either = "#C7D2DB", Both = "#297F87"), breaks = c("Either", "Both"), name = NULL) +
  labs(x = NULL, y = "Receiver fraction") +
  theme(panel.grid.major.x = element_blank()))

# S3b  Sender populations across sections ----
d <- read_table("S2b_stable_source_fractions.csv") |>
  mutate(alias = factor(alias, c(sections, "HC mean", "UL mean")))

print(ggplot(d, aes(alias, sender_label, fill = fraction)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  facet_wrap(~lr, nrow = 1, labeller = as_labeller(function(x) gsub("=", " → ", x))) +
  scale_fill_viridis_c(limits = c(0, 1), labels = percent, name = "Sender-population fidelity",
    guide = colour_bar) +
  scale_y_discrete(labels = short_labels) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1), panel.grid = element_blank()))

# S3c  NRG1 supplied by cells expressing both ligands ----
d <- read_table("S2c_spatial_dual_sources.csv")
background <- read.csv(file.path(root, "xenium_figures/main/Figure3/tables/Figure3G_background.csv")) |>
  select(alias, px = x, py = y)
bars <- slice_head(d, n = 1) |> select(alias)

print(ggplot(d, aes(px, py)) +
  annotate("rect", xmin = 0, xmax = 600, ymin = 0, ymax = 600, fill = "#F6F8FA",
    colour = "#BCC8D1", linewidth = 0.25) +
  geom_point(data = background, colour = "#D2DAE1", size = 0.3, stroke = 0) +
  geom_point(aes(colour = fraction), size = 0.85, stroke = 0) +
  geom_segment(data = bars, aes(x = 25, xend = 125, y = -25, yend = -25), inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = bars, aes(x = 25, y = -65, label = "100 µm"), inherit.aes = FALSE, size = 3, hjust = 0) +
  facet_wrap(~alias, nrow = 1, labeller = as_labeller(c(HC5 = "HC", UL6 = "UL"))) +
  scale_colour_gradientn(colours = c("#5E3C99", "#25828C", "#E69F00"), limits = c(0, 1),
    breaks = c(0, 0.5, 1), labels = percent, name = "NRG1 from LAMC1+/NRG1+ senders", guide = colour_bar) +
  coord_equal(xlim = c(0, 600), ylim = c(-90, 600), expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme(axis.text = element_blank(), panel.grid = element_blank(), panel.spacing = grid::unit(1, "mm")))

# S3d  Stromal 2 enrichment at three cutoffs ----
d <- read_table("S2d_cutoff_sensitivity.csv") |> mutate(alias = factor(alias, sections))

print(ggplot(d, aes(log2_enrichment, alias, colour = cutoff)) +
  geom_vline(xintercept = 0, colour = "#A7B5C0") +
  geom_line(aes(group = alias), colour = "#C1CBD3", linewidth = 0.5) +
  geom_point(size = 1.8) +
  scale_colour_manual(values = c("#0072B2", "#009E73", "#D55E00"), name = "Strongest group") +
  labs(x = "Stromal 2 enrichment (log2)", y = NULL) +
  theme(panel.grid.major.y = element_blank()))

# S3e  Laminin and NRG1 input correlations and overlap ----
d <- read_table("S2e_CCC_correlations.csv") |> mutate(alias = factor(alias, sections))
overlaps <- read_table("S2e_pair_overlap.csv")

print((ggplot(d, aes(alias, comparison, fill = spearman)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  scale_y_discrete(labels = c(
    `cross-family (LAMC1 vs NRG1 on ITGB4)` = "LAMC1 / NRG1",
    `gamma1 vs laminin-332 (LAMC1 vs LAMC2 on ITGB4)` = "LAMC1 / LAMC2",
    `same ligand (LAMB3 vs LAMC2 on ITGB4)` = "LAMB3 / LAMC2",
    `same receptor (LAMC1 on ITGB4 vs ITGA6)` = "LAMC1 · receptors",
    `same receptor (NRG1 on ITGB4 vs ITGA6)` = "NRG1 · receptors")) +
  scale_fill_gradient2(low = "#2766A1", mid = "#F5F6F5", high = "#B45332",
    limits = c(-1, 1), name = "Spearman ρ", guide = guide_colourbar(title.position = "top",
      barwidth = grid::unit(30, "mm"), barheight = grid::unit(2, "mm"))) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid = element_blank())) |
  (ggplot(overlaps, aes(cross, matrix, fill = n)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = if_else(n >= 1000, paste0(round(n / 1000, 1), "k"), as.character(n))), size = 3) +
  facet_wrap(~alias, nrow = 1, labeller = as_labeller(c(HC5 = "HC", UL6 = "UL"))) +
  scale_fill_gradient(low = "#F1F4F6", high = "#9AB3C6", trans = "log1p", guide = "none") +
  scale_x_discrete(labels = c(`FALSE` = "No", `TRUE` = "Yes")) +
  scale_y_discrete(labels = c(`FALSE` = "No", `TRUE` = "Yes")) +
  labs(x = "LAMC1 / NRG1", y = "LAMB3 / LAMC2") +
  theme(panel.grid = element_blank())) + plot_layout(widths = c(2, 1)))
