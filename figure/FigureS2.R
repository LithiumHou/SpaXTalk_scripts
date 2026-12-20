# Supplementary Figure 2. Tissue context and gene expression in Crohn’s disease ----
library(ggplot2)
library(dplyr)
library(tidyr)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
# The panel tables for this figure retain the S1 prefix.
tables <- file.path(root, "xenium_figures/supp/tables")
results <- file.path(SPAX_DOWNSTREAM, "data")
read_table <- function(name) read.csv(file.path(tables, name))

percent <- scales::label_percent(accuracy = 1)
short_labels <- function(x) {
  x <- sub("Undifferentiated Epithelium", "Undiff. epith.", x)
  x <- sub("Squamous Epithelium", "Squamous epith.", x)
  x <- sub("Epithelium ", "Epith. ", x)
  x <- sub("Mature ", "M. ", x)
  sub("Enterocytes", "Enteroc.", x)
}
colour_bar <- guide_colourbar(order = 2, title.position = "top",
                              barwidth = grid::unit(30, "mm"), barheight = grid::unit(2, "mm"))

theme_set(theme_minimal(base_size = 9.3) + theme(
  axis.text = element_text(size = 8.5, colour = "#283C4B"), axis.title = element_text(size = 9),
  legend.text = element_text(size = 8.5), legend.title = element_text(size = 8.5),
  strip.text = element_text(size = 9, face = "bold"), panel.grid.minor = element_blank(),
  panel.grid.major = element_blank(),
  legend.position = "bottom", legend.key.size = grid::unit(2.5, "mm"),
  legend.box.spacing = grid::unit(0.5, "mm"), legend.spacing.y = grid::unit(0, "mm"),
  panel.spacing = grid::unit(2, "mm"), plot.margin = margin(14, 12, 2, 4)))

# S2a  Sections and available results by condition ----
fields <- c("Section", "Cells", "MYB", "Map", "PRS")
d <- read_table("S1a_inventory.csv") |>
  mutate(condition = factor(condition, c("HC", "ULCER", "FISTULA"))) |>
  select(condition, y, Section = label, Cells, MYB, Map, PRS) |>
  pivot_longer(all_of(fields), names_to = "field", values_to = "value") |>
  mutate(x = match(field, fields))
headers <- expand_grid(condition = unique(d$condition), x = 1:5) |>
  mutate(label = c("Section", "Cells", "MYB fit", "Maps", "Paths")[x])

print(ggplot(d, aes(x, y)) +
  geom_text(aes(label = value), size = 3, colour = "#283C4B") +
  geom_text(data = headers, aes(x, y = 9, label = label), inherit.aes = FALSE, size = 3, fontface = "bold") +
  facet_wrap(~condition, nrow = 1, labeller = as_labeller(c(HC = "HC", ULCER = "UL", FISTULA = "FI"))) +
  coord_cartesian(xlim = c(0.4, 5.5), ylim = c(0, 9.7), expand = FALSE) +
  theme_void(base_size = 9) +
  theme(strip.text = element_text(size = 9, face = "bold"), plot.margin = margin(14, 2, 1, 2)))

# S2b  Cell annotations in three intestinal sections ----
maps <- readRDS(file.path(results, "xenium5k_epithelium_spatial.rds"))$cross
cells <- list(HC5 = maps$RUN1_SLIDE2_S7, UL2 = readRDS(file.path(results, "xenium5k_macrophage_spatial.rds"))$d,
              UL6 = maps$RUN3_SLIDE1_S2)
d <- bind_rows(lapply(cells, attr, "cells_all"), .id = "alias") |>
  mutate(alias = factor(alias, names(cells))) |>
  group_by(alias) |> transmute(x = x - min(x), y = y - min(y), level0 = annotation) |> ungroup()
windows <- read.csv(file.path(root, "xenium_figures/inputs/spatial_windows.csv")) |>
  mutate(alias = factor(alias, names(cells)))
bars <- slice_head(d, n = 1) |> select(alias)
colours <- c(Epithelium = "#B67D61", Fibroblasts = "#228833", Macrophages = "#009E73",
             Endothelium = "#9467BD", "B-Cells" = "#CCBB44", "T-Cells" = "#CC3311",
             Plasma = "#EE77AA", DCs = "#663300", Neutrophils = "#777777", Mast = "#33BBEE",
             Pericytes = "#AA3377", Glia = "#332288", Neurons = "#999933", Muscularis = "#882255",
             Lymphatics = "#44AA99", Unassigned = "#CCD4DA")

print(ggplot(d, aes(x, y, colour = level0)) +
  geom_point(size = 0.18, stroke = 0) +
  geom_rect(data = windows,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
    fill = NA, colour = "#203C50", linewidth = 0.35) +
  geom_segment(data = bars, aes(x = 150, xend = 1150, y = -250, yend = -250),
    inherit.aes = FALSE, colour = "#273C4A") +
  geom_text(data = bars, aes(x = 650, y = -570, label = "1 mm"), inherit.aes = FALSE,
    colour = "#273C4A", size = 3) +
  facet_wrap(~alias, nrow = 1, labeller = as_labeller(c(HC5 = "HC", UL2 = "UL I", UL6 = "UL II"))) +
  scale_colour_manual(values = colours, name = NULL) +
  coord_equal(clip = "off") +
  guides(colour = guide_legend(nrow = 3, byrow = TRUE, override.aes = list(size = 2))) +
  labs(x = NULL, y = NULL) +
  theme(axis.text = element_blank(), panel.grid = element_blank()))

# S2c  MYB detection by epithelial subtype ----
d <- read_table("S1c_MYB_detection.csv")

print(ggplot(d, aes(alias, level3, size = detected, colour = mean_log)) +
  geom_point() +
  scale_y_discrete(labels = short_labels) +
  scale_size_area(max_size = 3.3, breaks = c(0.1, 0.5, 1), labels = percent, name = "Detected",
    guide = guide_legend(order = 3)) +
  scale_colour_viridis_c(option = "C", name = "Mean log1p(CP10K)", guide = colour_bar) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    legend.box = "vertical", panel.grid.major.x = element_blank()))

# S2d  MIF, CXCL12, CXCR4 and ATF4 expression ----
d <- read_table("S1d_molecular_availability.csv")

print(ggplot(d, aes(gene, population, size = detected, colour = mean_cp10k)) +
  geom_point() +
  facet_wrap(~alias, ncol = 1, labeller = as_labeller(c(UL2 = "UL I", UL6 = "UL II"))) +
  scale_size_area(max_size = 5, breaks = c(0.1, 0.5, 1), labels = percent, name = "Detected",
    guide = guide_legend(order = 1)) +
  scale_colour_viridis_c(option = "C", trans = "log1p", breaks = c(0, 5, 50),
    name = "Mean CP10K", guide = colour_bar) +
  labs(x = NULL, y = NULL) +
  theme(legend.box = "vertical", panel.grid = element_blank()))

# S2e  Epithelial subtypes by input combination ----
d <- read_table("S1e_subtype_composition.csv") |>
  mutate(activity = factor(activity, c("neither", "input 1 only", "input 2 only", "both")))

print(ggplot(d, aes(activity, level3, fill = fraction)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  facet_wrap(~alias, labeller = as_labeller(c(HC5 = "HC", UL6 = "UL"))) +
  scale_y_discrete(labels = short_labels) +
  scale_x_discrete(labels = c(neither = "Neither", `input 1 only` = "LAMC1", `input 2 only` = "NRG1",
    both = "Both")) +
  scale_fill_viridis_c(option = "D", breaks = c(0, 0.2, 0.4), labels = percent,
    name = "Subtype fraction", guide = colour_bar) +
  labs(x = NULL, y = NULL) +
  theme(panel.grid = element_blank()))
