# Supplementary Figure 9. Tissue annotations and EGFR inputs in colorectal cancer ----
library(ggplot2)
library(dplyr)
library(tidyr)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
# The panel tables for this figure retain the S8 prefix.
tables <- file.path(root, "crc_figures/supp/tables")
results <- file.path(SPAX_DOWNSTREAM, "CRC_Fig6/data")
read_table <- function(name) read.csv(file.path(tables, name))
percent <- scales::label_percent(accuracy = 1)

theme_set(theme_minimal(base_size = 9.3) + theme(
  axis.text = element_text(size = 8.5, colour = "#283C4B"), axis.title = element_text(size = 9),
  legend.text = element_text(size = 8.5), legend.title = element_text(size = 8.5),
  strip.text = element_text(size = 9, face = "bold"), panel.grid.minor = element_blank(),
  panel.grid.major = element_blank(),
  legend.position = "bottom", legend.key.size = grid::unit(2.5, "mm"),
  legend.box.spacing = grid::unit(0.5, "mm"), legend.spacing.y = grid::unit(0, "mm"),
  panel.spacing = grid::unit(2, "mm"), plot.margin = margin(14, 12, 2, 4)))

# Coordinates of 16 µm bins relative to each section.
bins <- bind_rows(lapply(c("P1", "P2", "P5"), function(id) {
  readRDS(file.path(results, paste0("spatial16_", id, "CRC.rds"))) |>
    filter(total > 0) |>
    transmute(patient = id, px = x - min(x), py = y - min(y), annotation)
}))
bars <- distinct(bins, patient) |> slice_head(n = 1)

# S9a  Tumor and epithelial bins by patient ----
display <- read_table("S8a_inventory.csv") |>
  transmute(Patient = patient, Tumor = scales::comma(tumor), `Tumor both` = scales::comma(tumor_both),
            Epithelium = scales::comma(epithelium), `Epi. both` = scales::comma(epi_both),
            Paths = if_else(paths, "Available", "Not exported")) |>
  mutate(y = 4 - row_number()) |>
  pivot_longer(-y, names_to = "field", values_to = "value") |>
  mutate(x = match(field, unique(field)))
headers <- distinct(display, field, x)

print(ggplot(display, aes(x, y)) + geom_text(aes(label = value), size = 3.2) +
  geom_text(data = headers, aes(x, y = 4, label = field), inherit.aes = FALSE, size = 3.2, fontface = "bold") +
  coord_cartesian(xlim = c(0.4, 6.7), ylim = c(0.4, 4.7), expand = FALSE) + theme_void() +
  theme(plot.margin = margin(14, 3, 2, 3)))

# S9b  Cell type annotations ----
colours <- setNames(hcl.colors(n_distinct(bins$annotation), "Dark 3"), sort(unique(bins$annotation)))
colours[c("Tumor", "Epithelium", "Unassigned")] <- c("#426F92", "#B67D61", "#CCD4DA")

print(ggplot(bins, aes(px, py, fill = annotation)) + geom_tile(width = 16, height = 16) +
  geom_segment(data = bars, aes(x = 100, xend = 1100, y = -200, yend = -200), inherit.aes = FALSE, linewidth = 0.5) +
  geom_text(data = bars, aes(x = 600, y = -500, label = "1 mm"), inherit.aes = FALSE, size = 3) +
  facet_wrap(~patient, nrow = 1) + coord_equal(clip = "off") + scale_fill_manual(values = colours, name = NULL) +
  guides(fill = guide_legend(ncol = 4, byrow = TRUE)) + labs(x = NULL, y = NULL) +
  theme(axis.text = element_blank(), panel.grid = element_blank()))

# S9c  Agreement of the underlying 8 µm annotations ----
d <- read_table("S8c_label_support.csv") |>
  mutate(support = factor(support, c("None", "≤25%", "25–50%", "50–75%", ">75%"))) |>
  count(patient, support, wt = n, .drop = FALSE) |>
  mutate(fraction = n / sum(n), .by = patient)

print(ggplot(d, aes(patient, fraction, fill = support)) + geom_col(width = 0.65, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = c(None = "#D9E0E5", `≤25%` = "#D1E3EE", `25–50%` = "#95BAD1",
                               `50–75%` = "#548CAD", `>75%` = "#235C7D"),
    name = "Annotation agreement") + scale_y_continuous(labels = percent, expand = expansion(0)) +
  guides(fill = guide_legend(ncol = 3, byrow = TRUE, title.position = "top")) + labs(x = NULL, y = "Bin fraction") +
  theme(panel.grid.major.x = element_blank()))

# S9d  Gene detection and expression by patient and cell type ----
d <- read_table("S8d_expression_availability.csv")
colour_bar <- guide_colourbar(title.position = "top", barwidth = grid::unit(30, "mm"), barheight = grid::unit(2, "mm"))

print(ggplot(d, aes(gene, label, size = detected, colour = mean_cp10k)) + geom_point() +
  scale_size_area(max_size = 5.5, breaks = c(0.1, 0.5, 1), labels = percent, name = "Detected") +
  scale_colour_viridis_c(option = "C", trans = "log1p", limits = c(0, max(d$mean_cp10k)),
    breaks = c(0, 0.5, 1) * max(d$mean_cp10k), labels = scales::label_number(accuracy = 0.1),
    name = "Mean CP10K", guide = colour_bar) +
  labs(x = NULL, y = NULL) + theme(legend.box = "vertical", panel.grid.major.x = element_blank()))

# S9e  EREG input fidelity among tumor bins receiving both AREG and BTC ----
receivers <- read_table("S8e_spatial_EREG_fidelity.csv")
fidelity_bar <- guide_colourbar(title.position = "top", barwidth = grid::unit(45, "mm"), barheight = grid::unit(2, "mm"))

print(ggplot(bins, aes(px, py)) + geom_tile(fill = "#E3E7EB", width = 16, height = 16) +
  geom_point(data = receivers, aes(colour = ereg_fidelity), size = 0.45, stroke = 0) +
  geom_segment(data = bars, aes(x = 100, xend = 1100, y = -200, yend = -200), inherit.aes = FALSE, linewidth = 0.45) +
  geom_text(data = bars, aes(x = 600, y = -500, label = "1 mm"), inherit.aes = FALSE, size = 3) +
  facet_wrap(~patient, nrow = 1) + coord_equal(clip = "off") +
  scale_colour_gradientn(colours = c("#5E3C99", "#25828C", "#E69F00"), limits = c(0, 1),
    breaks = c(0, 0.5, 1), labels = percent, name = "EREG → EGFR input fidelity", guide = fidelity_bar) +
  labs(x = NULL, y = NULL) + theme(axis.text = element_blank(), panel.grid = element_blank()))
