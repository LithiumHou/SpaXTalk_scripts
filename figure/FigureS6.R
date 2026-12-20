# Supplementary Figure 6. MOSTA sections and response gene expression ----
library(ggplot2)
library(dplyr)
library(tidyr)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
# The panel tables for this figure retain the S5 prefix.
tables <- file.path(root, "mosta_figures/supp/tables")
results <- file.path(SPAX_DOWNSTREAM, "MOSTA_Fig5/data")
read_table <- function(name) read.csv(file.path(tables, name))

theme_set(theme_minimal(base_size = 9.3) + theme(
  axis.text = element_text(size = 8.5, colour = "#283C4B"), axis.title = element_text(size = 9),
  legend.text = element_text(size = 8.5), legend.title = element_text(size = 8.5),
  strip.text = element_text(size = 9, face = "bold"), panel.grid.minor = element_blank(),
  panel.grid.major = element_blank(),
  legend.position = "bottom", legend.key.size = grid::unit(2.5, "mm"),
  legend.box.spacing = grid::unit(0.5, "mm"), legend.spacing.y = grid::unit(0, "mm"),
  panel.spacing = grid::unit(2, "mm"), plot.margin = margin(14, 12, 2, 4)))

# S6a  Brain and whole-section bin counts by series ----
d <- read_table("S5a_section_inventory.csv")

print(d |> pivot_longer(c(Total, Brain), names_to = "domain", values_to = "bins") |>
  mutate(domain = factor(domain, levels = c("Total", "Brain")), label = factor(label,
    levels = rev(unique(label)))) |>
  ggplot(aes(bins, label, fill = domain)) + geom_col(position = "identity", width = 0.65) +
  facet_wrap(~series, nrow = 1, scales = "free_y", labeller = as_labeller(c(A = "Series A", B = "Series B"))) +
  scale_fill_manual(values = c(Total = "#D8DFE5", Brain = "#4477AA"), name = NULL) +
  scale_x_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale()), n.breaks = 3) +
  labs(x = "25-µm bins", y = NULL) +
  theme(panel.grid.major.y = element_blank()))

# S6b  Brain annotations and fields of view ----
boxes <- read_table("S5b_crop_bounds.csv")
d <- bind_rows(lapply(boxes$section, function(section) {
  readRDS(file.path(results, paste0("spatial_", section, ".rds"))) |>
    transmute(stage = sub("_.*", "", section), px = gx - min(gx), py = gy - min(gy),
              domain = if_else(annotation == "Brain", "Brain", "Other annotated"))
}))
colours <- c(Brain = "#4477AA", "Other annotated" = "#D7DFE6")
bars <- distinct(d, stage) |> slice_head(n = 1)

print(ggplot(d, aes(px, py, fill = domain)) +
  geom_tile(width = 25, height = 25) +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), inherit.aes = FALSE,
    fill = NA, colour = "#263C4E", linewidth = 0.3) +
  geom_segment(data = bars, aes(x = 100, xend = 1100, y = -250, yend = -250),
    inherit.aes = FALSE, linewidth = 0.5) +
  geom_text(data = bars, aes(x = 600, y = -650, label = "1 mm"), inherit.aes = FALSE, size = 3) +
  facet_wrap(~stage, nrow = 1) + coord_equal(clip = "off") + scale_fill_manual(values = colours, name = NULL) +
  guides(fill = guide_legend(nrow = 1)) + labs(x = NULL, y = NULL) +
  theme(axis.text = element_blank(), panel.grid = element_blank()))

# S6c  Sox2 and Tcf7l2 detection and abundance in brain bins ----
d <- read_table("S5c_response_availability.csv")

print(ggplot(d, aes(day, series, size = detection, colour = mean_cp10k)) +
  geom_point() + facet_wrap(~gene, ncol = 1) +
  scale_size_area(max_size = 4.5, breaks = c(0.1, 0.5, 1),
    labels = scales::label_percent(accuracy = 1), name = "Detected", guide = guide_legend(order = 2)) +
  scale_colour_viridis_c(option = "C", name = "Mean CP10K", guide = guide_colourbar(order = 1, title.position = "top",
      barwidth = grid::unit(30, "mm"), barheight = grid::unit(2, "mm"))) +
  scale_x_continuous(breaks = c(9.5, 12.5, 16.5), labels = c("E9.5", "E12.5", "E16.5")) +
  labs(x = NULL, y = "Series") +
  theme(legend.box = "vertical", panel.grid = element_blank()))

# S6d  Pathway profiles for hypotheses tested at every stage ----
d <- read_table("S5d_matched_pathway_profiles.csv")

print(d |> transmute(day, pathway, `z > 1.96` = 100 * pos / n, `z < −1.96` = -100 * neg / n) |>
  pivot_longer(starts_with("z"), names_to = "direction", values_to = "percent") |>
  ggplot(aes(day, percent, fill = direction)) + geom_area(position = "identity", alpha = 0.85) +
  geom_hline(yintercept = 0, colour = "#8799A6", linewidth = 0.25) + facet_wrap(~pathway, ncol = 2) +
  scale_fill_manual(values = c(`z > 1.96` = "#C16B63", `z < −1.96` = "#467FAE"), name = NULL) +
  scale_x_continuous(breaks = c(10.5, 13.5, 16.5), labels = c("E10.5", "E13.5", "E16.5")) +
  scale_y_continuous(limits = c(-12, 12), breaks = c(-10, 0, 10), labels = abs) +
  labs(x = NULL, y = "Hypotheses (%)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank()))
