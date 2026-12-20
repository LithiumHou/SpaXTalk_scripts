# Supplementary Figure 7. Wnt sources and responses in the developing mouse brain ----
library(ggplot2)
library(dplyr)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
# The panel tables for this figure retain the S6 prefix.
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

bounds <- read.csv(file.path(root, "mosta_figures/main/tables/Figure5EF_crop_bounds.csv"))
bins <- bind_rows(lapply(bounds$section, function(section) {
  readRDS(file.path(results, paste0("spatial_", section, ".rds"))) |>
    transmute(section, stage = sub("_.*", "", section), cell, gx, gy, x, y, annotation,
              n_Wnt7b, n_Wnt5b, n_Fzd1,
              coactive = WNT_co, contribution = WNT_l2)
}))
brain <- bins |>
  filter(annotation == "Brain") |>
  left_join(bounds, by = "section") |>
  filter(between(gx, xmin, xmax), between(gy, ymin, ymax)) |>
  mutate(px = gx - dx, py = gy - dy)
contribution_colours <- c("≤−0.1" = "#0072B2", "−0.1 to −0.01" = "#009E73", ">−0.01" = "#E69F00")

# For S7c–d, normalize each ligand’s sender weights before measuring overlap.
overlap <- bind_rows(lapply(split(bins, bins$section), function(d) {
  receivers <- which(d$annotation == "Brain" & d$coactive)
  score <- vapply(receivers, function(i) {
    distance2 <- (d$x - d$x[i])^2 + (d$y - d$y[i])^2
    distance2[i] <- Inf
    near <- which(distance2 <= 50^2)
    kernel <- exp(-distance2[near] / 25^2)
    kernel <- kernel / sum(kernel)
    w7 <- d$n_Wnt7b[near] * kernel * d$n_Fzd1[i]
    w5 <- d$n_Wnt5b[near] * kernel * d$n_Fzd1[i]
    sum(pmin(w7 / sum(w7), w5 / sum(w5)))
  }, numeric(1))
  tibble(section = d$section[1], stage = d$stage[1], receiver = d$cell[receivers], overlap = score)
}))

# S7a  Joint contribution of Wnt7b and Wnt5b to Tcf7l2 expression ----
d <- brain |>
  mutate(band = cut(contribution, c(-Inf, -0.1, -0.01, 0), labels = names(contribution_colours)))
bars <- distinct(d, stage) |> slice_head(n = 1)

print(ggplot(d, aes(px, py)) +
  geom_tile(fill = "#E3E7EB", width = 25, height = 25) +
  geom_tile(data = filter(d, coactive), aes(fill = band), width = 25, height = 25) +
  geom_segment(data = bars, aes(x = -1400, xend = -900, y = -2200, yend = -2200),
    inherit.aes = FALSE, linewidth = 0.45) +
  geom_text(data = bars, aes(x = -1150, y = -2450, label = "500 µm"), inherit.aes = FALSE, size = 3) +
  facet_wrap(~stage, nrow = 1) + coord_equal(clip = "off") +
  scale_fill_manual(values = contribution_colours,
    name = "Tcf7l2 joint contribution (log₂)", drop = FALSE, guide = guide_legend(nrow = 1,
    title.position = "top")) +
  labs(x = NULL, y = NULL) +
  theme(axis.text = element_blank(), panel.grid = element_blank()))

# S7b  Wnt sources and receivers in three local neighbourhoods ----
boxes <- read_table("S6b_box.csv")
d <- bins |>
  inner_join(boxes, by = "section") |>
  filter(between(gx, xmin - 50, xmax + 50), between(gy, ymin - 50, ymax + 50)) |>
  mutate(px = gx - xmin, py = gy - ymin)
bars <- distinct(d, stage) |> slice_head(n = 1)
receivers <- read_table("S6b_receivers.csv")
sources <- read_table("S6b_sources.csv")

# Offset parallel edges so that both ligand inputs remain visible.
edges <- read_table("S6b_edges.csv") |>
  mutate(dx = rx - sx, dy = ry - sy, length = sqrt(dx^2 + dy^2),
         offset = if_else(ligand == "Wnt7b", -1.5, 1.5),
         sx = sx - offset * dy / length, sy = sy + offset * dx / length,
         rx = rx - offset * dy / length, ry = ry + offset * dx / length)

print(ggplot(d, aes(px, py)) + geom_point(colour = "#DCE2E7", size = 0.5) +
  geom_segment(data = edges, aes(x = sx, y = sy, xend = rx, yend = ry, colour = ligand,
    linewidth = fraction), inherit.aes = FALSE, alpha = 0.8, show.legend = c(colour = FALSE, linewidth = TRUE)) +
  geom_point(data = receivers, aes(fill = band), shape = 21, size = 2.4, colour = "#273C4A", stroke = 0.3) +
  geom_point(data = sources, aes(shape = source_class, colour = source_class), size = 2.5, stroke = 0.5) +
  geom_segment(data = bars, aes(x = 0, xend = 50, y = -70, yend = -70), inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = bars, aes(x = 25, y = -92, label = "50 µm"), inherit.aes = FALSE, size = 3) +
  scale_shape_manual(values = c(Wnt7b = 2, Wnt5b = 0, Both = 5), name = "Source") +
  scale_colour_manual(values = c(Wnt7b = "#D98B2B", Wnt5b = "#329E9A", Both = "#382846"), name = "Source") +
  scale_linewidth_continuous(range = c(0.1, 0.65), limits = c(0, 1), breaks = c(0.25, 1),
    labels = c("25%", "100%"), name = "Sender fidelity") +
  scale_fill_manual(values = contribution_colours,
    name = "Tcf7l2 joint contribution (log₂)", drop = FALSE, guide = "none") +
  facet_wrap(~stage, nrow = 1) + coord_equal(xlim = c(-65, 265), ylim = c(-110, 270), expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme(axis.text = element_blank(), panel.grid = element_blank(), legend.box = "vertical"))

# S7c  Spatial distribution of Wnt source overlap ----
d <- brain |>
  left_join(select(overlap, section, receiver, overlap), by = c("section", "cell" = "receiver"))
bars <- distinct(d, stage) |> slice_head(n = 1)

print(ggplot(d, aes(px, py)) +
  geom_tile(fill = "#E3E7EB", width = 25, height = 25) +
  geom_point(data = filter(d, coactive), aes(colour = overlap), size = 0.65, stroke = 0) +
  geom_segment(data = bars, aes(x = -1400, xend = -900, y = -2200, yend = -2200),
    inherit.aes = FALSE, linewidth = 0.45) +
  geom_text(data = bars, aes(x = -1150, y = -2450, label = "500 µm"), inherit.aes = FALSE, size = 3) +
  facet_wrap(~stage, nrow = 1) + coord_equal(clip = "off") +
  scale_colour_gradientn(colours = c("#5E3C99", "#25828C", "#E69F00"), limits = c(0, 1),
    breaks = c(0, 0.5, 1), name = "Source overlap", guide = guide_colourbar(title.position = "top",
      barwidth = grid::unit(40, "mm"), barheight = grid::unit(2, "mm"))) +
  labs(x = NULL, y = NULL) +
  theme(axis.text = element_blank(), panel.grid = element_blank()))

# S7d  Source overlap and the fraction of receivers with no shared source ----
counts <- overlap |> summarise(n = n(), zero = mean(overlap == 0), .by = stage)

print(ggplot(filter(overlap, overlap > 0), aes(stage, overlap)) +
  geom_violin(fill = "#BDD0DC", colour = "#4C728C", linewidth = 0.35, scale = "count", trim = TRUE) +
  geom_point(data = counts, aes(stage, y = 0, size = zero), inherit.aes = FALSE, colour = "#245E7C") +
  geom_text(data = counts, aes(stage, y = 1.04, label = n), inherit.aes = FALSE, size = 3) +
  scale_size_area(max_size = 5.5, breaks = c(0.25, 0.5, 0.75),
    labels = scales::label_percent(accuracy = 1), name = "Zero overlap") +
  scale_y_continuous(breaks = c(0, 0.5, 1)) + coord_cartesian(ylim = c(-0.05, 1.1), clip = "off") +
  labs(x = NULL, y = "Source overlap") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank()))

# S7e  Pathway response strength and active bins ----
grid <- read_table("S6e_route_evidence.csv") |>
  mutate(lr = factor(lr, levels = rev(unique(lr))))

print(ggplot(grid, aes(tf, lr)) +
  geom_tile(fill = "#F0F3F5", colour = "white", linewidth = 0.2) +
  geom_point(data = filter(grid, is.finite(weight)), aes(size = n_active,
    fill = weight), shape = 21, colour = "#536E80", stroke = 0.2) +
  facet_wrap(~group, ncol = 1, scales = "free") + scale_y_discrete(labels = function(x) gsub("=", "–", x)) +
  scale_fill_viridis_c(option = "C", trans = "log1p", breaks = c(1, 10, 100, 1000, 10000),
    labels = scales::label_number(scale_cut = scales::cut_short_scale()), name = "PRS",
    guide = guide_colourbar(title.position = "top",
      barwidth = grid::unit(30, "mm"), barheight = grid::unit(2, "mm"))) +
  scale_size_area(max_size = 3.4, breaks = c(100, 1000, 3000), name = "Active bins") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank(), legend.box = "vertical"))
