# Figure 5. Cell communication in the developing mouse brain ----
library(ggplot2)
library(dplyr)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
tables <- file.path(root, "mosta_figures/main/tables")
results <- file.path(SPAX_DOWNSTREAM, "MOSTA_Fig5/data")
read_table <- function(name) read.csv(file.path(tables, name))

theme_set(theme_minimal(base_size = 8.5, base_family = "sans") + theme(
  plot.title = element_blank(), plot.subtitle = element_blank(), plot.caption = element_blank(),
  axis.title = element_text(size = 8.5), axis.text = element_text(size = 8, colour = "#263445"),
  strip.text = element_text(size = 8.5, face = "plain", colour = "#263445"),
  legend.title = element_text(size = 8), legend.text = element_text(size = 7.5),
  legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
  legend.key.height = grid::unit(2.6, "mm"), legend.key.width = grid::unit(4, "mm"),
  legend.spacing.x = grid::unit(1, "mm"), panel.grid.minor = element_blank(),
  panel.grid.major = element_line(linewidth = 0.2, colour = "#E5E9ED"),
  panel.spacing = grid::unit(2, "mm"), plot.margin = margin(6, 3, 2, 5)
))

# Spatial coordinates and input activities for 5e–g.
bounds <- read_table("Figure5EF_crop_bounds.csv")
positions <- bind_rows(lapply(bounds$section, function(section) {
  readRDS(file.path(results, paste0("spatial_", section, ".rds"))) |>
    select(gx, gy, annotation, FGF_s1, FGF_s2, WNT_s1, WNT_s2) |>
    mutate(section = section, stage = sub("_.*", "", section))
}))

plot_inputs <- function(family, ligands, receptor) {
  d <- positions |>
    filter(annotation == "Brain") |>
    left_join(bounds, by = "section") |>
    filter(between(gx, xmin, xmax), between(gy, ymin, ymax)) |>
    mutate(px = gx - dx, py = gy - dy,
           first = .data[[paste0(family, "_s1")]] > 0,
           second = .data[[paste0(family, "_s2")]] > 0,
           state = factor(first + 2 * second, levels = 0:3))

  xr <- range(d$px) + c(-80, 80)
  yr <- range(d$py) + c(-180, 100)
  bars <- data.frame(stage = d$stage[1], x = -250, y = yr[1] + 180)
  boxes <- read_table("Figure5E_visible_windows.csv") |> filter(id == family)
  print(ggplot(d, aes(px, py)) +
    geom_tile(aes(fill = state), width = 25, height = 25) +
    geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE, fill = NA, colour = "#121A24", linewidth = 0.35) +
    geom_segment(data = bars, aes(x = x, xend = x + 500, y = y, yend = y),
      inherit.aes = FALSE, linewidth = 0.4) +
    geom_text(data = bars, aes(x = x + 250, y = y - 145, label = "500 µm"),
      inherit.aes = FALSE, size = 2.6) +
    scale_fill_manual(values = c("#E3E6E9", "#D98B2B", "#329E9A", "#382846"),
      labels = c("Neither", ligands, "Both"), drop = FALSE) +
    facet_wrap(~stage, nrow = 1) +
    coord_equal(xlim = xr, ylim = yr, expand = FALSE, clip = "off") +
    labs(fill = paste(receptor, "inputs")) + theme_void(base_size = 8.5) +
    theme(strip.text = element_text(size = 9), legend.position = "bottom",
      legend.text = element_text(size = 8), legend.title = element_text(size = 8),
      legend.key.size = grid::unit(2.5, "mm"), legend.margin = margin(0, 0, 0, 0),
      plot.margin = margin(6, 2, 1, 5), panel.spacing = grid::unit(2, "mm")))
}

# 5a  Family fidelity across transcriptional responses ----
tiles <- read_table("Figure5A_family_response_allocation.csv")
families <- tiles |> filter(family_group != "Other") |>
  group_by(family_group) |> summarise(total = sum(PRS)) |>
  arrange(desc(total)) |> pull(family_group)
responses <- tiles |> filter(response_group != "Other") |>
  distinct(response_group, response_total) |> arrange(desc(response_total)) |> pull(response_group)
tiles <- tiles |>
  mutate(family_group = factor(family_group, levels = rev(c(families, "Other"))),
         response_group = factor(response_group, levels = c(responses, "Other")))
print(ggplot(tiles, aes(response_group, family_group, fill = fraction)) +
  geom_tile(colour = "white", linewidth = 0.2) +
  annotate("rect", xmin = match("Sox2", c(responses, "Other")) - 0.5,
    xmax = match("Sox2", c(responses, "Other")) + 0.5, ymin = 0.5, ymax = length(families) + 1.5,
    fill = NA, colour = "#A36D80", linewidth = 0.5) +
  facet_wrap(~stage) +
  scale_fill_gradient(low = "#F7F9FB", high = "#225D78", trans = "sqrt", limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 1), labels = scales::label_percent(accuracy = 1),
    name = "Family fidelity", guide = guide_colourbar(title.position = "top",
      barwidth = grid::unit(40, "mm"), barheight = grid::unit(2, "mm"))) +
  scale_x_discrete(expand = c(0, 0), labels = function(x) ifelse(x == "Tcf3", "Tcf3 / E2A", x)) +
  scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    axis.text.y = element_text(size = 7.6)))

# 5b  FGF, NCAM and BMP inputs to Sox2 ----
d <- read_table("Figure5B_cross_family_routes.csv")
nodes <- tibble::tribble(
  ~gene, ~x, ~y, ~kind,
  "Fgf3", 0, 5.5, "Ligand", "Fgf15", 0, 4.5, "Ligand", "Fgf2", 0, 3.5, "Ligand",
  "Ncam1", 0, 2.5, "Ligand", "Bmp7", 0, 1.5, "Ligand", "Bmp4", 0, 0.5, "Ligand",
  "Fgfr2", 1, 5, "Receptor", "Fgfr3", 1, 4, "Receptor", "Fgfr1", 1, 2.7, "Receptor",
  "Bmpr1a", 1, 1, "Receptor", "Sox2", 2, 3, "Response")
edges <- d |> left_join(nodes |> select(ligand = gene, x, y), by = "ligand") |>
  left_join(nodes |> select(receptor = gene, xend = x, yend = y), by = "receptor")
downstream <- nodes |> filter(kind == "Receptor") |> mutate(xend = 2, yend = 3)
print(ggplot() +
  geom_segment(data = edges, aes(x = x + 0.28, y = y, xend = xend - 0.27, yend = yend, colour = pathway),
    linewidth = 0.6, arrow = grid::arrow(length = grid::unit(1, "mm"), type = "closed")) +
  geom_segment(data = downstream, aes(x = x + 0.27, y = y, xend = xend - 0.23, yend = yend),
    colour = "#9CA9B1", linewidth = 0.6, arrow = grid::arrow(length = grid::unit(1, "mm"), type = "closed")) +
  geom_label(data = nodes, aes(x, y, label = gene), size = 2.9, linewidth = 0.2,
    label.padding = grid::unit(0.7, "mm"), fill = "white", colour = "#263445") +
  geom_label(data = filter(nodes, gene == "Sox2"), aes(x, y, label = gene), size = 2.9,
    label.padding = grid::unit(0.7, "mm"), linewidth = 0.5, colour = "#945E72", fill = "#FAF2F5") +
  annotate("text", x = c(0, 1, 2), y = 6.2, label = c("Ligand", "Receptor", "Response"), size = 2.8) +
  scale_colour_manual(values = c(FGF = "#2E918F", NCAM = "#8663A6", BMP = "#C49A3A"),
    breaks = c("FGF", "NCAM", "BMP"), name = NULL) +
  coord_cartesian(xlim = c(-0.32, 2.4), ylim = c(0, 6.5), expand = FALSE, clip = "off") +
  theme_void(base_size = 8.5) + theme(legend.position = "bottom", legend.text = element_text(size = 8),
    plot.margin = margin(7, 5, 2, 8)))

# 5c  Contributions of four ligand–receptor pairs to downstream responses ----
links <- read_table("Figure5C_ribbon_weights.csv")
source_nodes <- read_table("Figure5C_input_totals.csv")
response_nodes <- read_table("Figure5C_response_totals.csv")
height <- max(response_nodes$ymax)

# Separate small-node labels without changing ribbon thickness.
space_labels <- function(nodes) {
  nodes$label_y <- (nodes$ymin + nodes$ymax) / 2
  for (i in seq.int(2, nrow(nodes)))
    nodes$label_y[i] <- max(nodes$label_y[i], nodes$label_y[i - 1] + height * 0.11)
  nodes
}
source_nodes <- space_labels(source_nodes)
response_nodes <- space_labels(response_nodes)
ribbons <- bind_rows(lapply(seq_len(nrow(links)), function(i) {
  t <- seq(0, 1, length.out = 100)
  smooth <- 3 * t^2 - 2 * t^3
  lower <- (1 - smooth) * links$left[i] + smooth * links$right[i]
  tibble(x = c(0.33 + 0.44 * t, rev(0.33 + 0.44 * t)),
    y = c(lower, rev(lower + links$PRS[i])), ribbon = i, pathway = links$pathway[i])
}))
print(ggplot() +
  geom_polygon(data = ribbons, aes(x, y, group = ribbon, fill = pathway), alpha = 0.65, colour = NA) +
  geom_rect(data = source_nodes, aes(xmin = 0.315, xmax = 0.33, ymin = ymin, ymax = ymax, fill = pathway)) +
  geom_rect(data = response_nodes, aes(xmin = 0.77, xmax = 0.785, ymin = ymin, ymax = ymax), fill = "#9DAAB4") +
  geom_segment(data = source_nodes, aes(x = 0.30, xend = 0.315, y = label_y, yend = (ymin + ymax) / 2),
    colour = "#8898A5", linewidth = 0.2) +
  geom_segment(data = response_nodes, aes(x = 0.785, xend = 0.83, y = (ymin + ymax) / 2, yend = label_y),
    colour = "#8898A5", linewidth = 0.2) +
  geom_text(data = source_nodes, aes(x = 0.29, y = label_y, label = gsub("=", " → ", lr)),
    hjust = 1, size = 2.9) +
  geom_text(data = response_nodes, aes(x = 0.84, y = label_y, label = response), hjust = 0, size = 2.9) +
  annotate("rect", xmin = 0.055, xmax = 0.065, ymin = height - 1300, ymax = height - 300, fill = "#778792") +
  annotate("text", x = 0.08, y = height - 800, label = "1,000 PRS", hjust = 0, size = 2.8) +
  scale_fill_manual(values = c(FGF = "#2E918F", NCAM = "#8663A6", BMP = "#C49A3A"),
    breaks = c("FGF", "NCAM", "BMP"), name = NULL) +
  coord_cartesian(xlim = c(0, 1), ylim = c(-200, height + 200), expand = FALSE, clip = "off") +
  theme_void(base_size = 8.5) + theme(legend.position = "bottom", legend.text = element_text(size = 8),
    legend.key.size = grid::unit(2.5, "mm"), plot.margin = margin(5, 3, 1, 5)))

# 5d  Fidelity and specificity of inputs to Sox2 ----
d <- read_table("Figure5D_selected_routes.csv")
arc <- function(x, y, inner, outer, fraction = 1) {
  a <- seq(0, 2 * pi * fraction, length.out = 100)
  tibble(x = x + c(outer * sin(a), inner * sin(rev(a))),
         y = y + c(outer * cos(a), inner * cos(rev(a))))
}
background <- bind_rows(lapply(seq_len(nrow(d)), function(i) {
  bind_rows(arc(d$column[i], d$row[i], 0.245, 0.35), arc(d$column[i], d$row[i], 0.105, 0.21)) |>
    mutate(id = rep(c(paste0(i, "outer"), paste0(i, "inner")), each = 200))
}))
rings <- bind_rows(lapply(seq_len(nrow(d)), function(i) {
  bind_rows(arc(d$column[i], d$row[i], 0.245, 0.35, d$fidelity[i]) |>
    mutate(metric = "Outer: fidelity"),
    arc(d$column[i], d$row[i], 0.105, 0.21, d$specificity_lr[i]) |>
    mutate(metric = "Inner: specificity")) |> mutate(id = paste(i, metric))
}))
print(ggplot() +
  geom_polygon(data = background, aes(x, y, group = id), fill = "#E7EBEE") +
  geom_polygon(data = rings, aes(x, y, group = id, fill = metric)) +
  geom_text(data = d, aes(column, row+0.66, label = label), size = 2.9, lineheight = 0.95) +
  annotate("text", x = 2.5, y = -0.62, label = "→ Sox2     Full ring = 100%", size = 2.7) +
  scale_fill_manual(values = c(`Outer: fidelity` = "#476F92", `Inner: specificity` = "#BC8162"),
    breaks = c("Outer: fidelity", "Inner: specificity"), name = NULL) +
  coord_equal(xlim = c(0.5, 4.5), ylim = c(-0.82, 2.40), expand = FALSE, clip = "off") +
  theme_void(base_size = 8.5) + theme(legend.position = "bottom", legend.text = element_text(size = 8),
    legend.key.size = grid::unit(2.5, "mm"), plot.margin = margin(7, 2, 1, 5)))

# 5e  FGF inputs across developmental stages ----
plot_inputs("FGF", c("Fgf3", "Fgf15"), "Fgfr2")

# 5f  Wnt inputs across developmental stages ----
plot_inputs("WNT", c("Wnt7b", "Wnt5b"), "Fzd1")

# 5g  Local FGF sources and joint contributions to Sox2 ----
boxes <- read_table("Figure5G_neighbourhood_box.csv")
d <- positions |> inner_join(boxes, by = "section") |>
  filter(between(gx, xmin - 50, xmax + 50), between(gy, ymin - 50, ymax + 50)) |>
  mutate(px = gx - xmin, py = gy - ymin)
candidates <- read_table("Figure5G_neighbourhood_candidates.csv")
receivers <- read_table("Figure5G_neighbourhood_receivers.csv")
sources <- read_table("Figure5G_neighbourhood_sources.csv")
edges <- read_table("Figure5G_neighbourhood_drawn_edges.csv")
bars <- d |> distinct(stage) |> slice_head(n = 1)
print(ggplot(d, aes(px, py)) +
  geom_point(colour = "#DCE1E5", size = 0.45) +
  geom_point(data = filter(candidates, !drawn), shape = 1, size = 0.9,
    stroke = 0.25, colour = "#ADB7C0") +
  geom_segment(data = edges, aes(x = sx_draw, y = sy_draw, xend = rx_draw, yend = ry_draw,
    colour = ligand, linewidth = value), inherit.aes = FALSE, alpha = 0.85, show.legend = FALSE) +
  geom_point(data = receivers, aes(fill = contribution), shape = 21, size = 2.2,
    stroke = 0.35, colour = "#273441") +
  geom_point(data = sources, aes(shape = source_class, colour = source_class),
    size = 2.5, stroke = 0.5) +
  geom_segment(data = bars, aes(x = 0, xend = 50, y = -70, yend = -70),
    inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = bars, aes(x = 25, y = -86, label = "50 µm"), inherit.aes = FALSE, size = 2.7) +
  facet_wrap(~stage, nrow = 1) +
  scale_shape_manual(values = c(Fgf3 = 2, Fgf15 = 0, Both = 5), breaks = c("Fgf3", "Fgf15", "Both"), name = "Source") +
  scale_colour_manual(values = c(Fgf3 = "#D98B2B", Fgf15 = "#329E9A", Both = "#382846"),
    breaks = c("Fgf3", "Fgf15", "Both"), name = "Source") +
  scale_linewidth_continuous(range = c(0.12, 0.6), guide = "none") +
  scale_fill_gradient2(low = "#2766A1", mid = "#FAFAF7", high = "#BD504B", limits = c(-5, 5),
    breaks = c(-5, -1, 0, 1, 5), trans = scales::pseudo_log_trans(sigma = 0.1),
    name = "Sox2 joint contribution (log₂)",
    guide = guide_colourbar(order = 2, title.position = "top",
      barwidth = grid::unit(36, "mm"), barheight = grid::unit(2, "mm"))) +
  coord_equal(xlim = c(-65, 265), ylim = c(-100, 270), expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme(axis.text = element_blank(), panel.grid.major = element_blank(), panel.grid.minor = element_blank(), strip.text = element_text(size = 9),
    legend.box = "vertical", legend.box.just = "center", legend.spacing.y = grid::unit(0, "mm"),
    legend.box.spacing = grid::unit(0, "mm"), panel.spacing = grid::unit(1, "mm")))

# 5h  Overlap of Fgf3 and Fgf15 sources by stage ----
bins <- read_table("Figure5H_overlap_distribution.csv")
maximum <- ceiling(max(bins$fraction) * 10) / 10
print(ggplot(bins, aes(stage, (interval + 0.5) / 10, fill = fraction)) +
  geom_tile(width = 0.95, height = 0.095, colour = "white", linewidth = 0.12) +
  scale_fill_gradient(low = "#F3F5F7", high = "#244F6A", transform = "sqrt", limits = c(0, maximum),
    breaks = c(0, maximum / 2, maximum), labels = scales::percent, name = "Receiver fraction",
    guide = guide_colourbar(barwidth = grid::unit(29, "mm"), barheight = grid::unit(2, "mm"), title.position = "top")) +
  scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), expand = expansion(0)) +
  scale_x_discrete(expand = expansion(add = 0.05)) +
  labs(x = NULL, y = "Source overlap") +
  theme(panel.grid = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1, size = 7.5),
    axis.title.y = element_text(size = 8), legend.title = element_text(size = 7.8),
    legend.text = element_text(size = 7.3), plot.margin = margin(8, 2, 1, 2)))

# 5i  Joint coefficients and Wald intervals by section ----
d <- read_table("Figure5I_section_estimates.csv")
shapes <- bind_rows(lapply(which(is.finite(d$g)), function(i) {
  g <- seq(d$lower[i], d$upper[i], length.out = 101)
  width <- 0.36 * exp(-0.5 * ((g - d$g[i]) / d$se[i])^2)
  direction <- if (d$series[i] == "A") -1 else 1
  tibble(x = c(d$day[i], d$day[i] + direction * width, d$day[i]),
    y = c(d$lower[i], g, d$upper[i]), id = d$id[i], series = d$series[i],
    section = d$section[i], significant = d$significant[i])
}))
print(ggplot(shapes, aes(x, y, group = section, fill = series)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "#9EABB6") +
  geom_polygon(aes(linewidth = significant), colour = "#3B4752", alpha = 0.85) +
  geom_segment(data = filter(d, is.finite(g)),
    aes(x = day, xend = day + if_else(series == "A", -0.3, 0.3), y = g, yend = g),
    inherit.aes = FALSE, linewidth = 0.35, colour = "#17232D") +
  facet_wrap(~id, ncol = 2, labeller = as_labeller(c(FGF = "FGF → Sox2", WNT = "Wnt → Tcf7l2"))) +
  scale_fill_manual(values = c(A = "#467FAE", B = "#C18044"), name = "Series") +
  scale_linewidth_manual(values = c(`FALSE` = 0.12, `TRUE` = 0.55), guide = "none") +
  scale_x_continuous(breaks = seq(9.5, 16.5, 1), labels = paste0("E", seq(9.5, 16.5, 1)),
    limits = c(9, 17), expand = c(0, 0)) +
  scale_y_continuous(breaks = c(-2, 0, 2)) +
  labs(x = NULL, y = "Joint\ncoefficient (g)") +
  theme(axis.title.y = element_text(angle = 0,
    vjust = 0.5), panel.grid.major.x = element_blank(), axis.text.x = element_text(angle = 45, hjust = 1, size = 7.7),
    panel.spacing = grid::unit(1, "mm"), plot.margin = margin(13, 3, 2, 5)))
