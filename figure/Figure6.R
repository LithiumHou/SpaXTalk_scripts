# Figure 6. EGFR signaling in colorectal cancer ----
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)
library(circlize)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
tables <- file.path(root, "crc_figures/main/tables")
results <- file.path(SPAX_DOWNSTREAM, "CRC_Fig6/data")
read_table <- function(name) read.csv(file.path(tables, name))

populations <- c("Tumor", "Epithelium")
ligands <- c(AREG = "#D98B2B", BTC = "#329E9A", EREG = "#467FAE", TGFA = "#AC7191",
             HBEGF = "#849D5C", EGF = "#A3AAB2", EPGN = "#D0D4D9")
patients <- c(P1 = "#328E85", P2 = "#C9823C", P5 = "#8872AB", Pooled = "#263445")
states <- c(Neither = "#E6E9EC", AREG = "#D98B2B", BTC = "#329E9A", Both = "#382846")

# The maps share the same 16 µm bins and display windows.
bins <- bind_rows(lapply(c("P1", "P2", "P5"), function(id) {
  readRDS(file.path(results, paste0("spatial16_", id, "CRC.rds"))) |>
    transmute(patient = id, x, y, annotation, total, score1, score2, coactive, l2)
}))
tumor <- filter(bins, annotation == "Tumor", total > 0)
windows <- read_table("Figure6C_selected_windows.csv")

theme_set(theme_minimal(base_size = 8.5, base_family = "sans") + theme(
  plot.title = element_blank(), plot.subtitle = element_blank(), plot.caption = element_blank(),
  axis.title = element_text(size = 8.5), axis.text = element_text(size = 8, colour = "#263445"),
  strip.text = element_text(size = 8.5, colour = "#263445"),
  legend.title = element_text(size = 8), legend.text = element_text(size = 8),
  legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
  legend.key.size = grid::unit(2.5, "mm"), legend.spacing.x = grid::unit(1, "mm"),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(linewidth = 0.2, colour = "#E5E9ED"),
  panel.spacing = grid::unit(3, "mm"), plot.margin = margin(7, 3, 2, 5)
))

# 6a  Crosstalk within and between signaling families ----
edges <- read_table("Figure6A_family_edges.csv") |>
  mutate(cell_type = factor(cell_type, levels = populations))
nodes <- c("EGF", "TGFb", "MIF", "GUCA", "HH", "LAMININ", "COLLAGEN", "THBS", "FN1")
counts <- edges |> count(cell_type, wt = n)
vertices <- expand_grid(cell_type = factor(populations, levels = populations), y = seq_along(nodes))
arcs <- edges |>
  uncount(80, .id = "step") |>
  mutate(angle = pi * (step - 1) / 79,
         radius = if_else(sign == "Positive g", 0.30, 0.55),
         x = if_else(from == to, radius * (1 - cos(2 * angle)), (to - from) / 2 * sin(angle)),
         y = if_else(from == to, from + 0.30 * sin(2 * angle), (to + from) / 2 + (to - from) / 2 * cos(angle)))

print(((ggplot(arcs, aes(x, y)) + geom_path(aes(group = edge, colour = sign, linewidth = n), alpha = 0.85) +
  geom_point(data = vertices, aes(x = 0, y = y), inherit.aes = FALSE, shape = 21,
    fill = ifelse(vertices$y == 1, "#D98B2B", "#DCE3E9"), colour = "white", size = 2.2, stroke = 0.3) +
  facet_wrap(~cell_type, labeller = as_labeller(setNames(paste0(counts$cell_type, " · ", counts$n), counts$cell_type))) +
  scale_colour_manual(values = c(`Positive g` = "#BD594D", `Negative g` = "#467BA9"), name = NULL) +
  scale_linewidth_continuous(range = c(0.35, 1.6), breaks = c(1, 3, 6), name = "Joint hypotheses") +
  scale_y_reverse(breaks = seq_along(nodes), labels = nodes, limits = c(length(nodes) + 0.5, 0.3), expand = c(0, 0)) +
  scale_x_continuous(limits = c(-0.15, max(arcs$x) + 0.15), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + theme(axis.text.x = element_blank(), panel.grid = element_blank(),
    panel.grid.major = element_blank(), legend.box = "vertical", legend.spacing.y = grid::unit(0, "mm"),
    legend.key.width = grid::unit(4, "mm"), legend.text = element_text(size = 8),
    legend.title = element_text(size = 8), panel.spacing = grid::unit(2, "mm"), axis.text.y = element_text(size = 7.7),
    strip.text = element_text(size = 8.2))) /
  (ggplot() +
    geom_path(data = tibble(x = 0.2 + 0.22 * (1 - cos(seq(0, 2 * pi, length.out = 60))),
      y = 0.5 + 0.23 * sin(seq(0, 2 * pi, length.out = 60))), aes(x, y), colour = "#62788A", linewidth = 0.4) +
    geom_path(data = tibble(x = 3.5 + 0.3 * sin(seq(0, pi, length.out = 60)),
      y = 0.5 + 0.3 * cos(seq(0, pi, length.out = 60))), aes(x, y), colour = "#62788A", linewidth = 0.4) +
    annotate("point", x = c(0.2, 3.5, 3.5), y = c(0.5, 0.2, 0.8), colour = "#62788A", size = 1) +
    annotate("text", x = c(0.8, 4), y = 0.5, label = c("Within family", "Between families"), hjust = 0, size = 2.5) +
    coord_cartesian(xlim = c(0, 7), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void() + theme(plot.margin = margin(0, 1, 0, 1)))) + plot_layout(heights = c(1, 0.1)))

# 6b  AREG and BTC inputs across tumor regions ----
d <- tumor |>
  mutate(state = case_when(coactive ~ "Both", score1 > 0 ~ "AREG", score2 > 0 ~ "BTC", TRUE ~ "Neither"),
         state = factor(state, levels = names(states)))
counts <- read_table("Figure6B_input_counts.csv")
labels <- setNames(paste0(counts$patient, "\n", scales::comma(counts$coactive), " / ", scales::comma(counts$n)),
                   counts$patient)
bars <- slice_head(counts, n = 1)

print(ggplot(d, aes(x, y)) + geom_tile(aes(fill = state), width = 16, height = 16) +
  geom_rect(data = windows, aes(xmin = view_xmin, xmax = view_xmax, ymin = view_ymin, ymax = view_ymax),
    inherit.aes = FALSE, fill = NA, colour = "#657583", linewidth = 0.25, linetype = "dashed") +
  geom_rect(data = windows, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    inherit.aes = FALSE, fill = NA, colour = "#17232D", linewidth = 0.45) +
  geom_segment(data = bars, aes(x = 400, xend = 1400, y = -6900, yend = -6900),
    inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = bars, aes(x = 900, y = -7220, label = "1 mm"), inherit.aes = FALSE, size = 2.8) +
  scale_fill_manual(values = states, drop = FALSE, name = "EGFR inputs") +
  facet_wrap(~patient, nrow = 1, labeller = as_labeller(labels)) +
  coord_equal(xlim = c(-100, 6800), ylim = c(-7450, 100), expand = FALSE) +
  theme_void(base_size = 8.5) + theme(strip.text = element_text(size = 8.2), legend.position = "bottom",
    legend.text = element_text(size = 8), legend.title = element_text(size = 8),
    legend.key.size = grid::unit(2.5, "mm"), plot.margin = margin(7, 3, 1, 5)))

# 6c  Neighborhoods of tumor bins receiving both signals ----
d <- bins |>
  inner_join(windows, by = "patient") |>
  filter(between(x, xmin - 35, xmax + 35), between(y, ymin - 35, ymax + 35)) |>
  mutate(px = x - xmin - width / 2, py = y - ymin - width / 2)
edges <- read_table("Figure6C_drawn_edges.csv")
nodes <- bind_rows(
  read_table("Figure6C_source_bins.csv") |>
    transmute(patient, px, py, role = if_else(annotation == "Unassigned", "Unassigned", "Source")),
  read_table("Figure6C_receivers.csv") |> transmute(patient, px, py, role = "Receiver")
)
half <- max(windows$width) / 2 + 40
bars <- slice_head(windows, n = 1)

print(ggplot(d, aes(px, py)) + geom_point(colour = "#E1E6EA", size = 0.5) +
  geom_segment(data = edges, aes(x = sx_draw, y = sy_draw, xend = rx_draw, yend = ry_draw,
    colour = ligand, linewidth = value), inherit.aes = FALSE, alpha = 0.9) +
  geom_point(data = nodes, aes(shape = role, fill = role, size = role), colour = "#40515F", stroke = 0.3) +
  geom_segment(data = bars, aes(x = -70, xend = -20, y = -half - 15, yend = -half - 15),
    inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = bars, aes(x = -45, y = -half - 35, label = "50 µm"), inherit.aes = FALSE, size = 2.8) +
  facet_wrap(~patient, nrow = 1) + scale_colour_manual(values = ligands[c("AREG", "BTC")], name = "Input") +
  scale_linewidth_continuous(range = c(0.12, 0.7), guide = "none") +
  scale_shape_manual(values = c(Source = 0, Unassigned = 5, Receiver = 21), name = NULL) +
  scale_fill_manual(values = c(Source = "white", Unassigned = "white", Receiver = "#382846"), name = NULL) +
  scale_size_manual(values = c(Source = 1.6, Unassigned = 1.6, Receiver = 1.35), guide = "none") +
  coord_equal(xlim = c(-half, half), ylim = c(-half - 50, half), expand = FALSE) +
  labs(x = NULL, y = NULL) + theme(axis.text = element_blank(), panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(), legend.box = "vertical", legend.spacing.y = grid::unit(0, "mm")))

# 6d  Spatial overlap of AREG and BTC sources ----
tiles <- read_table("Figure6D_spatial_overlap_grid.csv") |> filter(displayed)
bars <- slice_head(windows, n = 1)

print(ggplot(tumor, aes(x, y)) + geom_tile(width = 16, height = 16, fill = "#E4E8EB") +
  geom_tile(data = tiles, aes(fill = overlap), width = 160, height = 160, colour = "white", linewidth = 0.08) +
  geom_segment(data = bars, aes(x = 400, xend = 1400, y = -6900, yend = -6900), inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = bars, aes(x = 900, y = -7220, label = "1 mm"), inherit.aes = FALSE, size = 3) +
  facet_wrap(~patient, nrow = 1) +
  scale_fill_gradientn(colours = c("#F1EAF5", "#A6A0CC", "#4D719E", "#234E57"), limits = c(0, 1),
    breaks = c(0, 0.5, 1), name = "Mean source overlap", guide = guide_colourbar(title.position = "top",
      barwidth = grid::unit(35, "mm"), barheight = grid::unit(2, "mm"))) +
  coord_equal(xlim = c(-100, 6800), ylim = c(-7450, 100), expand = FALSE) +
  theme_void(base_size = 8.5) + theme(strip.text = element_text(size = 8.5), legend.position = "bottom",
    legend.title = element_text(size = 8), legend.text = element_text(size = 8), plot.margin = margin(7, 3, 1, 5)))

# 6e  Observed and expected EGR1 expression ----
d <- read_table("Figure6E_four_state_response.csv") |>
  mutate(cell_type = factor(cell_type, levels = populations),
         group = factor(group, levels = c("neither", "AREG only", "BTC only", "both")))

print(ggplot(d, aes(group, patient, fill = log2_oe)) + geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", ratio), colour = abs(log2_oe) > 1.2), size = 2.8) +
  facet_wrap(~cell_type, ncol = 1) + scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#263445"), guide = "none") +
  scale_fill_gradient2(low = "#2766A1", mid = "#FAFAF7", high = "#BD504B", limits = c(-2, 2),
    breaks = c(-2, -1, 0, 1, 2), labels = c("¼", "½", "1", "2", "4"), name = "Observed / expected",
    guide = guide_colourbar(title.position = "top", barwidth = grid::unit(40, "mm"), barheight = grid::unit(2, "mm"))) +
  scale_x_discrete(labels = c(neither = "Neither", `AREG only` = "AREG\nonly", `BTC only` = "BTC\nonly",
    both = "Both"), expand = c(0, 0)) +
  scale_y_discrete(limits = c("P5", "P2", "P1"), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank()))

# 6f  Joint coefficients across patients and cell populations ----
d <- read_table("Figure6F_patient_and_pooled_estimates.csv") |>
  mutate(cell_type = factor(cell_type, levels = populations),
         patient = factor(patient, levels = names(patients)))
pairs <- distinct(d, base, label)
contrast <- read_table("Figure6F_direct_population_contrasts.csv")
qlabel <- function(q) ifelse(q == 1, "1", ifelse(q >= 0.99,
  formatC(q, digits = 4, format = "f"), formatC(q, digits = 2, format = "g")))
pooled <- d |> filter(patient == "Pooled") |> mutate(note = paste0("q=", qlabel(q), "; k=", k))
contrast <- contrast |> mutate(strip = "Tumor − Epi.", note = paste0("q=", qlabel(q), "; k=", k))
xr <- range(c(d$lower, d$upper), na.rm = TRUE) + c(-0.2, 0.2)

print(((ggplot(d, aes(g, y)) + geom_vline(xintercept = 0, colour = "#ADB9C3", linewidth = 0.3) +
  geom_hline(yintercept = c(4, 9), colour = "#E3E7EB", linewidth = 0.25) +
  geom_segment(data = filter(d, is.finite(g)), aes(x = lower, xend = upper, yend = y, colour = patient), linewidth = 0.5) +
  geom_point(data = filter(d, is.finite(g)), aes(colour = patient, shape = patient, fill = fill_key), size = 2, stroke = 0.45) +
  geom_text(data = filter(d, !is.finite(g)), aes(x = 0, label = "Untested", colour = patient),
    size = 2.7, show.legend = FALSE) +
  geom_text(data = pooled, aes(x = mean(xr), y = base - 0.75, label = note), inherit.aes = FALSE, size = 2.7) +
  facet_wrap(~cell_type, nrow = 1) + scale_colour_manual(values = patients, name = NULL) +
  scale_fill_manual(values = c(patients, `Not significant` = "white"), guide = "none") +
  scale_shape_manual(values = c(P1 = 21, P2 = 21, P5 = 21, Pooled = 23), name = NULL) +
  scale_y_continuous(breaks = pairs$base + 1.5, labels = pairs$label, limits = c(-1.3, 13.8), expand = c(0, 0)) +
  coord_cartesian(xlim = xr) + labs(x = "Joint coefficient (g)", y = NULL) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank())) |
  (ggplot(contrast, aes(d, y)) + geom_vline(xintercept = 0, colour = "#ADB9C3", linewidth = 0.3) +
  geom_hline(yintercept = c(4, 9), colour = "#E3E7EB", linewidth = 0.25) +
  geom_segment(aes(x = lower, xend = upper, yend = y), colour = "#526C80", linewidth = 0.5) +
  geom_point(aes(fill = q < 0.05), shape = 23, colour = "#526C80", size = 2.2) +
  scale_fill_manual(values = c(`TRUE` = "#526C80", `FALSE` = "white"), guide = "none") +
  geom_text(aes(x = mean(c(lower, upper)), y = y - 1.2, label = note), size = 2.6) +
  facet_wrap(~strip) + scale_y_continuous(limits = c(-1.3, 13.8), expand = c(0, 0)) +
  labs(x = "Pooled Δg", y = NULL) + theme(axis.text.y = element_blank(), panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(), strip.text = element_text(size = 8)))) +
  plot_layout(widths = c(3.1, 1)))

# 6g  Joint contribution of AREG and BTC to EGR1 expression ----
d <- tumor |>
  inner_join(windows, by = "patient") |>
  filter(x >= view_xmin, x < view_xmax, y >= view_ymin, y < view_ymax) |>
  mutate(px = x - (view_xmin + view_xmax) / 2, py = y - (view_ymin + view_ymax) / 2)
bars <- slice_head(windows, n = 1)

print(((ggplot(d, aes(px, py)) + geom_tile(fill = "#E4E8EB", width = 16, height = 16) +
  geom_tile(data = filter(d, coactive), aes(fill = l2), width = 16, height = 16) +
  annotate("rect", xmin = -80, xmax = 80, ymin = -80, ymax = 80, fill = NA, colour = "#495966", linewidth = 0.3) +
  geom_segment(data = bars, aes(x = -260, xend = -60, y = -360, yend = -360), inherit.aes = FALSE, linewidth = 0.4) +
  geom_text(data = bars, aes(x = -260, y = -405, label = "200 µm"), inherit.aes = FALSE, hjust = 0, size = 2.8) +
  facet_wrap(~patient, nrow = 1) + scale_fill_gradientn(colours = c("#FFF1D1", "#F2AD6F", "#D2604C", "#782E50"),
    limits = c(0, 1.7), breaks = c(0, 0.8, 1.6), name = "EGR1 joint contribution (log₂)",
    guide = guide_colourbar(title.position = "top", barwidth = grid::unit(35, "mm"), barheight = grid::unit(2, "mm"))) +
  coord_equal(xlim = c(-320, 320), ylim = c(-445, 320), expand = FALSE, clip = "off") +
  theme_void(base_size = 9) + theme(strip.text = element_text(size = 9), legend.position = "bottom",
    legend.title = element_text(size = 8.5), legend.text = element_text(size = 8.5), legend.box.spacing = grid::unit(0, "mm"), plot.margin = margin(7, 3, 0, 5))) |
  ((plot_spacer() /
  (ggplot(filter(tumor, coactive), aes(l2, patient, fill = patient)) +
    geom_violin(orientation = "y", scale = "width", trim = TRUE, linewidth = 0.2, colour = "#758492") +
    scale_fill_manual(values = patients, guide = "none") +
    scale_x_continuous(limits = c(0, 1.7), breaks = c(0, 0.8, 1.6), expand = expansion(mult = c(0.01, 0.02))) +
    scale_y_discrete(limits = c("P5", "P2", "P1")) + labs(x = "Joint contribution\n(log₂)", y = NULL) +
    theme(axis.title.x = element_text(size = 8.5), axis.text = element_text(size = 8),
      panel.grid.major.y = element_blank(), plot.margin = margin(0, 4, 2, 2))) /
    plot_spacer()) + plot_layout(heights = c(1.5, 2, 1.5)))) + plot_layout(widths = c(4.5, 1)))

# 6h  Sender population fidelity ----
d <- read_table("Figure6H_source_fidelity.csv") |>
  mutate(fidelity = CCC / sum(CCC), .by = c(patient, ligand)) |>
  mutate(source = factor(source, levels = c("Tumor", "Other", "Unassigned")),
         ligand = factor(ligand, levels = c("BTC", "AREG")))

print(ggplot(d, aes(fidelity, ligand, fill = source)) +
  geom_col(width = 0.7, position = position_stack(reverse = TRUE), orientation = "y") +
  facet_grid(patient ~ .) +
  scale_fill_manual(values = c(Tumor = "#416F96", Other = "#69A48F", Unassigned = "#CDD4DA"), name = NULL, drop = FALSE) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = scales::percent, expand = expansion(0)) +
  labs(x = "Sender-population\nfidelity", y = NULL) +
  guides(fill = guide_legend(ncol = 1, byrow = TRUE)) +
  theme(panel.grid = element_blank(), strip.text = element_text(size = 8), panel.spacing = grid::unit(1, "mm"),
    axis.text = element_text(size = 7.3), axis.title.x = element_text(size = 7.8),
    legend.text = element_text(size = 7.3), legend.key.size = grid::unit(2, "mm"),
    legend.box.spacing = grid::unit(0, "mm"), legend.spacing.y = grid::unit(0, "mm"), plot.margin = margin(8, 2, 1, 1)))

# 6i  EGFR ligands and downstream responses in P1 ----
links <- read_table("Figure6I_chord_weights.csv")

old <- par(mfrow = c(1, 2), mar = c(0.1, 0.1, 0.8, 0.1), oma = c(1.2, 0, 0, 0),
    xpd = NA, ps = 8.5, family = "sans")
for (population in populations) {
  a <- links |> filter(annotation == population) |> select(input, response, percent)
  nodes <- c("AREG", "BTC", "EREG", "TGFA", "HBEGF", "Other ligands", "EGR1", "KLF5", "JUN", "ETS2", "Other responses")
  nodes <- nodes[nodes %in% union(a$input, a$response)]
  colours <- c(ligands, `Other ligands` = "#B9C1C9", EGR1 = "#A86F81", KLF5 = "#749F68",
    JUN = "#BA6B61", ETS2 = "#8B79AB", `Other responses` = "#C6CDD3")
  circos.clear()
  circos.par(start.degree = 90, gap.degree = 2.2, canvas.xlim = c(-1.9, 1.9),
    canvas.ylim = c(-1.30, 1.30), track.margin = c(0.005, 0.005))
  chordDiagram(as.data.frame(a), order = nodes, grid.col = colours[nodes],
    col = colours[a$input], transparency = 0.3, annotationTrack = "grid", annotationTrackHeight = 0.055,
    directional = 1, direction.type = "arrows", link.arr.type = "big.arrow", reduce = 0)
  labels <- bind_rows(lapply(nodes, function(node) {
    angle <- mean(get.cell.meta.data("xplot", sector.index = node, track.index = 1)) * pi / 180
    amount <- sum(a$percent[a$input == node | a$response == node])
    label <- if (node == "Other responses") paste0("Other\nresp.\n", sprintf("%.1f%%", amount)) else
      if (node == "Other ligands") "Other\nligands" else node
    tibble(node, label, x = 1.03 * cos(angle), y = 1.03 * sin(angle), side = if_else(cos(angle) > 0, 1, -1))
  }))
  for (side in c(-1, 1)) {
    lab <- labels |> filter(.data$side == .env$side) |> arrange(y)
    target <- lab$y
    if (length(target) > 1) for (i in 2:length(target)) target[i] <- max(target[i], target[i - 1] + 0.24)
    if (max(target) > 1.14) target <- target - (max(target) - 1.14)
    segments(lab$x, lab$y, side * 1.12, target, col = "#8997A3", lwd = 0.45)
    segments(side * 1.12, target, side * 1.2, target, col = "#8997A3", lwd = 0.45)
    text(side * 1.23, target, lab$label, adj = if (side == 1) 0 else 1, cex = 0.95, col = "#263445")
  }
  mtext(paste("P1 ·", population), side = 3, line = -0.2, cex = 1)
}
mtext("Share of EGFR PRS (%)", side = 1, outer = TRUE, line = 0.1, cex = 0.95)
circos.clear()
par(old)

# 6j  EGFR inputs to EGR1 ----
d <- read_table("Figure6J_selected_allocations.csv") |>
  pivot_longer(c(fidelity, specificity_lr), names_to = "metric", values_to = "fraction") |>
  mutate(annotation = factor(annotation, levels = populations),
         ligand = factor(ligand, levels = rev(names(ligands))),
         metric = factor(metric, levels = c("fidelity", "specificity_lr")),
         percent = 100 * fraction)

print(ggplot(d, aes(annotation, ligand, fill = fraction)) + geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = if_else(percent < 0.01, "<0.01", sprintf("%.2f", percent)),
    colour = fraction > 0.13), size = 3) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "#243845"), guide = "none") +
  scale_fill_gradientn(colours = c("#F1F4F5", "#BDCDD8", "#698DA8", "#204C6B"), transform = "sqrt",
    limits = c(0, 0.5), breaks = c(0, 0.05, 0.2, 0.5), labels = scales::label_percent(), name = "Allocation",
    guide = guide_colourbar(title.position = "top", barwidth = grid::unit(35, "mm"), barheight = grid::unit(2, "mm"))) +
  facet_wrap(~metric, labeller = as_labeller(c(fidelity = "Fidelity", specificity_lr = "Fixed-LR specificity"))) +
  scale_x_discrete(labels = c(Tumor = "Tumor", Epithelium = "Epi."), expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) + labs(x = NULL, y = NULL) +
  theme(panel.grid.major = element_blank(), strip.text = element_text(size = 8),
    axis.text = element_text(size = 8), panel.spacing = grid::unit(3, "mm")))
