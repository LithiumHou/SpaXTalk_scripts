# Figure 4. CXCR4 signaling in macrophages ----
library(ggplot2)
library(dplyr)
library(circlize)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
tables <- file.path(root, "xenium_figures/main/Figure4/tables")
read_table <- function(name) read.csv(file.path(tables, name))

ligand_cols <- c(MIF = "#9A648B", CXCL12 = "#268F88", Other = "#CFD6DC")
section_cols <- c(UL2 = "#376F96", UL6 = "#BE784D")

# Tissue coordinates and regions used across the spatial maps.
cells <- readRDS(file.path(root, "xenium_figures/inputs/Figure4_CXCR4_inputs.rds")) |>
  lapply(function(section) {
    section$cells |> mutate(x = x - min(x), y = y - min(y))
  })
regions <- read_table("Figure4B_spatial_regions.csv")
ul6 <- read_table("Figure4H_spatial_fidelity_strength.csv")

# Both windows are centred on the receiver at (50, 50) in the local map.
centres <- read_table("Figure4E_receivers.csv") |>
  filter(rx == 50, ry == 50) |>
  inner_join(cells$UL2, by = c("receiver" = "cell"))

region_cells <- function(radius, offset) {
  bind_rows(lapply(seq_len(nrow(centres)), function(i) {
    r <- centres[i, ]
    cells$UL2 |>
      filter(abs(x - r$x) < radius, abs(y - r$y) < radius) |>
      transmute(cell, region = r$region, x = x - (r$x - offset), y = y - (r$y - offset))
  }))
}

theme_set(theme_minimal(base_size = 8.5, base_family = "sans") + theme(
  plot.title = element_blank(), plot.subtitle = element_blank(), plot.caption = element_blank(),
  axis.title = element_text(size = 8.5), axis.text = element_text(size = 8, colour = "#283C4D"),
  strip.text = element_text(size = 8.5, face = "bold"), legend.title = element_text(size = 8), legend.text = element_text(size = 7.8),
  legend.position = "bottom", legend.location = "plot", legend.margin = margin(0),
  legend.key.size = grid::unit(2.5, "mm"), legend.spacing.x = grid::unit(0.5, "mm"),
  legend.box.spacing = grid::unit(0.5, "mm"), panel.spacing = grid::unit(2, "mm"),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#E6EBEF", linewidth = 0.2),
  plot.margin = margin(8, 3, 3, 2)
))

# 4a  CXCR4 fidelity and specificity across cell types ----
d <- read_table("Figure4A_celltype_selectivity.csv")
cell_types <- d |> arrange(row) |> pull(annotation) |> unique()
mac <- match("Macrophages", cell_types)

print(ggplot(d) +
  annotate("rect", xmin = -1.08, xmax = 1.08, ymin = mac - 0.48, ymax = mac + 0.48, fill = "#E7EDF2", colour = NA) +
  geom_hline(yintercept = seq(0.5, length(cell_types) + 0.5, 1), colour = "#E5EBEF", linewidth = 0.18) +
  geom_col(aes(x, row, fill = section), width = 0.27, orientation = "y", position = "identity") +
  geom_vline(xintercept = 0, colour = "#4D6678", linewidth = 0.25) +
  geom_point(data = filter(d, low_support), aes(x, row, shape = "Low support"), size = 1.05,
    stroke = 0.25, fill = "white", colour = "#344D60") +
  annotate("text", x = -0.57, y = length(cell_types) + 0.85, label = "Fidelity", fontface = "bold", size = 2.9) +
  annotate("text", x = 0.57, y = length(cell_types) + 0.85, label = "Specificity", fontface = "bold", size = 2.9) +
  scale_fill_manual(values = section_cols, labels = c(UL2 = "UL I", UL6 = "UL II"), name = NULL) +
  scale_shape_manual(values = c(`Low support` = 22), name = NULL) +
  scale_x_continuous(breaks = c(-1, -0.5, 0, 0.5, 1), labels = c("100", "50", "0", "50", "100"), expand = expansion(0)) +
  scale_y_continuous(breaks = seq_along(cell_types), labels = cell_types, expand = expansion(0)) +
  coord_cartesian(xlim = c(-1.08, 1.08), ylim = c(0.45, length(cell_types) + 1.2), clip = "off") +
  guides(fill = guide_legend(order = 1, nrow = 1), shape = guide_legend(order = 2, override.aes = list(size = 1.5))) +
  labs(x = "CXCR4 → ATF4 (%)", y = NULL) +
  theme(
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text.y = element_text(size = 7.8),
    axis.text.x = element_text(size = 7.8), legend.box = "horizontal", legend.text = element_text(size = 7.6),
    legend.key.width = grid::unit(2.7, "mm"), plot.margin = margin(8, 4, 3, 2)
  ))

# 4b  MIF input fidelity in the first ulcerated section ----
receivers <- read_table("UL2_receivers.csv") |> filter(active)

print(ggplot() +
  geom_point(data = cells$UL2, aes(x, y), colour = "#D1DBE2", size = 0.08, stroke = 0) +
  geom_point(data = receivers, aes(x, y, colour = fidelity), size = 0.45, stroke = 0) +
  geom_rect(data = regions, aes(xmin = context_xmin, xmax = context_xmax, ymin = context_ymin,
    ymax = context_ymax), fill = NA, colour = "#293F50", linewidth = 0.35) +
  geom_text(data = regions, aes(x = context_xmin, y = context_ymax + 160, label = region), hjust = 0, size = 2.8) +
  annotate("segment", x = 200, xend = 1200, y = -180, yend = -180, linewidth = 0.5) +
  annotate("text", x = 200, y = -520, label = "1,000 µm", hjust = 0, size = 2.8) +
  annotate("text", x = max(cells$UL2$x) - 100, y = max(cells$UL2$y), label = "UL I",
    hjust = 1, vjust = 1, size = 3, fontface = "bold") +
  scale_colour_gradientn(
    colours = c(ligand_cols[["CXCL12"]], "#D2C995", ligand_cols[["MIF"]]), limits = c(0, 1),
    breaks = c(0, 0.5, 1), labels = scales::percent, name = "MIF → CXCR4 fidelity"
  ) +
  guides(colour = guide_colourbar(barwidth = grid::unit(42, "mm"),
    barheight = grid::unit(2.5, "mm"), title.position = "top", title.hjust = 0.5)) +
  coord_equal(xlim = c(0, max(cells$UL2$x) + 80), ylim = c(-650, max(cells$UL2$y) + 80), expand = FALSE) +
  theme_void(base_size = 8) +
  theme(
    legend.position = "bottom", legend.title = element_text(size = 8.5), legend.text = element_text(size = 8),
    plot.margin = margin(8, 2, 3, 2)
  ))

# 4c  Ligands and transcriptional responses linked by CXCR4 ----
flows <- read_table("Figure4C_module_flows.csv")
sources <- read_table("Figure4C_input_margins.csv")
targets <- read_table("Figure4C_response_margins.csv")

# Interpolate the upper and lower boundaries of each flow.
t <- seq(0, 1, length.out = 60)
u <- t^2 * (3 - 2 * t)
polygons <- bind_rows(lapply(seq_len(nrow(flows)), function(i) {
  z <- flows[i, ]
  lower <- (1 - u) * z$lo1 + u * z$lo2
  upper <- (1 - u) * z$hi1 + u * z$hi2
  tibble(id = i, source = z$source, x = c(t, rev(t)), y = c(lower, rev(upper)))
}))

print(ggplot() +
  geom_polygon(data = polygons, aes(x, y, group = id, fill = source), colour = "white", linewidth = 0.15, alpha = 0.85) +
  geom_rect(data = sources, aes(xmin = -0.03, xmax = 0, ymin = ymin, ymax = ymax, fill = source), colour = NA) +
  geom_rect(data = targets, aes(xmin = 1, xmax = 1.03, ymin = ymin, ymax = ymax), fill = "#647F91") +
  geom_text(data = sources, aes(x = -0.07, y = (ymin + ymax) / 2, label = label), hjust = 1, size = 2.5, lineheight = 1) +
  geom_text(data = targets, aes(x = 1.07, y = (ymin + ymax) / 2, label = label), hjust = 0, size = 2.5, lineheight = 1) +
  annotate("text", x = -0.07, y = 1.16, label = "Specificity", hjust = 1, size = 2.5, colour = "#425E73") +
  annotate("text", x = 1.07, y = 1.16, label = "Fidelity", hjust = 0, size = 2.5, colour = "#425E73") +
  annotate("text", x = 0.5, y = 1.27, label = "UL I", size = 2.8, fontface = "bold") +
  scale_fill_manual(values = ligand_cols, guide = "none") +
  coord_cartesian(xlim = c(-1, 1.72), ylim = c(-0.02, 1.34), expand = FALSE, clip = "off") +
  theme_void(base_size = 8) +
  theme(plot.margin = margin(8, 1, 3, 1)))

# 4d  Pathway contributions to ATF4 in the two sections ----
d <- read_table("Figure4D_family_fidelity.csv")
ribbons <- read_table("Figure4D_composition_ribbons.csv")
labels <- filter(d, section == "UL6") |>
  mutate(label = if_else(family %in% c("MIF", "CXCL"),
                         paste0(family, " ", scales::percent(fidelity, accuracy = 1)), family))
colours <- c(MIF = ligand_cols[["MIF"]], CXCL = ligand_cols[["CXCL12"]],
             MMP = "#6F91B0", THBS = "#C79A5F", SPP1 = "#A99BBD", TENASCIN = "#96AA91",
             COLLAGEN = "#B7B5AA", Other = "#D7DDE2")

print(ggplot() +
  geom_polygon(data = ribbons, aes(x, y, group = id, fill = family), colour = "white", linewidth = 0.15, alpha = 0.9) +
  geom_rect(data = d, aes(xmin = x - 0.035, xmax = x + 0.035, ymin = ymin, ymax = ymax,
    fill = family), colour = "white", linewidth = 0.15) +
  geom_text(data = filter(d, section == "UL2", family %in% c("MIF", "CXCL")), aes(x = 0.05,
    y = (ymin + ymax) / 2, label = scales::percent(fidelity, accuracy = 1)), hjust = 0, size = 2.65) +
  geom_text(data = labels, aes(x = 1.08, y = (ymin + ymax) / 2, label = label), hjust = 0, size = 2.55) +
  scale_fill_manual(values = colours, guide = "none") +
  scale_x_continuous(breaks = c(0, 1), labels = c("UL I", "UL II"), expand = expansion(0)) +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = scales::percent, expand = expansion(0)) +
  coord_cartesian(xlim = c(-0.06, 2.12), ylim = c(0, 1), clip = "off") +
  labs(x = "ATF4 input fidelity", y = NULL) +
  theme(
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    axis.text = element_text(size = 7.7), axis.title.x = element_text(size = 7.8), plot.margin = margin(18, 2, 3, 1)
  ))

# 4e  Local sources of MIF and CXCL12 in regions R1 and R2 ----
bg <- region_cells(radius = 75, offset = 50)
edges <- read_table("Figure4E_source_edges.csv") |>
  select(region, sender, receiver, ligand, sender_fidelity) |>
  left_join(rename(bg, sender = cell, sx = x, sy = y), by = c("region", "sender")) |>
  left_join(rename(bg, receiver = cell, rx = x, ry = y), by = c("region", "receiver"))
receivers <- read_table("Figure4E_receivers.csv")
sources <- read_table("Figure4E_sources.csv")
dual_sources <- sources |> semi_join(receivers, by = c("region", "sender" = "receiver"))

print(ggplot() +
  annotate("rect", xmin = -25, xmax = 125, ymin = -25, ymax = 125, fill = "#F5F8FA", colour = "#B8C9D4", linewidth = 0.2) +
  geom_point(data = bg, aes(x, y), size = 0.25, stroke = 0, colour = "#CCD8E1") +
  annotate("rect", xmin = 0, xmax = 100, ymin = 0, ymax = 100, fill = NA, linetype = 2, colour = "#8BA1B2", linewidth = 0.25) +
  geom_curve(data = filter(edges, ligand == "MIF"), aes(sx, sy, xend = rx, yend = ry,
    colour = ligand, linewidth = sender_fidelity), curvature = 0.12, alpha = 0.5) +
  geom_curve(data = filter(edges, ligand == "CXCL12"), aes(sx, sy, xend = rx, yend = ry,
    colour = ligand, linewidth = sender_fidelity), curvature = -0.12, alpha = 0.65) +
  geom_point(data = sources, aes(sx, sy, shape = shared), fill = "white", colour = "#6B8292", size = 0.9, stroke = 0.2) +
  geom_point(data = receivers, aes(rx, ry, shape = "Receiver", fill = fidelity), colour = "#263F52", size = 1.8, stroke = 0.3) +
  geom_point(data = dual_sources, aes(sx, sy, shape = shared), fill = NA, colour = "#263F52",
    size = 1.1, stroke = 0.25, show.legend = FALSE) +
  annotate("segment", x = -18, xend = 7, y = -18, yend = -18, linewidth = 0.45) +
  annotate("text", x = -18, y = -30, label = "25 µm", hjust = 0, size = 2.5) +
  facet_wrap(~region, nrow = 1) +
  scale_colour_manual(values = ligand_cols, name = NULL) +
  scale_fill_gradientn(colours = c(ligand_cols[["CXCL12"]], "#D2C995", ligand_cols[["MIF"]]),
    limits = c(0, 1), guide = "none") +
  scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24, Receiver = 22),
    breaks = c("TRUE", "Receiver"), labels = c("Shared sender", "Receiver"), name = NULL) +
  scale_linewidth_continuous(limits = c(0, 1), range = c(0.08, 0.65), breaks = c(0.25, 1),
    labels = scales::percent, name = "Sender fidelity") +
  guides(
    colour = guide_legend(order = 1, nrow = 1, override.aes = list(linewidth = 0.6)),
    shape = guide_legend(order = 2, nrow = 1, override.aes = list(size = 1.7, fill = c("white", "#263F52"))),
    linewidth = guide_legend(order = 3, title.position = "left")
  ) +
  coord_equal(xlim = c(-33, 133), ylim = c(-35, 133), expand = FALSE) +
  theme_void(base_size = 8) +
  theme(
    strip.text = element_text(size = 8.5, face = "bold"), legend.position = "bottom", legend.box = "vertical", legend.spacing.y = grid::unit(0, "mm"),
    legend.text = element_text(size = 7.5), legend.title = element_text(size = 7.5), legend.key.width = grid::unit(3.5, "mm"), plot.margin = margin(8, 2, 3, 1)
  ))

# 4f  Sender populations contributing to each ligand ----
edges <- read_table("Figure4F_sender_network.csv")
targets <- c("UL2 · MIF", "UL2 · CXCL12", "UL6 · MIF", "UL6 · CXCL12")
senders <- edges |>
  group_by(population) |>
  summarise(total = sum(fidelity)) |>
  arrange(desc(total)) |>
  pull(population)
sectors <- c(targets, senders)
sector_cols <- setNames(rep("#CCD6DF", length(sectors)), sectors)
sector_cols[targets] <- rep(ligand_cols[c("MIF", "CXCL12")], 2)
labels <- c(Fibroblasts = "Fibroblasts", Macrophages = "Macroph.", "T-Cells" = "T cells",
            Plasma = "Plasma", Endothelium = "Endoth.", Epithelium = "Epith.", Other = "Other")

old_par <- par(mar = rep(0, 4), xpd = NA, ps = 8.5)
circos.clear()
circos.par(
  start.degree = 90, gap.after = c(rep(3, 3), 10, rep(3, length(senders) - 1), 10),
  track.margin = c(0.005, 0.005), cell.padding = rep(0, 4),
  canvas.xlim = c(-1.35, 1.35), canvas.ylim = c(-1.3, 1.3)
)
chordDiagram(edges[c("from", "to", "fidelity")], order = sectors, grid.col = sector_cols,
             col = unname(ligand_cols[edges$ligand]), transparency = 0.45,
             annotationTrack = "grid", preAllocateTracks = list(track.height = 0.18),
             link.sort = TRUE, link.decreasing = TRUE, link.border = NA)
circos.trackPlotRegion(track.index = 1, bg.border = NA, panel.fun = function(x, y) {
  sector <- get.cell.meta.data("sector.index")
  label <- if (sector %in% targets) sub("UL6", "UL II", sub("UL2", "UL I", sector)) else labels[[sector]]
  circos.text(get.cell.meta.data("xcenter"), 0, label, facing = "clockwise",
              niceFacing = TRUE, adj = c(0, 0.5), cex = 0.89, col = "#283F51")
})
circos.clear()
par(old_par)

# 4g  Maximum sender fidelity in regions R1 and R2 ----
d <- read_table("Figure4G_spatial_concentration.csv") |>
  mutate(ligand = factor(ligand, levels = c("MIF", "CXCL12")))
bg <- region_cells(radius = 300, offset = 300)
scale_bar <- tibble(region = "R2", ligand = factor("MIF", levels = c("MIF", "CXCL12")))

print(ggplot() +
  annotate("rect", xmin = 0, xmax = 600, ymin = 0, ymax = 600, fill = "#F7F9FA", colour = "#BFCBD4", linewidth = 0.2) +
  geom_point(data = bg, aes(x, y), colour = "#C3D0DA", size = 0.16, stroke = 0) +
  geom_point(data = d, aes(x, y, colour = pmin(leading, 1)), size = 0.62, stroke = 0) +
  annotate("rect", xmin = 250, xmax = 350, ymin = 250, ymax = 350, fill = NA, linetype = 2,
    colour = "#4C6477", linewidth = 0.25) +
  geom_segment(data = scale_bar, aes(x = 25, xend = 125, y = 25, yend = 25), linewidth = 0.4) +
  geom_text(data = scale_bar, aes(x = 25, y = -35), label = "100 µm", hjust = 0, size = 2.3) +
  facet_grid(region ~ ligand) +
  scale_colour_gradient(low = "#C6DAE4", high = "#245B7D", limits = c(0, 1), breaks = c(0, 0.5, 1),
    labels = scales::percent, name = "Maximum sender fidelity") +
  coord_equal(xlim = c(0, 600), ylim = c(-60, 600), expand = FALSE) +
  guides(colour = guide_colourbar(barwidth = grid::unit(26, "mm"),
    barheight = grid::unit(2, "mm"), title.position = "top", title.hjust = 0.5)) +
  theme_void(base_size = 8) +
  theme(
    strip.text = element_text(size = 8, face = "bold"), legend.position = "bottom",
    legend.title = element_text(size = 7.7), legend.text = element_text(size = 7.5), panel.spacing = grid::unit(1.5, "mm"), plot.margin = margin(8, 2, 3, 1)
  ))

# 4h  MIF input fidelity in the second ulcerated section ----
d <- ul6 |>
  mutate(band = factor(case_when(
    CXCL12 == 0 ~ "MIF only", fidelity <= 0.5 ~ "≤50%", fidelity <= 0.9 ~ "50–90%", TRUE ~ ">90% mix"
  ), levels = c("≤50%", "50–90%", ">90% mix", "MIF only")))

print(ggplot() +
  geom_point(data = cells$UL6, aes(x, y), colour = "#D1DBE2", size = 0.075, stroke = 0) +
  geom_point(data = d, aes(x, y, colour = band), size = 0.55, stroke = 0) +
  annotate("text", x = max(cells$UL6$x) - 100, y = max(cells$UL6$y), label = "UL II",
    hjust = 1, vjust = 1, size = 2.9, fontface = "bold") +
  annotate("segment", x = 150, xend = 1150, y = -180, yend = -180, linewidth = 0.45) +
  annotate("text", x = 150, y = -540, label = "1,000 µm", hjust = 0, size = 2.6) +
  scale_colour_manual(values = c("≤50%" = "#0072B2", "50–90%" = "#009E73", ">90% mix" = "#E69F00", "MIF only" = "#882255"),
    drop = FALSE, name = "MIF input fidelity",
    guide = guide_legend(ncol = 2, byrow = TRUE, title.position = "top", title.hjust = 0.5, override.aes = list(shape = 15, size = 2))) +
  coord_equal(xlim = c(0, max(cells$UL6$x) + 80), ylim = c(-750, max(cells$UL6$y) + 80), expand = FALSE) +
  theme_void(base_size = 8) +
  theme(
    legend.position = "bottom", legend.title = element_text(size = 7.8), legend.text = element_text(size = 7.2),
    legend.key.width = grid::unit(2, "mm"), legend.key.height = grid::unit(2, "mm"),
    legend.spacing.x = grid::unit(0, "mm"), plot.margin = margin(8, 2, 3, 1)
  ))

# 4i  CXCR4 communication strength in the same receivers ----
d <- ul6 |>
  arrange(total) |>
  mutate(band = cut(total, c(0, 0.01, 0.1, 1, Inf),
                    labels = c("≤0.01", "0.01–0.1", "0.1–1", ">1"), include.lowest = TRUE))

print(ggplot() +
  geom_point(data = cells$UL6, aes(x, y), colour = "#D1DBE2", size = 0.075, stroke = 0) +
  geom_point(data = d, aes(x, y, colour = band), size = 0.55, stroke = 0) +
  annotate("text", x = max(cells$UL6$x) - 100, y = max(cells$UL6$y), label = "UL II",
    hjust = 1, vjust = 1, size = 2.9, fontface = "bold") +
  annotate("segment", x = 150, xend = 1150, y = -180, yend = -180, linewidth = 0.45) +
  annotate("text", x = 150, y = -540, label = "1,000 µm", hjust = 0, size = 2.6) +
  scale_colour_manual(values = c("≤0.01" = "#3B0F70", "0.01–0.1" = "#287D8E", "0.1–1" = "#5DBE78", ">1" = "#E6AB02"),
    drop = FALSE, name = "CXCR4 CCC",
    guide = guide_legend(ncol = 2, byrow = TRUE, title.position = "top", title.hjust = 0.5, override.aes = list(shape = 15, size = 2))) +
  coord_equal(xlim = c(0, max(cells$UL6$x) + 80), ylim = c(-750, max(cells$UL6$y) + 80), expand = FALSE) +
  theme_void(base_size = 8) +
  theme(legend.position = "bottom", legend.title = element_text(size = 7.8), legend.text = element_text(size = 7.2),
    legend.key.width = grid::unit(2, "mm"), legend.key.height = grid::unit(2, "mm"),
    legend.spacing.x = grid::unit(0, "mm"),
    plot.margin = margin(8, 2, 3, 1)))
