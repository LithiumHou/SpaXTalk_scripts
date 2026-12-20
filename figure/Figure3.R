# Figure 3. Epithelial signaling in Crohn’s disease ----
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggalluvial)
library(ggrepel)
library(patchwork)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
results <- file.path(SPAX_DOWNSTREAM, "data")
tables <- file.path(root, "xenium_figures/main/Figure3/tables")
read_table <- function(name) read.csv(file.path(tables, name))

ligand_colours <- c(LAMC1 = "#9873B1", NRG1 = "#319B8F")
condition_labels <- c(HC5 = "HC", UL6 = "UL")
region_labels <- c(HC5 = "HC · R1", UL6 = "UL · R2")

theme_set(theme_minimal(base_size = 9, base_family = "sans") + theme(
  plot.title = element_blank(), plot.subtitle = element_blank(), plot.caption = element_blank(),
  axis.title = element_text(size = 9), axis.text = element_text(size = 8.5, colour = "#263445"),
  strip.text = element_text(size = 9, face = "bold"), legend.title = element_text(size = 8),
  legend.text = element_text(size = 8), legend.position = "bottom",
  legend.key.size = grid::unit(2.5, "mm"), legend.spacing.x = grid::unit(1, "mm"),
  legend.margin = margin(0, 0, 0, 0), panel.spacing = grid::unit(2, "mm"),
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#E7EBEE", linewidth = 0.2),
  plot.margin = margin(7, 3, 2, 3)
))

# Shared fields of view for panels c–e and g
windows <- read_table("spatial_windows.csv")
zooms <- read_table("network_windows.csv") |>
  left_join(select(windows, alias, wx = xmin, wy = ymin), by = "alias") |>
  mutate(xmin = xmin - wx, xmax = xmax - wx, ymin = ymin - wy, ymax = ymax - wy)
region_cells <- read_table("Figure3G_background.csv")
scale_bar <- tibble(alias = "HC5", x = 25, xend = 125, y = -20)

# 3a  Pathways from LAMC1 and NRG1 to transcriptional responses ----
flows <- read_table("Figure3A_pathway_flows.csv") |>
  mutate(ligand = factor(ligand, c("NRG1", "LAMC1")),
         component = factor(component, c("ERBB3", "ERBB2", "ITGAV", "ITGA6", "Other integrins")),
         response = factor(response, c("HIF1A", "ATF4", "ARHGAP35", "Other responses")))

print(ggplot(flows, aes(axis1 = ligand, axis2 = component, axis3 = response, y = prs)) +
  geom_alluvium(aes(fill = ligand), width = 0.12, alpha = 0.7, knot.pos = 0.4) +
  geom_stratum(width = 0.12, fill = "#F4F6F8", colour = "#778896", linewidth = 0.25) +
  geom_text(stat = "stratum", aes(label = after_stat(ifelse(x == 1, as.character(stratum), ""))),
    nudge_x = -0.13, hjust = 1, size = 2.85) +
  geom_text(stat = "stratum", aes(label = after_stat(ifelse(x == 2,
    ifelse(stratum == "Other integrins", "Other\nintegrins", as.character(stratum)), ""))),
    size = 2.8, lineheight = 0.9) +
  geom_text(stat = "stratum", aes(label = after_stat(ifelse(x == 3,
    ifelse(stratum == "Other responses", "Other\nresponses", as.character(stratum)), ""))),
    nudge_x = 0.13, hjust = 0, size = 2.85, lineheight = 0.9) +
  scale_fill_manual(values = ligand_colours, guide = "none") +
  scale_x_discrete(limits = c("Ligand", "Receptor", "Response"), expand = expansion(add = c(0.55, 0.75))) +
  scale_y_continuous(breaks = c(0, 20, 40, 60), expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = NULL, y = "PRS") + theme(panel.grid.major.x = element_blank(),
    axis.text.x = element_text(size = 8.5), axis.title.y = element_text(size = 8.5),
    plot.margin = margin(8, 1, 1, 1)))

# 3b  Fidelity and ligand specificity ----
metrics <- read_table("Figure3B_displayed_metrics.csv")
bars <- metrics |> pivot_longer(c(fidelity, specificity_ligand), names_to = "metric", values_to = "value") |>
  mutate(position = if_else(metric == "fidelity", -value, value),
    label_x = position + if_else(metric == "fidelity", -0.018, 0.018),
    side = if_else(metric == "fidelity", 1, 0),
    tf = factor(tf, levels = c("ARHGAP35", "ATF4", "HIF1A")),
    ligand = factor(ligand, levels = c("LAMC1", "NRG1")))
print(ggplot(bars, aes(position, tf, fill = metric)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "#768899") +
  geom_col(width = 0.62, position = "identity", show.legend = TRUE) +
  geom_text(data = filter(bars, prs > 0), aes(x = label_x, label = scales::percent(value, accuracy = 0.1),
    hjust = side), size = 2.75, show.legend = FALSE) +
  geom_point(data = filter(metrics, prs == 0), aes(x = 0, y = tf), inherit.aes = FALSE,
    shape = 4, size = 2, colour = "#82909D") +
  geom_text(data = filter(metrics, prs == 0), aes(x = 0.05, y = tf), inherit.aes = FALSE,
    label = "Not retained", hjust = 0, size = 2.7, colour = "#6E7E8C") +
  facet_grid(ligand ~ ., switch = "y") +
  scale_fill_manual(values = c(fidelity = "#467FA6", specificity_ligand = "#C78458"),
    breaks = c("fidelity", "specificity_ligand"), labels = c("Fidelity", "Ligand specificity"), name = NULL) +
  scale_x_continuous(breaks = c(-0.2, 0, 0.2, 0.4, 0.6), labels = function(x) scales::percent(abs(x))) +
  coord_cartesian(xlim = c(-0.35, 0.84), clip = "off") +
  labs(x = NULL, y = NULL) +
  theme(panel.grid.major.y = element_blank(), strip.placement = "outside", strip.text.y.left = element_text(angle = 0),
    axis.text = element_text(size = 8), legend.text = element_text(size = 8),
    legend.key.size = grid::unit(2, "mm"), legend.spacing.x = grid::unit(0.5, "mm"),
    panel.spacing.y = grid::unit(2, "mm"), plot.margin = margin(8, 1, 0, 0)))
# 3c  LAMC1 and NRG1 inputs across tissue sections ----
maps <- readRDS(file.path(results, "xenium5k_epithelium_spatial.rds"))$cross[c("RUN1_SLIDE2_S7", "RUN3_SLIDE1_S2")]
names(maps) <- c("HC5", "UL6")
background <- bind_rows(lapply(maps, attr, "cells_all"), .id = "alias") |>
  group_by(alias) |> mutate(x = x - min(x), y = y - min(y)) |> ungroup()
cells <- bind_rows(maps, .id = "alias") |>
  left_join(select(windows, alias, dx, dy), by = "alias") |>
  mutate(x = x - dx, y = y - dy,
         input = paste((score1 > 0) + (score1 > 0.5), (score2 > 0) + (score2 > 0.5), sep = ":"))

input_colours <- c("0:0" = "#E6E9ED", "1:0" = "#D5C3DF", "2:0" = "#9972B1",
                   "0:1" = "#BCE0D8", "0:2" = "#349B8D", "1:1" = "#B0BDCA",
                   "2:1" = "#847DAD", "1:2" = "#558D9E", "2:2" = "#283B51")
key <- expand_grid(lamc1 = 0:2, nrg1 = 0:2) |> mutate(input = paste(lamc1, nrg1, sep = ":"))
boxes <- windows |> mutate(region = if_else(alias == "HC5", "R1", "R2"))

print(((ggplot() +
  geom_point(data = background, aes(x, y), colour = "#CDD3D8", size = 0.065, stroke = 0) +
  geom_point(data = filter(cells, input != "0:0") |> arrange(score1*score2),
    aes(x, y, colour = input), size = 0.23, stroke = 0) +
  geom_rect(data = boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    colour = "#25384C", fill = NA, linewidth = 0.4) +
  geom_text(data = boxes, aes(x = xmin, y = ymax+250, label = region), hjust = 0, size = 2.8) +
  annotate("segment", x = 100, xend = 600, y = -180, yend = -180, linewidth = 0.5) +
  annotate("text", x = 100, y = -700, label = "500 µm", hjust = 0, size = 2.8) +
  facet_wrap(~alias, nrow = 1, labeller = labeller(alias = condition_labels)) +
  coord_equal(xlim = c(0, 6800), ylim = c(-1000, 7350), expand = FALSE) +
  scale_colour_manual(values = input_colours, guide = "none") + theme_void(base_size = 8.5) +
  theme(strip.text = element_text(face = "bold",
    size = 8.5), plot.margin = margin(8, 0, 0, 0), panel.spacing = grid::unit(1, "mm"))) /
  (ggplot(key, aes(nrg1, lamc1, fill = input)) +
    geom_tile(colour = "white", linewidth = 0.2) + scale_fill_manual(values = input_colours, guide = "none") +
    scale_x_continuous(breaks = 0:2, labels = c("0", "L", "H"), expand = expansion(0)) +
    scale_y_continuous(breaks = 0:2, labels = c("0", "L", "H"), expand = expansion(0)) +
    coord_equal() + labs(x = "NRG1–ITGB4", y = "LAMC1–ITGB4") +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
      axis.title = element_text(size = 7.8), axis.text = element_text(size = 7.8), plot.margin = margin(0, 1, 0, 1)))) +
  plot_layout(heights = c(2.35, 1)))

# 3d  Overlap of the two inputs’ cellular sources ----
overlap <- read_table("Figure3D_displayed_overlap.csv")

print(ggplot() +
  annotate("rect", xmin = 0, xmax = 600, ymin = 0, ymax = 600, fill = "#F6F7F8", colour = "#B9C4CE", linewidth = 0.25) +
  geom_point(data = region_cells, aes(x, y), colour = "#BFC8D0", size = 0.28, stroke = 0) +
  geom_point(data = overlap, aes(x, y, fill = overlap), size = 0.85, shape = 21, stroke = 0.12, colour = "white") +
  geom_rect(data = zooms, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    fill = NA, colour = "#263445", linewidth = 0.35, linetype = 2) +
  geom_segment(data = scale_bar, aes(x, xend = xend, y = y, yend = y), linewidth = 0.5) +
  geom_text(data = scale_bar, aes(x = x, y = -65, label = "100 µm"), hjust = 0, size = 2.9) +
  facet_wrap(~alias, labeller = labeller(alias = region_labels)) +
  coord_equal(xlim = c(0, 600), ylim = c(-100, 600), expand = FALSE) +
  scale_fill_gradientn(colours = c("#D99E72", "#FAF4E8", "#258D84"), limits = c(0, 1),
    breaks = c(0, 0.5, 1), name = "Source overlap",
    guide = guide_colourbar(barwidth = grid::unit(23, "mm"), barheight = grid::unit(2.5, "mm"),
      title.position = "top", title.hjust = 0.5)) +
  labs(x = NULL, y = NULL) + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    axis.text = element_blank(), legend.box.spacing = grid::unit(0, "mm")))

# 3e  Individual senders and receivers in the two smaller regions ----
edges <- read_table("Figure3E_displayed_edges.csv")
senders <- edges |> group_by(alias, sender, sender_x, sender_y) |>
  summarise(role = if (any(sender_has_both_ligands)) "Both ligands" else
    if (any(input == "LAMC1")) "LAMC1 only" else "NRG1 only", .groups = "drop") |>
  transmute(alias, cell = sender, x = sender_x, y = sender_y, role)
receivers <- edges |> distinct(alias, receiver, receiver_x, receiver_y) |>
  transmute(alias, cell = receiver, x = receiver_x, y = receiver_y, role = "Receiver")
bg <- region_cells |>
  select(alias, x, y) |>
  left_join(zooms, by = "alias") |>
  filter(between(x, xmin - 25, xmax + 25), between(y, ymin - 25, ymax + 25)) |>
  mutate(x = x - xmin, y = y - ymin)
bar <- tibble(alias = "HC5", x = -15, xend = 10, y = -29)

print(ggplot() +
  geom_point(data = bg, aes(x, y), size = 0.65, colour = "#E1E6EA", stroke = 0) +
  annotate("rect", xmin = 0, xmax = 100, ymin = 0, ymax = 100, fill = NA,
    colour = "#9DA9B4", linewidth = 0.25, linetype = 2) +
  geom_curve(data = filter(edges, input == "LAMC1"), aes(x = sender_x, y = sender_y, xend = receiver_x, yend = receiver_y,
    colour = input, linewidth = fraction_of_receiver_lr), curvature = 0.16, alpha = 0.7) +
  geom_curve(data = filter(edges, input == "NRG1"), aes(x = sender_x, y = sender_y, xend = receiver_x, yend = receiver_y,
    colour = input, linewidth = fraction_of_receiver_lr), curvature = -0.16, alpha = 0.7) +
  geom_point(data = senders, aes(x, y, shape = role, fill = role), size = 1.75, stroke = 0.3, colour = "#334354") +
  geom_point(data = receivers, aes(x, y, shape = role, fill = role), size = 1.05, stroke = 0.3, colour = "#334354") +
  geom_segment(data = bar, aes(x, xend = xend, y = y, yend = y), linewidth = 0.45) +
  geom_text(data = bar, aes(x = x, y = -41, label = "25 µm"), hjust = 0, size = 2.9) +
  facet_wrap(~alias, labeller = labeller(alias = condition_labels)) +
  coord_equal(xlim = c(-28, 128), ylim = c(-47, 128), expand = FALSE) +
  scale_colour_manual(values = ligand_colours) +
  scale_linewidth_continuous(limits = c(0, 1), range = c(0.12, 0.85), breaks = c(0.25, 1), labels = scales::percent) +
  scale_shape_manual(values = c("Receiver" = 21, "Both ligands" = 23, "LAMC1 only" = 21, "NRG1 only" = 21)) +
  scale_fill_manual(values = c("Receiver" = "white", "Both ligands" = "#E7B65B", "LAMC1 only" = "#9873B1", "NRG1 only" = "#319B8F")) +
  guides(colour = guide_legend(order = 1, override.aes = list(linewidth = 0.6)),
    linewidth = guide_legend(order = 2),
    shape = guide_legend(order = 3, nrow = 2, byrow = TRUE, override.aes = list(size = 1.75)),
    fill = guide_legend(order = 3, nrow = 2, byrow = TRUE)) +
  labs(colour = "Input", linewidth = "Sender fidelity", shape = NULL, fill = NULL, x = NULL, y = NULL) +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text = element_blank(), legend.box = "vertical",
    legend.spacing.y = grid::unit(0, "mm"), legend.box.spacing = grid::unit(0, "mm"),
    legend.key.width = grid::unit(4, "mm"), legend.text = element_text(size = 7.8),
    legend.title = element_text(size = 7.8), panel.spacing = grid::unit(1, "mm"), plot.margin = margin(8, 1, 0, 1)))

# 3f  Observed and expected MYB expression and the pooled joint coefficient ----
paired <- read_table("Figure3F_MYB_observed_expected.csv") |>
  mutate(condition = if_else(condition == "ULCER", "UL", condition), ratio = log2(observed / expected)) |>
  summarise(nrg1 = ratio[group == "NRG1 only"], both = ratio[group == "Both inputs"],
            fill = if (any(support == "Low support")) "Low support" else first(condition),
            .by = c(alias, condition))
pooled <- read_table("Figure3F_joint_estimates.csv") |> filter(alias == "Pooled")

print((ggplot(paired, aes(nrg1, both)) +
  geom_abline(slope = 1, intercept = 0, colour = "#9DAAB5", linewidth = 0.35, linetype = 2) +
  geom_vline(xintercept = 0, colour = "#DAE1E6", linewidth = 0.25) +
  geom_hline(yintercept = 0, colour = "#DAE1E6", linewidth = 0.25) +
  geom_point(aes(fill = fill, colour = condition), shape = 21, size = 2.2, stroke = 0.65) +
  geom_text_repel(data = filter(paired, alias %in% c("HC5", "UL6", "UL1")), aes(label = condition),
    size = 2.65, seed = 14, box.padding = 0.25, min.segment.length = 0, max.overlaps = Inf,
    max.iter = 10000, show.legend = FALSE) +
  scale_fill_manual(values = c(HC = "#467FA6", UL = "#C78458", `Low support` = "white"),
    breaks = c("HC", "UL", "Low support"), name = NULL) +
  scale_colour_manual(values = c(HC = "#467FA6", UL = "#C78458"), guide = "none") +
  scale_x_continuous(breaks = c(0, 0.5)) + scale_y_continuous(breaks = c(-0.5, 0)) +
  coord_equal(xlim = c(-0.18, 0.85), ylim = c(-0.6, 0.2), expand = FALSE, clip = "off") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(colour = "#566B7D", size = 2))) +
  labs(x = "NRG1 only\nlog₂(MYB O/E)", y = "Both inputs\nlog₂(MYB O/E)") +
  theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    axis.text = element_text(size = 8), axis.title = element_text(size = 8),
    legend.text = element_text(size = 7.8), legend.box.spacing = grid::unit(0, "mm"),
    legend.key.size = grid::unit(2, "mm"), plot.margin = margin(8, 1, 0, 0))) /
  (ggplot(pooled, aes(g, 1)) +
    geom_vline(xintercept = 0, linewidth = 0.25, linetype = 2, colour = "#9DAAB5") +
    geom_segment(aes(x = g-1.96*se, xend = g+1.96*se, yend = 1), linewidth = 0.5, colour = "#315A7B") +
    geom_point(shape = 18, size = 2.2, colour = "#315A7B") +
    scale_x_continuous(limits = c(-0.8, 0.05), breaks = c(-0.8, -0.4, 0)) +
    scale_y_continuous(limits = c(0.8, 1.2)) + labs(x = "Pooled coefficient (g)", y = NULL) +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text.y = element_blank(),
      axis.title.x = element_text(size = 8), axis.text.x = element_text(size = 7.8),
      plot.margin = margin(0, 1, 0, 8))) + plot_layout(heights = c(4, 1)))

# 3g  Local joint contribution to MYB expression ----
contribution <- read_table("Figure3G_contribution.csv") |> arrange(abs(l2))

print(ggplot() +
  annotate("rect", xmin = 0, xmax = 600, ymin = 0, ymax = 600, fill = "#F5F6F7", colour = "#AAB7C3", linewidth = 0.3) +
  geom_point(data = region_cells, aes(x, y), colour = "#CDD3D8", size = 0.16, stroke = 0) +
  geom_point(data = filter(region_cells, annotation == "Epithelium"), aes(x, y),
    colour = "#B7C0C8", size = 0.20, stroke = 0) +
  geom_point(data = contribution, aes(x, y, fill = l2), shape = 21, colour = "white", size = 1.15, stroke = 0.12) +
  geom_rect(data = zooms, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
    colour = "#263445", fill = NA, linewidth = 0.3, linetype = 2) +
  geom_segment(data = scale_bar, aes(x, xend = xend, y = y, yend = y), linewidth = 0.45) +
  geom_text(data = scale_bar, aes(x = x, y = -72, label = "100 µm"), hjust = 0, size = 2.9) +
  facet_wrap(~alias, labeller = labeller(alias = region_labels)) +
  coord_equal(xlim = c(0, 600), ylim = c(-105, 600), expand = FALSE) +
  scale_fill_stepsn(colours = c("#2B2C7C", "#138E95", "#DDAE31"), limits = c(-0.75, 0),
    breaks = c(-0.5, -0.25), name = "MYB joint contribution (log₂)",
    guide = guide_coloursteps(show.limits = TRUE, barwidth = grid::unit(30, "mm"),
      barheight = grid::unit(2.5, "mm"), title.position = "top", title.hjust = 0.5)) +
  labs(x = NULL, y = NULL) + theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(), axis.text = element_blank(),
    legend.box.spacing = grid::unit(0, "mm")))

# 3h  Cell composition within 50 µm of epithelial receivers ----
types <- c("Epithelium", "Fib: Stromal 2", "Fib: Stromal 1", "Fib: Myofibroblasts", "Macrophages", "T-Cells")

# Asterisks mark populations supplying at least 5% of either input on average.
sections <- read_table("Figure3F_joint_estimates.csv") |> filter(alias != "Pooled")
source_types <- read.csv(file.path(results, "story/x_senders.csv")) |>
  semi_join(sections, by = "sample") |>
  group_by(sample, lr, sender_label) |> summarise(value = sum(value), .groups = "drop") |>
  group_by(sample, lr) |> mutate(fraction = value / sum(value)) |> ungroup() |>
  complete(nesting(sample, lr), sender_label, fill = list(fraction = 0)) |>
  group_by(sender_label, lr) |> summarise(fraction = mean(fraction), .groups = "drop") |>
  filter(fraction >= 0.05) |> pull(sender_label)
composition <- read_table("neighbour_composition.csv") |>
  filter(neighbour %in% types) |>
  mutate(group = factor(group, c("Non-coactive", "Other coactive", "Top quintile")),
         neighbour = factor(neighbour, rev(types)))
labels <- sub("Myofibroblasts", "Myofib.", sub("^Fib: ", "", types))
labels <- setNames(paste0(labels, ifelse(types %in% source_types, " *", "")), types)

print(ggplot(composition, aes(group, neighbour)) +
  geom_point(aes(size = fraction, fill = enrichment), shape = 21, colour = "#8693A0", stroke = 0.2) +
  scale_size_area(max_size = 3.1, breaks = c(0.05, 0.2, 0.5), labels = scales::percent, name = "Neighbor fraction") +
  scale_fill_gradient2(low = "#467FAE", mid = "#F7F7F7", high = "#C77D64", midpoint = 0,
    na.value = "#D4DAE0", breaks = c(0, 1, 2), name = "log₂ enrichment",
    guide = guide_colourbar(barwidth = grid::unit(24, "mm"), barheight = grid::unit(2, "mm"),
      title.position = "top", order = 2)) +
  scale_y_discrete(labels = labels, expand = expansion(add = 0.6)) +
  scale_x_discrete(labels = c("Non-coactive" = "Non-co.", "Other coactive" = "Other co.", "Top quintile" = "Top 20%")) +
  guides(size = guide_legend(title.position = "top", order = 1, override.aes = list(fill = "#D4DAE0"))) +
  facet_wrap(~alias, labeller = labeller(alias = condition_labels)) + labs(x = NULL, y = NULL) +
  theme(panel.grid.major = element_line(colour = "#EEF1F3"), legend.box = "vertical", legend.location = "plot",
    legend.box.spacing = grid::unit(0, "mm"), legend.spacing.y = grid::unit(0, "mm"),
    axis.text.x = element_text(size = 7.8, angle = 40, hjust = 1), axis.text.y = element_text(size = 7.8),
    legend.text = element_text(size = 7.8), legend.title = element_text(size = 7.8),
    panel.spacing = grid::unit(1, "mm"),
    legend.key.width = grid::unit(3, "mm")))
