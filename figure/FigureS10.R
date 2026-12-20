# Supplementary Figure 10. EGFR ligands, sender populations and EGR1 input ----
library(ggplot2)
library(dplyr)

.a <- commandArgs(FALSE); PAPER_CODE <- normalizePath(file.path(dirname(sub("^--file=", "", .a[grep("^--file=", .a)][1])), ".."))
source(file.path(PAPER_CODE, "config/paths.R"))
root <- SPAX_FIGURE_TABLES
# The panel tables for this figure retain the S9 prefix.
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

# S10a  AREG and BTC inputs in the epithelium ----
bins <- bind_rows(lapply(c("P1", "P2", "P5"), function(id) {
  readRDS(file.path(results, paste0("spatial16_", id, "CRC.rds"))) |>
    filter(total > 0) |>
    transmute(patient = id, px = x - min(x), py = y - min(y), annotation,
              state = factor((score1 > 0) + 2 * (score2 > 0), 0:3, c("Neither", "AREG", "BTC", "Both")))
}))
bars <- distinct(bins, patient) |> slice_head(n = 1)

print(ggplot(bins, aes(px, py)) + geom_tile(fill = "#EDF0F3", width = 16, height = 16) +
  geom_tile(data = filter(bins, annotation == "Epithelium"), aes(fill = state), width = 16, height = 16) +
  geom_segment(data = bars, aes(x = 100, xend = 1100, y = -200, yend = -200), inherit.aes = FALSE, linewidth = 0.5) +
  geom_text(data = bars, aes(x = 600, y = -500, label = "1 mm"), inherit.aes = FALSE, size = 3) +
  facet_wrap(~patient, nrow = 1) + coord_equal(clip = "off") +
  scale_fill_manual(values = c(Neither = "#B9C5CE", AREG = "#D98B2B", BTC = "#329E9A", Both = "#382846"), name = "EGFR inputs") +
  labs(x = NULL, y = NULL) + theme(axis.text = element_blank(), panel.grid = element_blank()))

# S10b  Distribution of source overlap across receiving bins ----
d <- read_table("S9b_source_overlap.csv")
patients <- c(P1 = "#328E85", P2 = "#C9823C", P5 = "#8872AB")

print(ggplot(d, aes(overlap, colour = patient)) + stat_ecdf(linewidth = 0.6, pad = TRUE) +
  facet_wrap(~annotation, ncol = 1) + scale_colour_manual(values = patients, name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(labels = percent, breaks = c(0, 0.5, 1)) +
  coord_cartesian(xlim = c(0, 1)) + labs(x = "Source overlap", y = "Receiver fraction"))

# S10c  Contribution of each ligand to total EGFR input ----
ligands <- c(AREG = "#D98B2B", BTC = "#329E9A", EREG = "#467FAE", TGFA = "#AC7191",
             HBEGF = "#849D5C", EGF = "#A3AAB2", EPGN = "#D0D4D9")
d <- read_table("S9c_complete_EGFR_composition.csv") |>
  mutate(ligand = factor(ligand, levels = names(ligands)))

print(ggplot(d, aes(fraction, label, fill = ligand)) +
  geom_col(width = 0.7, position = position_stack(reverse = TRUE), orientation = "y") +
  geom_text(data = filter(d, ligand == "BTC"), aes(x = 1.03, y = label, label = scales::percent(fraction, accuracy = 0.1)),
    inherit.aes = FALSE, hjust = 0, size = 3) +
  annotate("text", x = 1.12, y = 6.7, label = "BTC", size = 3, fontface = "bold") +
  scale_fill_manual(values = ligands, name = NULL, drop = FALSE) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = percent, expand = expansion(mult = c(0, 0.25))) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.2))) +
  guides(fill = guide_legend(ncol = 4, byrow = TRUE)) + labs(x = "EGFR input CCC share", y = NULL) +
  theme(panel.grid = element_blank()))

# S10d  Sender population fidelity for AREG, BTC and EREG ----
d <- read_table("S9d_source_population_fidelity.csv")
colour_bar <- guide_colourbar(title.position = "top", barwidth = grid::unit(35, "mm"), barheight = grid::unit(2, "mm"))

print(ggplot(d, aes(ligand, sender_type, fill = fidelity)) + geom_tile(colour = "white", linewidth = 0.2) +
  facet_grid(~patient + receiver_type, labeller = labeller(receiver_type = c(Epithelium = "Epi.", Tumor = "Tumor"))) +
  scale_fill_viridis_c(limits = c(0, 1), labels = percent, name = "Sender-population fidelity", guide = colour_bar) +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid = element_blank()))

# S10e  EGR1 input fidelity in tumor and epithelium ----
d <- read_table("S9e_full_EGR1_input_fidelity.csv") |>
  mutate(fidelity = PRS / sum(PRS), .by = annotation) |>
  mutate(input = factor(input, c("EGFR", "MMP2–MMP14", "Other")))

print(ggplot(d, aes(fidelity, annotation, fill = input)) +
  geom_col(width = 0.65, position = position_stack(reverse = TRUE), orientation = "y") +
  geom_text(aes(label = if_else(fidelity > 0.03, scales::percent(fidelity, accuracy = 0.1), "")),
    position = position_stack(vjust = 0.5, reverse = TRUE), size = 3, colour = "white") +
  scale_fill_manual(values = c(EGFR = "#416F96", `MMP2–MMP14` = "#946A8B", Other = "#C8D1D9"), name = NULL) +
  scale_x_continuous(breaks = c(0, 0.5, 1), labels = percent, expand = expansion(0)) +
  labs(x = "Full-network EGR1 fidelity", y = NULL) + theme(panel.grid = element_blank()))
