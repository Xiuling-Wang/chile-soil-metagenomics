#!/usr/bin/env Rscript
# V64 Figure 6: evidence labels and readable abundance panel; V63 inputs unchanged.
# A: curated-marker carriers in the three selected MAGs (Methods 2.6 rule);
# B: their genome-size-normalised abundance per sample (15 retained libraries);
# C: to-scale gene neighbourhoods behind the prk-rbcL-rbcS and ppk1-pstS claims.
# Reads frozen project outputs only; no statistic is recomputed.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(ggtext)
  library(jsonlite)
})

# Markdown labels contain non-ASCII characters (middle dot, en dash); gridtext needs UTF-8.
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
stopifnot(l10n_info()[["UTF-8"]])

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || file.exists(args[2])) {
  stop("Usage: Rscript dissertation_v21/render_figure22.R <study-input-root> <new-output-dir>", call. = FALSE)
}
ROOT <- normalizePath(args[1], mustWork = TRUE)
OUT <- args[2]
dir.create(file.path(OUT, "source_data"), recursive = TRUE, showWarnings = FALSE)

IN <- c(
  assignments = "analysis/EM_CO_carrier_fix_2026-11-01/MAG_marker_assignments_cox_fixed.tsv",
  registry = "script/_functional_marker_registry.R",
  dram = "data/processed/metagenome_output/MAGs/dram/annotations.tsv",
  quality = "analysis/C03_C18_correction_2026-10-28/catalog_audit/MAG_all_source_quality_abundance.tsv",
  taxonomy = "data/processed/metagenome_output/MAGs/gtdb_taxonomy.tsv",
  abundance = "analysis/C03_C18_correction_2026-10-28/exclude_both/adopted/MAG_relative_percent_15_libraries.tsv",
  metadata = "analysis/C03_C18_correction_2026-10-28/exclude_both/adopted/metadata_15_libraries.tsv"
)
path <- function(key) file.path(ROOT, IN[[key]])
missing <- IN[!file.exists(file.path(ROOT, IN))]
if (length(missing)) stop("Missing inputs: ", paste(missing, collapse = ", "))

MAGS <- c("MAG122", "MAG138", "MAG156")
FONT <- "Arial"
PT <- ggplot2::.pt
INK <- "#1F2328"
MUTED <- "#6B737A"
RULE <- "#C9CED3"

# ---- Registry order and display labels (as in Figure 5B) --------------------
source(path("registry"))
registry <- functional_marker_registry %>% filter(tier == "primary")
module_labels <- c(
  nitrogen_transformations = "Nitrogen<br>transformations",
  pedogenic_resource_acquisition = "Mineral-resource<br>acquisition",
  alternative_energy_chemolithotrophy = "Alternative-energy<br>chemolithotrophy"
)
category_display <- c(
  "DNRA" = "Nitrite-to-ammonium reduction",
  "Organic-acid weathering" = "PQQ-biosynthesis markers",
  "Sulfur redox, direction unresolved" = "Sulfur redox (direction unresolved)",
  "Hydrogenase homologs" = "Hydrogenase homologues",
  "CBB carbon-fixation markers" = "CBB carbon fixation"
)
categories <- registry %>%
  distinct(module, category) %>%
  mutate(display = coalesce(unname(category_display[category]), category))
stopifnot(nrow(categories) == 16, all(categories$module %in% names(module_labels)))

# ---- Gene symbols: first KO alias; >=3 same-prefix genes are compressed ----
compress_symbols <- function(symbols) {
  s <- sort(unique(ifelse(grepl("^hya[AB]/", symbols), symbols, sub("/.*$", "", symbols))))
  m <- regmatches(s, regexec("^([a-z]{3})([A-Z])$", s))
  prefix <- vapply(m, function(x) if (length(x)) x[2] else NA_character_, "")
  out <- character()
  for (sym in s) {
    p <- prefix[match(sym, s)]
    if (!is.na(p) && sum(prefix == p, na.rm = TRUE) >= 3) {
      if (!any(startsWith(out, p))) {
        letters <- sort(vapply(m[which(prefix == p)], `[`, "", 3))
        out <- c(out, paste0(p, paste(letters, collapse = "")))
      }
    } else {
      out <- c(out, sym)
    }
  }
  paste(out, collapse = ", ")
}

# ---- Carrier calls (cox-corrected Figure 5 assignments, script 853) -----------
assign <- fread(path("assignments"))[MAG %in% MAGS]
carriers <- assign[, .(symbols = compress_symbols(symbol), genes = .N), by = .(MAG, module, category)]

# ---- KO homologues present in DRAM but not accepted by the name filter ------
dram <- fread(path("dram"), sep = "\t", quote = "")
setnames(dram, 1, "gene_id")
dram <- dram[fasta %in% MAGS]
ko_long <- dram[ko_id != "", .(KO = trimws(unlist(strsplit(ko_id, "[,;]")))), by = .(gene_id, fasta)]
reg_ko <- as.data.table(registry)[, .(KO, symbol, module, category)]
homologues <- merge(ko_long, reg_ko, by = "KO", allow.cartesian = TRUE)
homologues <- homologues[!paste(fasta, category) %in% paste(carriers$MAG, carriers$category)]
homologue_cells <- homologues[, .(symbols = compress_symbols(symbol), genes = uniqueN(gene_id)),
                              by = .(MAG = fasta, module, category)]
gcd_hits <- ko_long[KO == "K00117"]
if (nrow(gcd_hits)) stop("gcd found in a selected MAG; the draft caption must change")

cells <- CJ(MAG = MAGS, category = categories$category)
cells <- merge(cells, categories, by = "category")
cells <- merge(cells, carriers[, .(MAG, category, carrier_symbols = symbols)], by = c("MAG", "category"), all.x = TRUE)
cells <- merge(cells, homologue_cells[, .(MAG, category, homologue_symbols = symbols)], by = c("MAG", "category"), all.x = TRUE)
cells[, state := fifelse(!is.na(carrier_symbols), "carrier", fifelse(!is.na(homologue_symbols), "homologue", "none"))]
cells[, label := fifelse(state == "carrier", carrier_symbols, fifelse(state == "homologue", homologue_symbols, ""))]
# Organic-acid-weathering calls rest on PQQ-biosynthesis genes only (gcd checked above).
gcd_note <- cells$category == "Organic-acid weathering" & cells$state != "none"
cells[, label_md := fifelse(label == "", "", vapply(strsplit(label, ", ", fixed = TRUE),
                                                    function(x) paste0("*", x, "*", collapse = ", "), ""))]
# The absence of gcd is stated once in the bilingual caption; calls stay frozen.
stopifnot(nrow(cells) == 48, !anyNA(cells$state))

# ---- MAG headers: GTDB genus/phylum, CheckM2 quality, assembly sample -------
tax <- fread(path("taxonomy"))[user_genome %in% MAGS]
qual <- fread(path("quality"))[MAG %in% MAGS]
meta <- fread(path("metadata"))
group_of <- function(id) {
  m <- meta[sample_id == id]
  if (m$site != "NA") return(m$site)
  c(`7.5` = "NA-S", `30` = "NA-M", `70` = "NA-D")[[as.character(m$depth)]]
}
header <- merge(tax[, .(MAG = user_genome, phylum, genus)],
                qual[, .(MAG, Completeness, Contamination, Sample = adopted_source_sample_id)], by = "MAG")
header[, phylum_md := fifelse(phylum == "Dormibacterota", "*Dormibacterota* (AD3)", paste0("*", phylum, "*"))]
header[, group := vapply(Sample, group_of, "")]
header[, strip := sprintf("**%s**<br>*%s*<br>%s<br>%.1f%% compl. · %.1f%% cont.<br>Assembly: %s (%s)",
                          MAG, genus, phylum_md, Completeness, Contamination, Sample, group)]
header <- header[match(MAGS, MAG)]
stopifnot(nrow(header) == 3, all(header$Completeness >= 80), all(header$Contamination < 5))

cells[, MAG_f := factor(MAG, MAGS, header$strip)]
cells[, module_f := factor(module, names(module_labels), module_labels)]
cells[, cat_f := factor(display, rev(categories$display))]

# ---- A: marker matrix ----------------------------------------------------------
TEXT <- 6.8
x_dot <- 0.06
x_txt <- 0.12
stripes <- unique(cells[, .(cat_f, module_f, MAG_f)])[as.integer(cat_f) %% 2 == 0]
# Patchwork aligns gtable columns by position, so A, B and C all carry an outside
# left strip plus left axis text; otherwise B/C axes detach from their panels.
# Fixed-width boxes keep the left strip column even across the three panels.
left_strip <- element_textbox(size = 6.6, face = "bold", colour = INK, orientation = "upright",
                              width = unit(22.4, "mm"), height = unit(1, "npc"), halign = 0.5, valign = 0.5,
                              fill = "#F4F6F8", box.colour = "#D9DEE2", linewidth = 0.35, linetype = 1,
                              lineheight = 1.15, padding = margin(2, 3, 2, 3), margin = margin(0, 2, 0, 0))
left_strip_box <- element_blank()
# The first layer carries every category so the free discrete scales train in registry order.
pA <- ggplot(cells, aes(y = cat_f)) +
  geom_blank() +
  geom_tile(data = stripes, aes(x = 0.5, y = cat_f), width = 1, height = 1, fill = "#F3F5F7", inherit.aes = FALSE) +
  geom_segment(data = cells[state == "none"], aes(x = x_dot - 0.025, xend = x_dot + 0.025, yend = cat_f),
               colour = "#B8BEC4", linewidth = 0.35) +
  geom_point(data = cells[state != "none"], aes(x = x_dot, shape = state, fill = state),
             size = 1.9, stroke = 0.45, colour = INK) +
  geom_richtext(data = cells[state == "carrier"], aes(x = x_txt, label = label_md), hjust = 0, vjust = 0.58, size = TEXT / PT,
                family = FONT, colour = INK, fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
  geom_richtext(data = cells[state == "homologue"], aes(x = x_txt, label = label_md), hjust = 0, vjust = 0.58, size = TEXT / PT,
                family = FONT, colour = MUTED, fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
  scale_shape_manual(values = c(carrier = 21, homologue = 21), breaks = c("carrier", "homologue"),
                     labels = c("Carrier (accepted marker genes)", "KO homologues not accepted by the name filter"),
                     name = NULL) +
  scale_fill_manual(values = c(carrier = INK, homologue = "white"), breaks = c("carrier", "homologue"),
                    labels = c("Carrier (accepted marker genes)", "KO homologues not accepted by the name filter"),
                    name = NULL) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_y_discrete(expand = expansion(add = 0.5)) +
  facet_grid(module_f ~ MAG_f, scales = "free_y", space = "free_y", switch = "y") +
  labs(x = NULL, y = NULL) +
  theme_void(base_family = FONT) +
  theme(
    axis.text.y = element_text(size = TEXT, colour = INK, hjust = 1, margin = margin(r = 4)),
    strip.placement = "outside",
    strip.text.y.left = left_strip,
    strip.background.y = left_strip_box,
    strip.text.x = element_markdown(size = TEXT, colour = INK, hjust = 0, halign = 0, lineheight = 1.25,
                                    margin = margin(2, 0, 4, 2)),
    panel.border = element_rect(fill = NA, colour = RULE, linewidth = 0.35),
    panel.spacing.x = unit(2.5, "mm"),
    panel.spacing.y = unit(1.2, "mm"),
    legend.position = "bottom",
    legend.justification = "left",
    legend.text = element_text(size = 6.6, colour = INK),
    legend.key.size = unit(3, "mm"),
    legend.margin = margin(1, 0, 0, 0),
    plot.margin = margin(2, 3, 7, 2)
  )

# Every cell label must fit inside its column at final size (35 mm columns).
label_widths <- systemfonts::string_width(cells$label[cells$label != ""], family = FONT, italic = TRUE,
                                          size = TEXT, res = 72) / 72 * 25.4

# ---- B: abundance per retained sample -----------------------------------------
GROUPS <- c("AZ", "SG", "LC", "NA-S", "NA-M", "NA-D")
PAL <- c(AZ = "#C25B3F", SG = "#D6A141", LC = "#6FA055", `NA-S` = "#8DB5CD", `NA-M` = "#5F88AA", `NA-D` = "#2E5577")
abund <- melt(fread(path("abundance"))[MAG %in% MAGS], id.vars = "MAG", variable.name = "sample_id", value.name = "percent")
abund[, sample_id := as.character(sample_id)]
abund[, group := vapply(sample_id, group_of, "")]
stopifnot(uniqueN(abund$sample_id) == 15,
          identical(as.integer(table(factor(abund[MAG == "MAG122"]$group, GROUPS))), c(1L, 3L, 3L, 3L, 3L, 2L)))
abund[, group_f := factor(group, GROUPS)]
abund[, offset := (frank(sample_id) - (.N + 1) / 2) * 0.17, by = .(MAG, group)]
abund[, x := as.integer(group_f) + offset]
abund[, MAG_f := factor(MAG, MAGS)]
abund[, block := "Relative<br>abundance (%)"]
means <- abund[, .(mean = mean(percent), n = .N), by = .(MAG, MAG_f, block, group, group_f)][n > 1]

pB <- ggplot(abund, aes(x = x, y = percent)) +
  geom_segment(data = means, aes(x = as.integer(group_f) - 0.3, xend = as.integer(group_f) + 0.3, y = mean, yend = mean),
               colour = INK, linewidth = 0.45, inherit.aes = FALSE) +
  geom_point(aes(fill = group_f), shape = 21, colour = "white", stroke = 0.3, size = 1.7) +
  scale_fill_manual(values = PAL, guide = "none") +
  scale_x_continuous(breaks = seq_along(GROUPS), labels = GROUPS, limits = c(0.45, 6.55), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 3.3), breaks = 0:3, expand = c(0, 0)) +
  facet_grid(block ~ MAG_f, switch = "y") +
  labs(x = NULL, y = NULL) +
  theme_classic(base_family = FONT, base_size = 6.4) +
  theme(
    axis.line = element_line(colour = "black", linewidth = 0.3),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    axis.ticks.length = unit(0.8, "mm"),
    axis.text = element_text(colour = INK, size = 6.8),
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
    strip.placement = "outside",
    strip.text.x = element_text(size = 7.2, face = "bold", colour = INK, hjust = 0.5,
                                margin = margin(0, 0, 3, 0)),
    strip.background.x = element_blank(),
    strip.text.y.left = left_strip,
    strip.background.y = left_strip_box,
    panel.spacing.x = unit(2.5, "mm"),
    plot.margin = margin(2, 3, 6, 2)
  )

# ---- C: gene neighbourhoods drawn to scale --------------------------------
windows <- data.table(
  track = c("MAG122_3", "MAG138_53", "MAG156_25", "MAG156_5"),
  MAG = c("MAG122", "MAG138", "MAG156", "MAG156"),
  lo = c(15789L, 31631L, 13177L, 27655L),
  hi = c(24874L, 38318L, 18087L, 37594L),
  reverse = c(FALSE, FALSE, TRUE, FALSE)
)
gene_label <- c(K00855 = "prk", K01601 = "rbcL", K01602 = "rbcS", K00615 = "tkt", K01624 = "fba",
                K01623 = "fba", K03841 = "fbp", K00937 = "ppk1", K02040 = "pstS", K02037 = "pstC", K02038 = "pstA")
gene_class <- function(ko) fcase(
  ko %in% c("K00855", "K01601", "K01602"), "CBB markers",
  ko %in% c("K00615", "K01624", "K01623", "K03841"), "Other CBB-cycle enzymes",
  ko %in% c("K00937", "K02040"), "P markers",
  ko %in% c("K02037", "K02038"), "Other pst genes",
  ko != "", "Other KO-annotated genes",
  default = "No KO assignment")
CLASS_FILL <- c("CBB markers" = "#2F7F6F", "Other CBB-cycle enzymes" = "#BFDFD6",
                "P markers" = "#8E4F9A", "Other pst genes" = "#DDC9E3",
                "Other KO-annotated genes" = "#D3D7DB", "No KO assignment" = "white")

genes <- rbindlist(lapply(seq_len(nrow(windows)), function(i) {
  w <- windows[i]
  g <- dram[scaffold == w$track & start_position >= w$lo & end_position <= w$hi]
  g[, `:=`(track = w$track, MAG = w$MAG, reverse = w$reverse, lo = w$lo, hi = w$hi)]
}))
genes[, KO := sub("[,;].*$", "", ko_id)]
genes[, class := gene_class(KO)]
genes[, label := fifelse(KO %in% names(gene_label), gene_label[KO], "")]
genes[, strand := as.integer(strandedness)]
genes[, `:=`(x0 = fifelse(reverse, hi - end_position, start_position - lo) / 1000,
             x1 = fifelse(reverse, hi - start_position, end_position - lo) / 1000,
             dir = fifelse(reverse, -strand, strand))]
focal <- c(MAG122_3 = "K00855|K01601|K01602", MAG138_53 = "K00855|K01601|K01602",
           MAG156_25 = "K00855|K01601|K01602", MAG156_5 = "K00937|K02040")
for (t in names(focal)) {
  kos <- strsplit(focal[[t]], "|", fixed = TRUE)[[1]]
  stopifnot(all(kos %in% genes[track == t]$KO))
}
# Discrete track axis inside MAG facets; polygons use each facet's integer positions.
track_levels <- rev(windows$track)
track_label <- c(MAG122_3 = "contig 3", MAG138_53 = "contig 53", MAG156_25 = "contig 25 (reversed)", MAG156_5 = "contig 5")
windows[, track_f := factor(track, track_levels)]
windows[, y := frank(as.integer(track_f)), by = MAG]
genes <- merge(genes, windows[, .(track, track_f, y)], by = "track")

arrow_poly <- function(x0, x1, dir, y, body = 0.15, head = 0.25, head_len = 0.22) {
  hl <- min(head_len, 0.5 * (x1 - x0))
  if (dir >= 0) {
    data.table(x = c(x0, x1 - hl, x1 - hl, x1, x1 - hl, x1 - hl, x0),
               y = y + c(-body, -body, -head, 0, head, body, body))
  } else {
    data.table(x = c(x1, x0 + hl, x0 + hl, x0, x0 + hl, x0 + hl, x1),
               y = y + c(-body, -body, -head, 0, head, body, body))
  }
}
polys <- rbindlist(lapply(seq_len(nrow(genes)), function(i) {
  g <- genes[i]
  cbind(arrow_poly(g$x0, g$x1, g$dir, g$y), gene_id = g$gene_id, class = g$class, MAG = g$MAG)
}))
baselines <- windows[, .(MAG, track_f, y, len = (hi - lo) / 1000)]

pC <- ggplot(windows, aes(y = track_f)) +
  geom_blank() +
  geom_segment(data = baselines, aes(x = 0, xend = len, y = y, yend = y), colour = "#9AA1A8", linewidth = 0.3) +
  geom_polygon(data = polys, aes(x = x, y = y, group = gene_id, fill = class), colour = "#59616A", linewidth = 0.25) +
  geom_text(data = genes[label != ""], aes(x = (x0 + x1) / 2, y = y + 0.36, label = label),
            size = 6.8 / PT, family = FONT, fontface = "italic", colour = INK, vjust = 0) +
  scale_fill_manual(values = CLASS_FILL, breaks = names(CLASS_FILL), name = NULL) +
  scale_x_continuous(limits = c(0, 10.2), breaks = seq(0, 10, 2), expand = c(0, 0)) +
  scale_y_discrete(labels = track_label, expand = expansion(add = c(0.42, 0.72))) +
  facet_grid(MAG ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = "Position in region (kb)", y = NULL) +
  theme_classic(base_family = FONT, base_size = 6.4) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.x = element_line(colour = "black", linewidth = 0.3),
    axis.ticks.x = element_line(colour = "black", linewidth = 0.25),
    axis.ticks.length = unit(0.8, "mm"),
    axis.text.x = element_text(size = 6.6, colour = INK),
    axis.text.y = element_text(size = 6.6, colour = INK, hjust = 1),
    axis.title.x = element_text(size = 6.4, colour = INK),
    strip.placement = "outside",
    strip.text.y.left = left_strip,
    strip.background.y = left_strip_box,
    panel.spacing.y = unit(1.2, "mm"),
    legend.position = "bottom",
    legend.justification = "left",
    legend.text = element_text(size = 6.6, colour = INK),
    legend.key.size = unit(3, "mm"),
    legend.margin = margin(1, 0, 0, 0),
    plot.margin = margin(2, 3, 2, 2)
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

# ---- Compose and export ------------------------------------------------------------
W_MM <- 174
H_MM <- 202
fig <- (pA / pB / pC) +
  plot_layout(heights = c(16 * 4.1, 28, 4 * 9.4)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 14, face = "bold", family = FONT, colour = "black"))
pdf_path <- file.path(OUT, "Figure_6.pdf")
ggsave(pdf_path, fig, width = W_MM, height = H_MM, units = "mm", device = cairo_pdf, bg = "white")

# ---- Source data and QA receipt -------------------------------------------------
fwrite(cells[, .(MAG, module, category, display, state, label)], file.path(OUT, "source_data/panelA_marker_cells.tsv"), sep = "\t")
fwrite(header[, .(MAG, genus, phylum, Completeness, Contamination, Sample, group)], file.path(OUT, "source_data/panelA_MAG_headers.tsv"), sep = "\t")
fwrite(abund[, .(MAG, sample_id, group, percent)], file.path(OUT, "source_data/panelB_MAG_percent.tsv"), sep = "\t")
fwrite(genes[, .(track, MAG, gene_id, start_position, end_position, strandedness, KO, label, class, reverse)],
       file.path(OUT, "source_data/panelC_gene_neighbourhoods.tsv"), sep = "\t")
fwrite(homologues[, .(MAG = fasta, gene_id, KO, symbol, category)], file.path(OUT, "source_data/KO_homologues_not_accepted.tsv"), sep = "\t")

md5 <- function(k) unname(tools::md5sum(path(k)))
qa <- list(
  status = "draft_pending_author_review",
  figure = list(path = pdf_path, width_mm = W_MM, height_mm = H_MM, font = FONT),
  inputs = setNames(lapply(names(IN), function(k) list(path = IN[[k]], md5 = md5(k))), names(IN)),
  panelA = list(categories = nrow(categories), carrier_cells = sum(cells$state == "carrier"),
                homologue_only_cells = cells[state == "homologue", paste(MAG, category)],
                gcd_K00117_hits = nrow(gcd_hits), max_label_width_mm = round(max(label_widths), 1)),
  panelB = list(samples = uniqueN(abund$sample_id), units = "% of genome-size-normalised abundance of all 228 MAGs"),
  panelC = list(windows = windows, genes = nrow(genes)),
  statistics_recomputed = FALSE
)
write_json(qa, file.path(OUT, "Figure6_render_receipt.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Wrote", pdf_path, "\n")
cat("Carrier cells:", qa$panelA$carrier_cells, "| homologue-only:", paste(qa$panelA$homologue_only_cells, collapse = "; "),
    "| widest label (mm):", qa$panelA$max_label_width_mm, "\n")
