suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(readxl)
  library(pheatmap)
})

# =========================
# 0. Paths
# =========================
base_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD"
tab_dir  <- file.path(base_dir, "tables_RG_2025_05")

nsi_path   <- file.path(tab_dir, "PA679511_PA001_V2_igg_NSI-nor.csv")
snr_path   <- file.path(tab_dir, "PA679511_PA001_V2_igg_SNR.csv")
xlsx_path  <- file.path(tab_dir, "PA679511_PA001-V2_IgG data.xlsx")
anno_path  <- file.path(tab_dir, "PA679511_PA001_V2_igg_anno.csv")

out_dir <- file.path(base_dir, "results_RG_2025_05", "PA679511_PA001_V2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# =========================
# 1. Read NSI, SNR, SBR, annotation
# =========================
nsin <- read.csv(nsi_path, check.names = FALSE)
snr  <- read.csv(snr_path,  check.names = FALSE)

# SBR from Excel sheet "IgG_SBR"
sbr  <- read_excel(xlsx_path, sheet = "IgG_SBR", .name_repair = "minimal")

# assume first column is antigen ID in all three tables
nsin_long <- nsin %>%
  rename(antigen = 1) %>%
  pivot_longer(-antigen, names_to = "Ab_ID", values_to = "NSI_nor")

snr_long <- snr %>%
  rename(antigen = 1) %>%
  pivot_longer(-antigen, names_to = "Ab_ID", values_to = "SNR")

sbr_long <- sbr %>%
  rename(antigen = 1) %>%
  pivot_longer(-antigen, names_to = "Ab_ID", values_to = "SBR")

dat <- nsin_long %>%
  left_join(snr_long, by = c("antigen", "Ab_ID")) %>%
  left_join(sbr_long, by = c("antigen", "Ab_ID"))

annot <- read.csv(anno_path,
                  strip.white = TRUE,
                  check.names = FALSE) %>%
  mutate(Ab_ID = trimws(Ab_ID))

dat <- dat %>%
  mutate(Ab_ID = trimws(Ab_ID)) %>%
  left_join(annot, by = "Ab_ID")

# =========================
# 2. Apply Quanzhen Li combined threshold
#    NSI_nor > 500, SBR > 1.2, SNR > 3
# =========================
ns_thr  <- 500
sbr_thr <- 1.2
snr_thr <- 3

dat <- dat %>%
  mutate(
    hit_qz = NSI_nor > ns_thr & SBR > sbr_thr & SNR > snr_thr,
    NSI_qz = if_else(hit_qz, NSI_nor, 0)
  )

# =========================
# 3. Column order + annotation
# =========================
col_info <- dat %>%
  select(Ab_ID, heavy_V_gene, v_region_type) %>%
  distinct() %>%
  mutate(
    heavy_V_gene = factor(
      heavy_V_gene,
      levels = c("IGHV4-34", "IGHV1-46", "IGHV1-69")
    )
  ) %>%
  arrange(heavy_V_gene, Ab_ID)

col_order <- intersect(col_info$Ab_ID, unique(dat$Ab_ID))

annot_col <- col_info %>%
  filter(Ab_ID %in% col_order) %>%
  as.data.frame()
rownames(annot_col) <- annot_col$Ab_ID
annot_col$Ab_ID <- NULL

# =========================
# 4. Wide matrix: rows = autoantigens, cols = Abs
#    Values = NSI_qz (capped at 5000)
# =========================
library(dplyr)
library(tidyr)

# Build wide NSI_qz table: rows = antigen, columns = Ab_ID
mat_df <- dat %>%
  select(antigen, Ab_ID, NSI_qz) %>%
  distinct() %>%
  arrange(antigen, Ab_ID) %>%
  pivot_wider(names_from = Ab_ID, values_from = NSI_qz)

# Save antigen names as row labels
antigen_labels <- mat_df$antigen
mat_df$antigen <- NULL

# Force numeric matrix and re-attach rownames
mat_qz <- as.matrix(apply(mat_df, 2, as.numeric))
colnames(mat_qz) <- colnames(mat_df)
rownames(mat_qz) <- antigen_labels

# Reorder columns by V gene / clone order you already computed
mat_qz <- mat_qz[, col_order, drop = FALSE]

# Cap bright binders
cap_val <- 5000
mat_qz[mat_qz > cap_val] <- cap_val

cluster_rows <- nrow(mat_qz) > 1

# Quick sanity check
head(rownames(mat_qz))
length(rownames(mat_qz))


# # =========================
# # 5. Heatmap (NSI_nor capped; only cells meeting all 3 thresholds are non-zero)
# # =========================
# col_fun <- colorRampPalette(c("black", "red"))
# colors  <- col_fun(100)
# 
# main_title <- "NSI_nor (capped at 5000) where NSI>500, SBR>1.2 & SNR>3\nall other cells set to 0 (black)"
# 
# # --- NEW: compute V-gene boundaries for vertical separators ---
# # heavy_V_gene for each column, in current column order
# heavy_vec <- annot_col[colnames(mat_qz), "heavy_V_gene"]
# 
# gap1 <- max(which(heavy_vec == "IGHV4-34"))  # end of IGHV4-34 block
# gap2 <- max(which(heavy_vec == "IGHV1-46"))  # end of IGHV1-46 block
# gaps_cols <- c(gap1, gap2)
# 
# # On-screen plot
# pheatmap(
#   mat_qz,
#   cluster_rows   = cluster_rows,
#   cluster_cols   = FALSE,
#   color          = colors,
#   annotation_col = annot_col,
#   gaps_col       = gaps_cols,         # <--- add V-gene separators
#   show_rownames  = TRUE,
#   show_colnames  = TRUE,
#   labels_row     = rownames(mat_qz),
#   fontsize_row   = 4,
#   fontsize_col   = 8,
#   border_color   = NA,
#   main           = main_title
# )
# 
# # PNG
# png(file.path(out_dir, "PA001_V2_heatmap_QZ_NSInor500_SBR1.2_SNR3.png"),
#     width = 2400, height = 3200, res = 300)
# pheatmap(
#   mat_qz,
#   cluster_rows   = cluster_rows,
#   cluster_cols   = FALSE,
#   color          = colors,
#   annotation_col = annot_col,
#   gaps_col       = gaps_cols,         # <--- same here
#   show_rownames  = TRUE,
#   show_colnames  = TRUE,
#   labels_row     = rownames(mat_qz),
#   fontsize_row   = 4,
#   fontsize_col   = 8,
#   border_color   = NA,
#   main           = main_title
# )
# dev.off()
# 
# # PDF
# pdf(file.path(out_dir, "PA001_V2_heatmap_QZ_NSInor500_SBR1.2_SNR3.pdf"),
#     width = 8, height = 11)
# pheatmap(
#   mat_qz,
#   cluster_rows   = cluster_rows,
#   cluster_cols   = FALSE,
#   color          = colors,
#   annotation_col = annot_col,
#   gaps_col       = gaps_cols,         # <--- and here
#   show_rownames  = TRUE,
#   show_colnames  = TRUE,
#   labels_row     = rownames(mat_qz),
#   fontsize_row   = 4,
#   fontsize_col   = 8,
#   border_color   = NA,
#   main           = main_title
# )
# dev.off()
# =========================
# 5. Heatmap exports (PDF only)
#   Goal: no row/col text
#   + compare two approaches for highlighting IGHV1-46 columns
# =========================

# ---- NEW output directory ----
out_dir <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Jan_2026/Figure_6/PA001_V2_IgG"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Remove labels (no visible text is enough) ----
show_row_text <- FALSE
show_col_text <- FALSE

# ---- Heavy gene vector in current column order ----
heavy_vec <- annot_col[colnames(mat_qz), "heavy_V_gene"]

# ---- V-gene block separators (you said all 3 present, so this is safe) ----
gap1 <- max(which(heavy_vec == "IGHV4-34"))  # end of IGHV4-34 block
gap2 <- max(which(heavy_vec == "IGHV1-46"))  # end of IGHV1-46 block
gaps_cols <- c(gap1, gap2)

# =============================================================================
# OPTION A (pheatmap-only):
#   Keep your heatmap palette unchanged, but add a thin "highlight stripe"
#   above columns (binary) WITHOUT changing your existing annotation colors.
#   This does NOT recolor the matrix cells for 1-46 (because pheatmap can't).
# =============================================================================

# Build a separate highlight annotation row (doesn't touch heavy gene colors)
annot_col_A <- annot_col
annot_col_A$Highlight_1_46 <- factor(ifelse(heavy_vec == "IGHV1-46", "IGHV1-46", "Other"),
                                     levels = c("Other", "IGHV1-46"))

# Choose a single bright color for the highlight stripe (only affects this stripe)
# (Change "#00C853" if your PI wants a different "bright")
ann_colors_A <- list(
  Highlight_1_46 = c("Other" = "grey90", "IGHV1-46" = "#00C853")
)

# Your original heatmap palette
col_fun_A <- colorRampPalette(c("black", "red"))
colors_A  <- col_fun_A(100)

main_title_A <- "NSI_nor (capped at 5000) where NSI>500, SBR>1.2 & SNR>3\nall other cells set to 0 (black)\nOption A: pheatmap + highlight stripe for IGHV1-46"

pdf(file.path(out_dir, "PA001_V2_heatmap_QZ_OptionA_pheatmap_stripe.pdf"),
    width = 8, height = 11)

pheatmap::pheatmap(
  mat_qz,
  cluster_rows     = cluster_rows,
  cluster_cols     = FALSE,
  color            = colors_A,
  annotation_col   = annot_col_A,
  annotation_colors = ann_colors_A,   # only defines colors for Highlight_1_46
  gaps_col         = gaps_cols,
  show_rownames    = show_row_text,
  show_colnames    = show_col_text,
  fontsize_row     = 4,
  fontsize_col     = 8,
  border_color     = NA,
  main             = main_title_A
)
dev.off()



# ---- Output directory (per your request) ----
out_dir <- "/Users/rgomez/Library/CloudStorage/Box-Box/2023 KhorLab DS COVIDvax response/RG Analysis/Plots/Jan_2026/Figure_6/PA001_V2_IgG"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(ComplexHeatmap)
  library(circlize)
  library(grid)
})

# ---- Reorder columns so autoimmune blocks are adjacent ----
# v_region_type first, then heavy_V_gene, then Ab_ID
col_info2 <- dat %>%
  select(Ab_ID, heavy_V_gene, v_region_type) %>%
  distinct() %>%
  mutate(
    heavy_V_gene = factor(heavy_V_gene, levels = c("IGHV4-34", "IGHV1-46", "IGHV1-69")),
    v_region_type = factor(v_region_type, levels = c("autoimmune_V", "non_autoimmune"))
  ) %>%
  arrange(v_region_type, heavy_V_gene, Ab_ID)

col_order2 <- intersect(col_info2$Ab_ID, colnames(mat_qz))

# Reorder matrix + annotation to match
mat_qz2 <- mat_qz[, col_order2, drop = FALSE]

annot_col2 <- col_info2 %>%
  filter(Ab_ID %in% col_order2) %>%
  as.data.frame()
rownames(annot_col2) <- annot_col2$Ab_ID
annot_col2$Ab_ID <- NULL

# ---- Convenience vectors ----
heavy_vec2 <- annot_col2[colnames(mat_qz2), "heavy_V_gene"]
vtype_vec2 <- annot_col2[colnames(mat_qz2), "v_region_type"]

# ---- Cap already applied upstream, but keep consistent ----
cap_val <- 5000

# Two palettes (data layer)
col_other <- circlize::colorRamp2(c(0, cap_val), c("black", "red"))
col_146   <- circlize::colorRamp2(c(0, cap_val), c("black", "green"))

# ---- Reuse pheatmap's default annotation colors (so we don't redefine them) ----
tmp <- pheatmap::pheatmap(
  mat_qz2[seq_len(min(2, nrow(mat_qz2))), , drop = FALSE],
  cluster_rows   = FALSE,
  cluster_cols   = FALSE,
  annotation_col = annot_col2,
  show_rownames  = FALSE,
  show_colnames  = FALSE,
  silent         = TRUE
)
ann_cols <- tmp$annotation_colors
# ---- Top annotation (NO giant annotation-name text) ----
ha_top <- HeatmapAnnotation(
  df  = annot_col2,
  col = ann_cols,
  show_annotation_name = FALSE,
  annotation_legend_param = list(
    title_gp  = grid::gpar(fontsize = 7),
    labels_gp = grid::gpar(fontsize = 7)
  )
)

# ---- Row clustering (same as before) ----
cluster_rows <- nrow(mat_qz2) > 1
row_dend <- if (cluster_rows) as.dendrogram(hclust(dist(mat_qz2))) else NULL

# ---- Column split (keeps your thick white separators) ----
col_split <- interaction(vtype_vec2, heavy_vec2, drop = TRUE, sep = " | ")

# ---- Heatmap object (CRITICAL: kill the huge split titles) ----
ht <- Heatmap(
  mat_qz2,
  name = "NSI_qz",
  cluster_rows = row_dend,
  cluster_columns = FALSE,
  show_row_names = FALSE,
  show_column_names = FALSE,
  top_annotation = ha_top,
  
  column_split = col_split,
  column_gap   = grid::unit(1.5, "mm"),  # KEEP thick white separators
  
  # THIS is what was making the top unreadable:
  column_title = NULL,                   # remove the giant split labels entirely
  
  # no borders around tiles
  rect_gp = grid::gpar(col = NA),
  
  # we provide our own legends
  show_heatmap_legend = FALSE,
  
  # per-cell fill color: IGHV1-46 uses green scale, others red scale
  cell_fun = function(j, i, x, y, w, h, fill) {
    val <- mat_qz2[i, j]
    if (is.na(val)) return(NULL)
    this_fill <- if (heavy_vec2[j] == "IGHV1-46") col_146(val) else col_other(val)
    grid::grid.rect(x, y, w, h, gp = grid::gpar(fill = this_fill, col = NA))
  }
)

# ---- Two legends (small fonts) ----
lg_other <- Legend(
  title = "NSI_qz (other V genes)",
  at = c(0, 2500, 5000),
  col_fun = col_other,
  title_gp  = grid::gpar(fontsize = 7),
  labels_gp = grid::gpar(fontsize = 7)
)
lg_146 <- Legend(
  title = "NSI_qz (IGHV1-46)",
  at = c(0, 2500, 5000),
  col_fun = col_146,
  title_gp  = grid::gpar(fontsize = 7),
  labels_gp = grid::gpar(fontsize = 7)
)

main_title <- "NSI_nor (capped at 5000) where NSI>500, SBR>1.2 & SNR>3; others=0\nIGHV1-46 columns colored black→green; others black→red"

# =============================================================================
# EXPORT: Render to ONE bitmap (kills faint tile grid), then embed into 1-page PDF
# Also: dedicate a title band so title is always readable
# =============================================================================

if (!requireNamespace("png", quietly = TRUE)) {
  stop("Package 'png' is required. Install with install.packages('png').")
}

title_fontsize <- 7
title_band_mm  <- 12   # reserved height for title area
tmp_png <- file.path(out_dir, ".__tmp_PA001_V2_heatmap.png")

# 1) Render to PNG (single bitmap = no faint seams/grid)
png(tmp_png, width = 2400, height = 3200, res = 300, type = "cairo")
grid::grid.newpage()

lay <- grid::grid.layout(
  nrow = 2, ncol = 1,
  heights = grid::unit.c(grid::unit(title_band_mm, "mm"),
                         grid::unit(1, "npc") - grid::unit(title_band_mm, "mm"))
)
grid::pushViewport(grid::viewport(layout = lay))

# Title band (row 1)
grid::pushViewport(grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
grid::grid.text(main_title, x = 0.5, y = 0.5, gp = grid::gpar(fontsize = title_fontsize))
grid::popViewport()

# Heatmap band (row 2)
grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
ComplexHeatmap::draw(
  ht,
  heatmap_legend_list    = list(lg_other, lg_146),
  annotation_legend_side = "right",
  heatmap_legend_side    = "right",
  newpage                = FALSE,
  padding                = grid::unit(c(2, 4, 6, 4), "mm")  # top,right,bottom,left within the heatmap band
)
dev.off()

# 2) Embed the PNG into a single-page PDF
img <- png::readPNG(tmp_png)

pdf(file.path(out_dir, "PA001_V2_heatmap_QZ_singlePanel_IGHV1-46_green.pdf"),
    width = 8, height = 11, useDingbats = FALSE)
grid::grid.newpage()
grid::grid.raster(img, width = grid::unit(1, "npc"), height = grid::unit(1, "npc"))
dev.off()

unlink(tmp_png)

