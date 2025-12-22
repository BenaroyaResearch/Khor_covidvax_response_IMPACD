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


# =========================
# 5. Heatmap (NSI_nor capped; only cells meeting all 3 thresholds are non-zero)
# =========================
# col_fun <- colorRampPalette(c("black", "red"))
# colors  <- col_fun(100)
# 
# main_title <- "NSI_nor (capped at 5000) where NSI>500, SBR>1.2 & SNR>3\nall other cells set to 0 (black)"
# 
# pheatmap(
#   mat_qz,
#   cluster_rows   = cluster_rows,
#   cluster_cols   = FALSE,
#   color          = colors,
#   annotation_col = annot_col,
#   show_rownames  = TRUE,
#   show_colnames  = TRUE,
#   labels_row     = rownames(mat_qz),  # <- force antigen labels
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
#   show_rownames  = TRUE,
#   show_colnames  = TRUE,
#   labels_row     = rownames(mat_qz),  # <- force antigen labels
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
#   show_rownames  = TRUE,
#   show_colnames  = TRUE,
#   labels_row     = rownames(mat_qz),  # <- force antigen labels
#   fontsize_row   = 4,
#   fontsize_col   = 8,
#   border_color   = NA,
#   main           = main_title
# )
# dev.off()

# =========================
# 5. Heatmap (NSI_nor capped; only cells meeting all 3 thresholds are non-zero)
# =========================
col_fun <- colorRampPalette(c("black", "red"))
colors  <- col_fun(100)

main_title <- "NSI_nor (capped at 5000) where NSI>500, SBR>1.2 & SNR>3\nall other cells set to 0 (black)"

# --- NEW: compute V-gene boundaries for vertical separators ---
# heavy_V_gene for each column, in current column order
heavy_vec <- annot_col[colnames(mat_qz), "heavy_V_gene"]

gap1 <- max(which(heavy_vec == "IGHV4-34"))  # end of IGHV4-34 block
gap2 <- max(which(heavy_vec == "IGHV1-46"))  # end of IGHV1-46 block
gaps_cols <- c(gap1, gap2)

# On-screen plot
pheatmap(
  mat_qz,
  cluster_rows   = cluster_rows,
  cluster_cols   = FALSE,
  color          = colors,
  annotation_col = annot_col,
  gaps_col       = gaps_cols,         # <--- add V-gene separators
  show_rownames  = TRUE,
  show_colnames  = TRUE,
  labels_row     = rownames(mat_qz),
  fontsize_row   = 4,
  fontsize_col   = 8,
  border_color   = NA,
  main           = main_title
)

# PNG
png(file.path(out_dir, "PA001_V2_heatmap_QZ_NSInor500_SBR1.2_SNR3.png"),
    width = 2400, height = 3200, res = 300)
pheatmap(
  mat_qz,
  cluster_rows   = cluster_rows,
  cluster_cols   = FALSE,
  color          = colors,
  annotation_col = annot_col,
  gaps_col       = gaps_cols,         # <--- same here
  show_rownames  = TRUE,
  show_colnames  = TRUE,
  labels_row     = rownames(mat_qz),
  fontsize_row   = 4,
  fontsize_col   = 8,
  border_color   = NA,
  main           = main_title
)
dev.off()

# PDF
pdf(file.path(out_dir, "PA001_V2_heatmap_QZ_NSInor500_SBR1.2_SNR3.pdf"),
    width = 8, height = 11)
pheatmap(
  mat_qz,
  cluster_rows   = cluster_rows,
  cluster_cols   = FALSE,
  color          = colors,
  annotation_col = annot_col,
  gaps_col       = gaps_cols,         # <--- and here
  show_rownames  = TRUE,
  show_colnames  = TRUE,
  labels_row     = rownames(mat_qz),
  fontsize_row   = 4,
  fontsize_col   = 8,
  border_color   = NA,
  main           = main_title
)
dev.off()


# analyze how restrictive adding SBR really was

library(dplyr)

dat_chk <- dat %>%
  mutate(
    hit_base = NSI_nor > 500 & SNR > 3,
    hit_qz   = NSI_nor > 500 & SNR > 3 & SBR > 1.2
  )

# Overall contingency table: does SBR>1.2 remove anything?
with(dat_chk, table(hit_base, hit_qz))

# Quantify how many base hits are lost by adding SBR>1.2
dat_chk %>%
  summarise(
    n_base_hits      = sum(hit_base),
    n_qz_hits        = sum(hit_qz),
    n_lost_by_SBR    = sum(hit_base & !hit_qz),
    prop_lost_by_SBR = n_lost_by_SBR / n_base_hits
  )

# Optional: by heavy V gene
dat_chk %>%
  group_by(heavy_V_gene) %>%
  summarise(
    n_base_hits   = sum(hit_base),
    n_qz_hits     = sum(hit_qz),
    n_lost_by_SBR = sum(hit_base & !hit_qz),
    prop_lost     = n_lost_by_SBR / n_base_hits,
    .groups = "drop"
  )



dat_chk %>%
  summarise(
    n_base_hits      = sum(hit_base),
    n_qz_hits        = sum(hit_qz),
    n_lost_by_SBR    = sum(hit_base & !hit_qz),
    prop_lost_by_SBR = n_lost_by_SBR / n_base_hits
  )

lost_by_SBR <- dat_chk %>%
  filter(hit_base == TRUE, hit_qz == FALSE) %>%
  arrange(desc(NSI_nor))

lost_by_SBR

dat_chk %>%
  group_by(heavy_V_gene) %>%
  summarise(
    base_hits = sum(hit_base),
    qz_hits   = sum(hit_qz),
    lost_by_SBR = sum(hit_base & !hit_qz),
    prop_lost   = lost_by_SBR / base_hits,
    .groups = "drop"
  )
