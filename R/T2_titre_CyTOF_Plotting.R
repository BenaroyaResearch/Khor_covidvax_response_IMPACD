
# =========================================================================================
# 18 Dec 2025
# 2-set Venn diagram of subsets
# =========================================================================================
# suppressPackageStartupMessages({
#   library(readr)
#   library(dplyr)
#   library(stringr)
#   library(ggplot2)
#   library(tibble)
# })
# 
# # -----------------------------
# # INPUTS
# # -----------------------------
# in_ds <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_DS/MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_uniqueLineageTerminalMod1_uniqueFileTerminal.csv"
# 
# in_tc <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_TC/MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_uniqueLineageTerminalMod1_uniqueFileTerminal_FDRglobal_lt_0.05.csv"
# 
# # group colors for circle fill
# pal_grp <- c(TC = "#0533ff", DS = "#ff2600")
# 
# # lineage colors for text
# pal_lineage2 <- c(
#   "Bcells"  = "#7788DD",
#   "CD8Teff" = "#88CCEE",
#   "CD4Teff" = "#DDCC77",
#   "CD4Treg" = "#55BF40",
#   "NK"      = "#BF6A40"
# )
# 
# # output
# out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre"
# out_pdf <- file.path(out_dir, "Venn_TC_vs_DS_T2_subsets_LISTED.pdf")
# out_png <- file.path(out_dir, "Venn_TC_vs_DS_T2_subsets_LISTED.png")
# dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# 
# # -----------------------------
# # HELPERS
# # -----------------------------
# stopifnot(file.exists(in_ds), file.exists(in_tc))
# 
# short_label <- function(file, subset) {
#   file <- as.character(file)
#   subset <- as.character(subset)
#   
#   # Convert file token to a "subset-style" prefix: underscores -> slashes
#   file_as_path <- gsub("_+", "/", file)
#   
#   # Remove either the file-as-path prefix or the raw file token if it appears
#   out <- subset
#   out <- sub(paste0("^", stringr::fixed(file_as_path), "/?"), "", out)
#   out <- sub(paste0("^", stringr::fixed(file), "/?"), "", out)
#   
#   # If there are still slashes, keep only the modifier tail (last 3 segments often too long).
#   # Your example wants the tail modifiers; this keeps the *last* 3 segments when deep.
#   parts <- strsplit(out, "/", fixed = TRUE)[[1]]
#   parts <- parts[parts != ""]
#   if (length(parts) > 3) {
#     out <- paste(tail(parts, 3), collapse = "/")
#   } else {
#     out <- paste(parts, collapse = "/")
#   }
#   
#   out
# }
# 
# region_positions <- function(n, x, y_top = 0.85, y_bottom = -0.85) {
#   if (n == 0) return(numeric(0))
#   if (n == 1) return(mean(c(y_top, y_bottom)))
#   seq(y_top, y_bottom, length.out = n)
# }
# 
# make_region_df <- function(df, region, x) {
#   if (nrow(df) == 0) return(tibble())
#   df <- df %>%
#     arrange(FDR_file, desc(abs(slope_titre))) %>%
#     mutate(
#       region = region,
#       x = x,
#       y = region_positions(n(), x = x),
#       label_short = mapply(short_label, file, subset, USE.NAMES = FALSE)
#     )
#   df
# }
# 
# # -----------------------------
# # READ + DEFINE SETS
# # -----------------------------
# ds <- readr::read_csv(in_ds, show_col_types = FALSE) %>%
#   mutate(group = "DS")
# 
# tc <- readr::read_csv(in_tc, show_col_types = FALSE) %>%
#   mutate(group = "TC")
# 
# req <- c("file","subset","lineage","FDR_file","slope_titre")
# if (!all(req %in% names(ds))) stop("DS table missing: ", paste(setdiff(req, names(ds)), collapse = ", "))
# if (!all(req %in% names(tc))) stop("TC table missing: ", paste(setdiff(req, names(tc)), collapse = ", "))
# 
# ds <- ds %>% mutate(subset = as.character(subset), lineage = as.character(lineage))
# tc <- tc %>% mutate(subset = as.character(subset), lineage = as.character(lineage))
# 
# set_ds <- unique(ds$subset)
# set_tc <- unique(tc$subset)
# 
# only_ds <- setdiff(set_ds, set_tc)
# only_tc <- setdiff(set_tc, set_ds)
# both    <- intersect(set_ds, set_tc)
# 
# df_only_ds <- ds %>% filter(subset %in% only_ds)
# df_only_tc <- tc %>% filter(subset %in% only_tc)
# 
# # for overlap: prefer TC metadata if present, else DS
# df_both <- bind_rows(
#   tc %>% filter(subset %in% both),
#   ds %>% filter(subset %in% both)
# ) %>%
#   group_by(subset) %>%
#   slice(1) %>%
#   ungroup()
# 
# # sanity: lineage colors coverage
# unknown_lin <- setdiff(unique(c(df_only_ds$lineage, df_only_tc$lineage, df_both$lineage)), names(pal_lineage2))
# if (length(unknown_lin) > 0) {
#   warning("Some lineage values not in pal_lineage2: ", paste(unknown_lin, collapse = ", "),
#           "\nThey will render in default text color unless you extend pal_lineage2.")
# }
# 
# # -----------------------------
# # BUILD LABEL LAYERS
# # -----------------------------
# labs_ds <- make_region_df(df_only_ds, region = "DS_only", x = -0.6)
# labs_b  <- make_region_df(df_both,    region = "Both",    x =  0.0)
# labs_tc <- make_region_df(df_only_tc, region = "TC_only", x =  0.6)
# 
# labs_all <- bind_rows(labs_ds, labs_b, labs_tc)
# 
# # -----------------------------
# # DRAW VENN (clean, no axes, no %)
# # -----------------------------
# # Circle geometry
# r <- 1.05
# centers <- tibble(
#   grp = c("DS","TC"),
#   cx  = c(-0.55, 0.55),
#   cy  = c(0, 0)
# )
# 
# theta <- seq(0, 2*pi, length.out = 400)
# circles <- centers %>%
#   tidyr::crossing(theta = theta) %>%
#   mutate(
#     x = cx + r * cos(theta),
#     y = cy + r * sin(theta)
#   )
# 
# p <- ggplot() +
#   # filled circles
#   geom_polygon(
#     data = circles,
#     aes(x = x, y = y, group = grp, fill = grp),
#     alpha = 0.18,
#     color = "black",
#     linewidth = 1.2
#   ) +
#   # group headers
#   annotate("text", x = -0.90, y = 1.30, label = "DS", size = 7, fontface = "bold") +
#   annotate("text", x =  0.90, y = 1.30, label = "TC", size = 7, fontface = "bold") +
#   # subset labels (colored by lineage)
#   geom_text(
#     data = labs_all,
#     aes(x = x, y = y, label = label_short, color = lineage),
#     size = 3.6,
#     lineheight = 0.95
#   ) +
#   scale_fill_manual(values = pal_grp) +
#   scale_color_manual(values = pal_lineage2, drop = FALSE) +
#   coord_equal(xlim = c(-2.0, 2.0), ylim = c(-1.4, 1.5), expand = FALSE) +
#   labs(title = "Overlap of T2 titre–associated CyTOF@T1 subsets (TC vs DS)") +
#   theme_void(base_size = 14) +
#   theme(
#     plot.title = element_text(face = "bold", hjust = 0.5, size = 22),
#     legend.position = "none"
#   )
# 
# ggsave(out_pdf, p, width = 12, height = 8, units = "in", dpi = 300)
# ggsave(out_png, p, width = 12, height = 8, units = "in", dpi = 600)
# 
# message("Wrote: ", out_pdf)
# message("Wrote: ", out_png)
# message("Counts: DS-only=", length(only_ds), " | overlap=", length(both), " | TC-only=", length(only_tc))


suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(ggplot2)
  library(tibble)
})

# -----------------------------
# INPUTS
# -----------------------------
in_ds <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_DS/MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_uniqueLineageTerminalMod1_uniqueFileTerminal.csv"

in_tc <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre/Group_TC/MASTER_T2_titre_corr_FDRfile_lt_0.05_PRUNED_Ig_uniqueLineageTerminalMod1_uniqueFileTerminal_FDRglobal_lt_0.05.csv"

pal_grp <- c(TC = "#0533ff", DS = "#ff2600")

# pal_lineage2 <- c(
#   "Bcells"  = "#7788DD",
#   "CD8Teff" = "#88CCEE",
#   "CD4Teff" = "#DDCC77",
#   "CD4Treg" = "#55BF40",
#   "NK"      = "#BF6A40"
# )

pal_lineage2 <- c(
  "Bcells"  = "#2F4BA8",  # deeper periwinkle
  "CD8Teff" = "#0077B6",  # deeper blue-cyan
  "CD4Teff" = "#8A6D00",  # deeper mustard
  "CD4Treg" = "#1F8A2B",  # deeper green
  "NK"      = "#8A3B14"   # deeper brown-orange
)

out_dir <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/vax_response/CyTOF/Unfiltered/T2_Ab_titre"
out_pdf <- file.path(out_dir, "Venn_TC_vs_DS_T2_subsets_LISTED_v2.pdf")
out_png <- file.path(out_dir, "Venn_TC_vs_DS_T2_subsets_LISTED_v2.png")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------
# HELPERS
# -----------------------------
stopifnot(file.exists(in_ds), file.exists(in_tc))

short_label <- function(file, subset) {
  file <- as.character(file)
  subset <- as.character(subset)
  
  file_as_path <- gsub("_+", "/", file)
  
  out <- subset
  out <- sub(paste0("^", stringr::fixed(file_as_path), "/?"), "", out)
  out <- sub(paste0("^", stringr::fixed(file), "/?"), "", out)
  
  parts <- strsplit(out, "/", fixed = TRUE)[[1]]
  parts <- parts[parts != ""]
  if (length(parts) > 3) out <- paste(tail(parts, 3), collapse = "/") else out <- paste(parts, collapse = "/")
  out
}

region_positions <- function(n, y_top = 0.85, y_bottom = -0.85) {
  if (n == 0) return(numeric(0))
  if (n == 1) return(mean(c(y_top, y_bottom)))
  seq(y_top, y_bottom, length.out = n)
}

make_region_df <- function(df, region, x) {
  if (nrow(df) == 0) return(tibble())
  df %>%
    arrange(FDR_file, desc(abs(slope_titre))) %>%
    mutate(
      region = region,
      x = x,
      y = region_positions(n()),
      label_short = mapply(short_label, file, subset, USE.NAMES = FALSE),
      lineage = as.character(lineage)
    )
}

# -----------------------------
# READ + DEFINE SETS
# -----------------------------
ds <- readr::read_csv(in_ds, show_col_types = FALSE) %>% mutate(group = "DS")
tc <- readr::read_csv(in_tc, show_col_types = FALSE) %>% mutate(group = "TC")

req <- c("file","subset","lineage","FDR_file","slope_titre")
if (!all(req %in% names(ds))) stop("DS table missing: ", paste(setdiff(req, names(ds)), collapse = ", "))
if (!all(req %in% names(tc))) stop("TC table missing: ", paste(setdiff(req, names(tc)), collapse = ", "))

ds <- ds %>% mutate(subset = as.character(subset), lineage = as.character(lineage))
tc <- tc %>% mutate(subset = as.character(subset), lineage = as.character(lineage))

set_ds <- unique(ds$subset)
set_tc <- unique(tc$subset)

only_ds <- setdiff(set_ds, set_tc)
only_tc <- setdiff(set_tc, set_ds)
both    <- intersect(set_ds, set_tc)

df_only_ds <- ds %>% filter(subset %in% only_ds)
df_only_tc <- tc %>% filter(subset %in% only_tc)

df_both <- bind_rows(
  tc %>% filter(subset %in% both),
  ds %>% filter(subset %in% both)
) %>%
  group_by(subset) %>%
  slice(1) %>%
  ungroup()

labs_ds <- make_region_df(df_only_ds, region = "DS_only", x = -0.62)
labs_b  <- make_region_df(df_both,    region = "Both",    x =  0.00)
labs_tc <- make_region_df(df_only_tc, region = "TC_only", x =  0.62)

labs_all <- bind_rows(labs_ds, labs_b, labs_tc)

# -----------------------------
# DRAW VENN (even bigger circles, farther apart)
# -----------------------------
r <- 1.30  # bigger radius
centers <- tibble(
  grp = c("DS","TC"),
  cx  = c(-0.92, 0.92),   # farther apart
  cy  = c(0, 0)
)

theta <- seq(0, 2*pi, length.out = 400)
circles <- centers %>%
  tidyr::crossing(theta = theta) %>%
  mutate(
    x = cx + r * cos(theta),
    y = cy + r * sin(theta)
  )

# push label columns inward so they clear outlines comfortably
labs_ds <- labs_ds %>% mutate(x = -1.02)
labs_b  <- labs_b  %>% mutate(x =  0.00)
labs_tc <- labs_tc %>% mutate(x =  1.02)
labs_all <- bind_rows(labs_ds, labs_b, labs_tc)

legend_pts <- tibble(
  lineage = factor(names(pal_lineage2), levels = names(pal_lineage2)),
  x =  10,
  y =  10
)

p <- ggplot() +
  geom_path(
    data = circles %>% filter(grp == "DS"),
    aes(x = x, y = y),
    linewidth = 2.4,
    lineend = "round",
    color = pal_grp["DS"]
  ) +
  geom_path(
    data = circles %>% filter(grp == "TC"),
    aes(x = x, y = y),
    linewidth = 2.4,
    lineend = "round",
    color = pal_grp["TC"]
  ) +
  annotate("text", x = -1.25, y = 1.62, label = "DS", size = 7, fontface = "bold") +
  annotate("text", x =  1.25, y = 1.62, label = "TC", size = 7, fontface = "bold") +
  geom_text(
    data = labs_all,
    aes(x = x, y = y, label = label_short, color = lineage),
    size = 4.3,
    fontface = "bold",
    alpha = 1.0,
    lineheight = 0.95,
    show.legend = FALSE
  ) +
  geom_point(
    data = legend_pts,
    aes(x = x, y = y, color = lineage),
    size = 4.8,
    shape = 16
  ) +
  scale_color_manual(values = pal_lineage2, name = "Lineage") +
  coord_equal(xlim = c(-2.6, 2.6), ylim = c(-1.75, 1.90), expand = FALSE) +
  labs(title = "T2 titre–correlated CyTOF@T1 subsets (TC vs DS)") +
  theme_void(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 22),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 12),
    legend.key.height = unit(0.6, "cm"),
    legend.key.width  = unit(0.6, "cm")
  ) +
  guides(color = guide_legend(override.aes = list(shape = 16, size = 5)))

ggsave(out_pdf, p, width = 13.5, height = 9.0, units = "in", dpi = 300)
ggsave(out_png, p, width = 13.5, height = 9.0, units = "in", dpi = 600)

message("Wrote: ", out_pdf)
message("Wrote: ", out_png)

message("Counts: DS-only=", length(only_ds), " | overlap=", length(both), " | TC-only=", length(only_tc))
