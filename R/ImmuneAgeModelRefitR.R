# ===== Refit PC1 clock using only features with FDR < 0.05 from the mini-clock test =====
# Do this TWICE: (A) DS-filtered pipeline, (B) UNFILTERED pipeline
# Outputs: refit scree, PC1~Age plots (TC & DS), DiffAge boxplot, per-sample CSVs

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(ggplot2); library(scales);library(tibble)
})

pal <- c(TC = "#0533ff", DS = "#ff2600")

# ----------------------------
# (A) DS-filtered pipeline
# ----------------------------
base_ds   <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/DSfiltered"
pass_fp   <- file.path(base_ds, "miniclock_DiffAge_by_subset.csv")                 # has FDR
z_ctrl_fp <- file.path(base_ds, "z_ctrl_DSfiltered.csv")
z_ds_fp   <- file.path(base_ds, "z_ds_DSfiltered.csv")
cache2_fp <- file.path(base_ds, "STEP2_DSfiltered_cache.rds")                      # for Age/sex

# 1) read pass list (FDR < 0.05) and z matrices
PASS <- read_csv(pass_fp, show_col_types = FALSE) %>% filter(FDR < 0.05) %>% pull(subset) %>% unique()
Zc   <- read_csv(z_ctrl_fp, show_col_types = FALSE) %>% rename(subset = feature)
Zd   <- read_csv(z_ds_fp,   show_col_types = FALSE) %>% rename(subset = feature)
if (!all(PASS %in% Zc$subset)) stop("Some passing features not found in z_ctrl_DSfiltered.csv")

Zc_sel <- as.matrix(Zc %>% filter(subset %in% PASS) %>% column_to_rownames("subset"))
Zd_sel <- as.matrix(Zd %>% filter(subset %in% PASS) %>% column_to_rownames("subset"))

# 2) get Ages for the columns (from cache)
cache2   <- readRDS(cache2_fp); src_cache <- cache2$src_cache
get_age <- function(sf, pool) src_cache[[sf]]$design %>% filter(sampleName %in% pool) %>%
  select(sampleName, ageAtDraw)
age_ctrl <- bind_rows(lapply(names(src_cache), get_age, pool = colnames(Zc_sel))) %>%
  distinct(sampleName, .keep_all = TRUE) %>% rename(Age = ageAtDraw)
age_ds   <- bind_rows(lapply(names(src_cache), get_age, pool = colnames(Zd_sel))) %>%
  distinct(sampleName, .keep_all = TRUE) %>% rename(Age = ageAtDraw)

# 3) PCA on Controls (selected rows only; already standardized)
X_ctrl  <- t(Zc_sel)
pca_ref <- prcomp(X_ctrl, center = FALSE, scale. = FALSE)
pc_ctrl <- pca_ref$x
pc_ds   <- if (ncol(Zd_sel) > 0) predict(pca_ref, newdata = t(Zd_sel)) else
  matrix(numeric(), nrow = 0, ncol = ncol(pc_ctrl),
         dimnames = list(character(), colnames(pc_ctrl)))

# 4) Clock: Age ~ PC1 in Controls; project DS; DiffAge
df_ctrl <- tibble(sampleName = rownames(pc_ctrl),
                  PC1 = pc_ctrl[, "PC1", drop = TRUE]) %>%
  left_join(age_ctrl, by = "sampleName")
df_ds   <- tibble(sampleName = rownames(pc_ds),
                  PC1 = pc_ds[, "PC1", drop = TRUE]) %>%
  left_join(age_ds,   by = "sampleName")

fit <- lm(Age ~ PC1, data = df_ctrl)
df_ctrl$ControlAge <- predict(fit, newdata = df_ctrl)
df_ds$ControlAge   <- predict(fit, newdata = df_ds)
df_ctrl$DiffAge <- df_ctrl$ControlAge - df_ctrl$Age
df_ds$DiffAge   <- df_ds$ControlAge   - df_ds$Age
r2 <- round(summary(fit)$r.squared, 2)

# 5) Plots (DS-filtered, refit)
p_scree <- tibble(PC = paste0("PC", seq_along(pca_ref$sdev)),
                  var = (pca_ref$sdev^2)/sum(pca_ref$sdev^2),
                  cum = cumsum(var)) %>%
  ggplot(aes(x = seq_along(PC), y = var)) +
  geom_col(fill = "#606dbc", width = 0.7) +
  geom_line(aes(y = cum), color = "grey30") +
  geom_point(aes(y = cum), color = "grey30", size = 1.4) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_x_continuous(breaks = pretty_breaks()) +
  labs(title = "PCA scree (Controls, DS-filtered; FDR<0.05 feature set)",
       x = "PC", y = "Variance explained") +
  theme_classic(base_size = 12)

p_tc <- ggplot(df_ctrl, aes(PC1, Age)) +
  geom_point(color = pal["TC"], size = 2.2, alpha = 0.9) +
  geom_smooth(method = "lm", se = TRUE, color = "grey20", fill = "grey70", alpha = 0.35) +
  annotate("text", x = Inf, y = Inf, label = paste0("R^2 = ", r2),
           hjust = 1.1, vjust = 1.2, size = 4.5) +
  labs(title = "Controls (TC): Age vs PC1 (DS-filtered; FDR<0.05 set)",
       x = "PC1", y = "Age (years)") +
  theme_classic(base_size = 12) + theme(plot.title.position = "plot")

p_ds <- ggplot(df_ds, aes(PC1, Age)) +
  geom_point(color = pal["DS"], size = 2.2, alpha = 0.9) +
  geom_abline(intercept = coef(fit)[1], slope = coef(fit)[2], color = "grey20") +
  labs(title = "Down syndrome (DS): Age vs PC1 (projected; DS-filtered; FDR<0.05 set)",
       x = "PC1", y = "Age (years)") +
  theme_classic(base_size = 12) + theme(plot.title.position = "plot")

df_box <- bind_rows(df_ctrl %>% transmute(Group = "TC", DiffAge),
                    df_ds   %>% transmute(Group = "DS", DiffAge))
pval <- tryCatch(wilcox.test(DiffAge ~ Group, data = df_box)$p.value, error = function(e) NA_real_)
p_lab <- if (is.na(pval)) "p = NA" else paste0("Mann–Whitney p = ", format.pval(pval, digits = 2))
p_box <- ggplot(df_box, aes(Group, DiffAge, fill = Group)) +
  geom_boxplot(width = 0.55, alpha = 0.85, outlier.shape = NA, colour = "black") +
  geom_jitter(width = 0.12, size = 2.0, alpha = 0.85, colour = "black") +
  scale_fill_manual(values = pal) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  #annotate("text", x = 1.5, y = max(df_box$DiffAge, na.rm = TRUE) * 1.05, label = p_lab, size = 4.2) +
  labs(title = "Immune age – chronological age (DiffAge; DS-filtered; FDR<0.05 set)",
       x = NULL, y = "DiffAge (years)") +
  theme_classic(base_size = 12) + theme(legend.position = "none", plot.title.position = "plot")
y_top   <- max(df_box$DiffAge, na.rm = TRUE)
p_box <- p_box +annotate("text", x = 1.5, y = y_top * 1.09, label = p_lab, size = 4) +
  annotate("text", x = 1.5, y = y_top * 1.02, label = "+19.7 years (DS − TC)", size = 3)
# Make everything smaller so titles don’t get cut off
shrink_theme <- theme(
  text        = element_text(size = 9),
  plot.title  = element_text(size = 10),
  axis.title  = element_text(size = 9),
  axis.text   = element_text(size = 8),
  legend.title= element_text(size = 8),
  legend.text = element_text(size = 8)
)

p_tc <- p_tc + shrink_theme
p_ds <- p_ds + shrink_theme
p_box<- p_box + shrink_theme
# 6) Save (DS-filtered, refit)
write_csv(df_ctrl, file.path(base_ds, "controls_PC1_Age_ControlAge_DiffAge_FDR005_DSfiltered.csv"))
write_csv(df_ds,   file.path(base_ds, "ds_PC1_Age_ControlAge_DiffAge_FDR005_DSfiltered.csv"))
ggsave(file.path(base_ds, "pca_scree_FDR005_DSfiltered.pdf"), p_scree, width = 6, height = 4.5, device = cairo_pdf)
ggsave(file.path(base_ds, "panel_TC_PC1_vs_Age_FDR005_DSfiltered.pdf"), p_tc, width = 5.5, height = 4.5, device = cairo_pdf)
ggsave(file.path(base_ds, "panel_DS_PC1_vs_Age_FDR005_DSfiltered.pdf"), p_ds, width = 5.5, height = 4.5, device = cairo_pdf)
ggsave(file.path(base_ds, "panel_DiffAge_boxplot_FDR005_DSfiltered.pdf"), p_box, width = 5.0, height = 4.5, device = cairo_pdf)

# ----------------------------
# (B) UNFILTERED pipeline
# ----------------------------
base_unf  <- "/Users/rgomez/Khor_covidvax_response_IMPACD/results_RG_2025_05/Age/CyTOF/Unfiltered/Clock_0.71_unfiltered"
pass_unf  <- file.path(base_unf, "miniclock_DiffAge_by_subset_UNFILTERED.csv")     # FDR column
z_ctrl_u  <- file.path(base_unf, "z_ctrl.csv")
z_ds_u    <- file.path(base_unf, "z_ds.csv")
cache2_u  <- file.path(base_unf, "STEP2_cache.rds")

PASS_u <- read_csv(pass_unf, show_col_types = FALSE) %>% filter(FDR < 0.05) %>% pull(subset) %>% unique()
Zu_c   <- read_csv(z_ctrl_u, show_col_types = FALSE) %>% rename(subset = feature)
Zu_d   <- read_csv(z_ds_u,   show_col_types = FALSE) %>% rename(subset = feature)
Zu_c_sel <- as.matrix(Zu_c %>% filter(subset %in% PASS_u) %>% column_to_rownames("subset"))
Zu_d_sel <- as.matrix(Zu_d %>% filter(subset %in% PASS_u) %>% column_to_rownames("subset"))

cache2u   <- readRDS(cache2_u); src_cache_u <- cache2u$src_cache
get_age_u <- function(sf, pool) src_cache_u[[sf]]$design %>% filter(sampleName %in% pool) %>%
  select(sampleName, ageAtDraw)
age_ctrl_u <- bind_rows(lapply(names(src_cache_u), get_age_u, pool = colnames(Zu_c_sel))) %>%
  distinct(sampleName, .keep_all = TRUE) %>% rename(Age = ageAtDraw)
age_ds_u   <- bind_rows(lapply(names(src_cache_u), get_age_u, pool = colnames(Zu_d_sel))) %>%
  distinct(sampleName, .keep_all = TRUE) %>% rename(Age = ageAtDraw)

Xc_u  <- t(Zu_c_sel)
pca_u <- prcomp(Xc_u, center = FALSE, scale. = FALSE)
pc_cu <- pca_u$x
pc_du <- if (ncol(Zu_d_sel) > 0) predict(pca_u, newdata = t(Zu_d_sel)) else
  matrix(numeric(), nrow = 0, ncol = ncol(pc_cu),
         dimnames = list(character(), colnames(pc_cu)))

df_cu <- tibble(sampleName = rownames(pc_cu), PC1 = pc_cu[, "PC1", drop = TRUE]) %>% left_join(age_ctrl_u, by = "sampleName")
df_du <- tibble(sampleName = rownames(pc_du), PC1 = pc_du[, "PC1", drop = TRUE]) %>% left_join(age_ds_u,   by = "sampleName")
fit_u <- lm(Age ~ PC1, data = df_cu)
df_cu$ControlAge <- predict(fit_u, newdata = df_cu); df_du$ControlAge <- predict(fit_u, newdata = df_du)
df_cu$DiffAge <- df_cu$ControlAge - df_cu$Age;      df_du$DiffAge <- df_du$ControlAge - df_du$Age
r2_u <- round(summary(fit_u)$r.squared, 2)

p_scree_u <- tibble(PC = paste0("PC", seq_along(pca_u$sdev)),
                    var = (pca_u$sdev^2)/sum(pca_u$sdev^2),
                    cum = cumsum(var)) %>%
  ggplot(aes(x = seq_along(PC), y = var)) +
  geom_col(fill = "#606dbc", width = 0.7) +
  geom_line(aes(y = cum), color = "grey30") +
  geom_point(aes(y = cum), color = "grey30", size = 1.4) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  scale_x_continuous(breaks = pretty_breaks()) +
  labs(title = "PCA scree (Controls, UNFILTERED; FDR<0.05 feature set)",
       x = "PC", y = "Variance explained") +
  theme_classic(base_size = 12)

p_tc_u <- ggplot(df_cu, aes(PC1, Age)) +
  geom_point(color = pal["TC"], size = 2.2, alpha = 0.9) +
  geom_smooth(method = "lm", se = TRUE, color = "grey20", fill = "grey70", alpha = 0.35) +
  annotate("text", x = Inf, y = Inf, label = paste0("R^2 = ", r2_u),
           hjust = 1.1, vjust = 1.2, size = 4.5) +
  labs(title = "Controls (TC): Age vs PC1 (UNFILTERED; FDR<0.05 set)",
       x = "PC1", y = "Age (years)") +
  theme_classic(base_size = 12) + theme(plot.title.position = "plot")

p_ds_u <- ggplot(df_du, aes(PC1, Age)) +
  geom_point(color = pal["DS"], size = 2.2, alpha = 0.9) +
  geom_abline(intercept = coef(fit_u)[1], slope = coef(fit_u)[2], color = "grey20") +
  labs(title = "Down syndrome (DS): Age vs PC1 (projected; UNFILTERED; FDR<0.05 set)",
       x = "PC1", y = "Age (years)") +
  theme_classic(base_size = 12) + theme(plot.title.position = "plot")

df_box_u <- bind_rows(df_cu %>% transmute(Group = "TC", DiffAge),
                      df_du %>% transmute(Group = "DS", DiffAge))
pval_u <- tryCatch(wilcox.test(DiffAge ~ Group, data = df_box_u)$p.value, error = function(e) NA_real_)
p_lab_u <- if (is.na(pval_u)) "p = NA" else paste0("Mann–Whitney p = ", format.pval(pval_u, digits = 2))
p_box_u <- ggplot(df_box_u, aes(Group, DiffAge, fill = Group)) +
  geom_boxplot(width = 0.55, alpha = 0.85, outlier.shape = NA, colour = "black") +
  geom_jitter(width = 0.12, size = 2.0, alpha = 0.85, colour = "black") +
  scale_fill_manual(values = pal) +
  geom_hline(yintercept = 0, linetype = 2, colour = "grey50") +
  #annotate("text", x = 1.5, y = max(df_box_u$DiffAge, na.rm = TRUE) * 1.05, label = p_lab_u, size = 4.2) +
  labs(title = "Immune age – chronological age (DiffAge; UNFILTERED; FDR<0.05 set)",
       x = NULL, y = "DiffAge (years)") +
  theme_classic(base_size = 12) + theme(legend.position = "none", plot.title.position = "plot")
y_top_u   <- max(df_box_u$DiffAge, na.rm = TRUE)
p_box_u <- p_box_u +annotate("text", x = 1.5, y = y_top_u * 1.09, label = p_lab_u, size = 4) +
  annotate("text", x = 1.5, y = y_top_u * 1.02, label = "+10.7 years (DS − TC)", size = 3)

shrink_theme <- theme(
  text        = element_text(size = 9),
  plot.title  = element_text(size = 10),
  axis.title  = element_text(size = 9),
  axis.text   = element_text(size = 8),
  legend.title= element_text(size = 8),
  legend.text = element_text(size = 8)
)

p_tc_u <- p_tc_u + shrink_theme
p_ds_u <- p_ds_u + shrink_theme
p_box_u<- p_box_u + shrink_theme

write_csv(df_cu, file.path(base_unf, "controls_PC1_Age_ControlAge_DiffAge_FDR005_UNFILTERED.csv"))
write_csv(df_du, file.path(base_unf, "ds_PC1_Age_ControlAge_DiffAge_FDR005_UNFILTERED.csv"))
ggsave(file.path(base_unf, "pca_scree_FDR005_UNFILTERED.pdf"), p_scree_u, width = 6, height = 4.5, device = cairo_pdf)
ggsave(file.path(base_unf, "panel_TC_PC1_vs_Age_FDR005_UNFILTERED.pdf"), p_tc_u, width = 5.5, height = 4.5, device = cairo_pdf)
ggsave(file.path(base_unf, "panel_DS_PC1_vs_Age_FDR005_UNFILTERED.pdf"), p_ds_u, width = 5.5, height = 4.5, device = cairo_pdf)
ggsave(file.path(base_unf, "panel_DiffAge_boxplot_FDR005_UNFILTERED.pdf"), p_box_u, width = 5.0, height = 4.5, device = cairo_pdf)

message("Refit clocks complete (DS-filtered & UNFILTERED).")
