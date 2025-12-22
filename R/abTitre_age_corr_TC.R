###############################################################################
##  Ab titre @ T3 vs Age CORRELATIONS  – Control,  T3
##  (plot both groups whenever ≥1 has p<0.05)
###############################################################################
library(tidyverse)
library(readxl)
library(ggpubr)

## 1.  COLOURS -----------------------------------------------------------------
col_map <- c("Control"       = "#4DBBD5",
             "Down Syndrome" = "#E6847D")

## 2.  PATHS -------------------------------------------------------------------
out_base <- "/Users/rgomez/Khor_covidvax_response_IMPACD/plots_RG_2025_05/Age"
dir.create(out_base, recursive = TRUE, showWarnings = FALSE)

rdata_file <- "/Users/rgomez/Khor_covidvax_response_IMPACD/data/counts/flow/Bcells_non-PB.Rdata"
ab_file    <- "/Users/rgomez/Khor_covidvax_response_IMPACD/tables/ab_titer.csv"


## 3.  LOAD DATA ---------------------------------------------------------------
load(rdata_file)
pctParent <- matrices$pctParent
design    <- matrices$design %>% mutate(across(where(is.character), trimws))
ab_df     <- read_csv(ab_file, show_col_types = FALSE)
## ---- Build T3‑titre lookup ---------------------------
# design must have patientId + timePoint + testId
t3_ab <- design %>% 
  filter(timePoint == "T3") %>%          # keep only the T3 rows
  dplyr::select(sampleName, testId) %>%          #    ↳ one row per donor
  left_join(ab_df, by = "testId") %>%    # bring in the titre
  dplyr::select(sampleName, Covid_ab_in_plasma)  # keep what we need

grp_col <- if ("patientType" %in% names(design)) "patientType" else "studyGroup"

## ---- Age vs T3 Ab‑titre (Controls only) -----------------------------------
# 1.  Assemble the data frame
age_ab_df <- design %>% 
  filter(timePoint == "T3",                       # only T3 samples
         .data[[grp_col]] == "Control") %>%      # only Control donors
  dplyr::select(sampleName, ageAtDraw) %>%              # adjust if your age column differs
  left_join(t3_ab, by = "sampleName") %>%        # bring in the titre
  filter(complete.cases(ageAtDraw, Covid_ab_in_plasma))# drop NA pairs

# 2.  Spearman correlation
cor_res <- cor.test(age_ab_df$ageAtDraw,
                    age_ab_df$Covid_ab_in_plasma,
                    method = "spearman")

cat(sprintf("Spearman ρ = %.2f  (P = %.3g),  n = %d\n",
            cor_res$estimate,
            cor_res$p.value,
            nrow(age_ab_df)))

# 3.  Quick scatter + trend  ────────────────────────────────────────────────
ggplot(age_ab_df, aes(ageAtDraw, Covid_ab_in_plasma)) +
  ## 1️⃣ switch to a single “stroke + fill” point and thin outline
  geom_point(shape = 21, size = 3,
             fill = "#4DBBD5", colour = "black", stroke = 0.25) +
  ## 2️⃣ log2-scale the y-axis
  scale_y_continuous(trans = "log2",
                     name = "Covid Ab titre (T3, log2)") +
  geom_smooth(method = "lm", se = FALSE, colour = "#4DBBD5") +
  annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.05,
           label = sprintf("ρ = %.2f,  P = %.3g",
                           cor_res$estimate, cor_res$p.value),
           size = 4) +
  labs(title = "TC donors: Age vs T3 Ab titre",
       x = "Age (years)") +
  theme_bw()

ggsave(file.path(out_base, "TC_Age_vs_T3_log2_AbTitre.png"),
       width = 6, height = 4, dpi = 300)

