library(tidyverse)
library(dplyr)

DS_sex_tbl <- matrices$design %>%
  dplyr::filter(patientType == "Down Syndrome") %>%
  dplyr::select(khorLabId, sex) %>%
  dplyr::distinct() %>%
  dplyr::arrange(khorLabId)

DS_sex_tbl %>% count(sex)
library(dplyr)

# Build 2x2 table: Group (DS vs TC) x sex (Female vs Male)
tab <- matrices$design %>%
  dplyr::filter(patientType %in% c("Down Syndrome", "Control")) %>%
  dplyr::filter(sex %in% c("female", "male")) %>%
  dplyr::mutate(
    patientType = factor(patientType, levels = c("Control", "Down Syndrome")),
    sex         = factor(sex, levels = c("female", "male"))
  ) %>%
  dplyr::count(patientType, sex) %>%
  tidyr::pivot_wider(names_from = sex, values_from = n, values_fill = 0) %>%
  tibble::column_to_rownames("patientType") %>%
  as.matrix()

tab
fisher.test(tab)      # primary
chisq.test(tab)       # optional / compare
