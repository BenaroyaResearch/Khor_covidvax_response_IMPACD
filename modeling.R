library(tidyverse)
library(betareg)
library(limma)
library(contrast)
library(emmeans)

# Load and prep data ----------------------------------------------------------

load("transfer/for_analysis.RData")

design = design_model
design$specificity = design$specifity

# Prep percent parent
pctParent = pctParent_wide
rownames(pctParent) = pctParent$cellSubset
pctParent = dplyr::select(pctParent, -cellSubset)
pctParent = pctParent[match(cellSubsets$cellSubset, rownames(pctParent)), 
                      match(design$sample_name,     colnames(pctParent))]

# Prep parentCount
parentCount = parentCount_wide
rownames(parentCount) = parentCount$cellSubset
parentCount = dplyr::select(parentCount, -cellSubset)
parentCount = parentCount[match(cellSubsets$cellSubset, rownames(parentCount)), 
                            match(design$sample_name,     colnames(parentCount))]

# we also need to normalize the counts to CPM of compartment
parentCount_CPM = parentCount[, dplyr::filter(design, compartment == "all Bcells")$sample_name]
parentCount_CPM = t(t(parentCount_CPM*10^6) / dplyr::filter(design, compartment == "all Bcells")$totalBcells)

parentCount_CPM_ag = parentCount[, dplyr::filter(design, compartment == "ag specific")$sample_name]
parentCount_CPM_ag = t(t(parentCount_CPM_ag*10^6) / dplyr::filter(design, compartment == "ag specific")$antigenSpecificCells)

parentCount_CPM = cbind(parentCount_CPM, parentCount_CPM_ag)
parentCount_CPM = data.frame(parentCount_CPM)

parentCount_CPM = parentCount_CPM[match(cellSubsets$cellSubset, rownames(parentCount_CPM)), 
                              match(design$sample_name,     colnames(parentCount_CPM))]
parentCount_CPM[is.na(parentCount_CPM)] = 0

# Prep counts
counts = counts_wide
rownames(counts) = counts$cellSubset
counts = dplyr::select(counts, -cellSubset)
counts = counts[match(cellSubsets$cellSubset, rownames(parentCount)), 
                match(design$sample_name,     colnames(parentCount))]

# check if there are any NAs in pctParent (there should)
sum(is.na(pctParent))

weights = log10(parentCount_CPM + 0.01)
weights = log10(parentCount + 0.01)
# everything that is negative had a parent count of zero, so let's set it zero
weights[weights<0] = 0

# now we can set the NAs in pctParent to zero
pctParent[is.na(pctParent)] = 0

# Simple two group comparison across all time points ---------------------------
# I have previously run analysis, and FCRL5+/IgD+/CD11c+ has shown some big changes 
subset_ = "FCRL5+/IgD+/CD11c+"

data = data.frame(sample_name = colnames(pctParent),
                  # pctParent = as.numeric(pctParent[subset_,])/100,# for beta regression
                  pctParent = as.numeric(pctParent[subset_,]), # for other modeling
                  weights = as.numeric(weights[subset_,])
                  )

data = merge(data, design, by = "sample_name")

data_ = data %>% dplyr::filter(enrichment =="pre", 
                                specificity == "none")

data_$studyGroup = "TC"
data_$studyGroup[data_$patientType == "Down Syndrome"] = "DS"
data_$studyGroup = factor(data_$studyGroup, levels = c("TC", "DS"))

hist(data_$pctParent, breaks = 20)
min(data_$pctParent)
max(data_$pctParent)

fit = glm(pctParent ~ studyGroup, data = data_, weights = data_$weights)
summary(fit)

# plot histogram of residuals
hist(residuals(fit), breaks = 20)
AIC(fit)

coef(fit)

boxplot(resid(fit)~fitted(fit)) 
plot(resid(fit)~fitted(fit)) 
boxplot(resid(fit) ~ data_$studyGroup)  ## variances should be homogeneous for each group

emmeans(fit, ~studyGroup)
# fitted(fit)

data_$predicted <- predict(fit, newdata = data_, type = "response")


ggplot(data_, aes(x = studyGroup, y = pctParent)) + 
  theme_bw() +
  geom_boxplot(aes(fill = studyGroup), color = "black", outlier.shape = NA) +
  geom_jitter(aes(fill = studyGroup), shape = 21, color = "black", size = 1, stroke = 0.5, position=position_jitterdodge(dodge.width = 0.9)) + 
  geom_point(aes(y = predicted), fill = "darkred", size = 3, shape = 21) +
  scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
  scale_color_manual(values = c("#56B4E9", "#E69F00")) +
  labs(x = "Study group", y = "Percent parent", fill = element_blank(), title = "Two group comparison") +
  theme(legend.position = "none")

coef(fit)[2]
foldChange = (coef(fit)[2] + coef(fit)[1]) / coef(fit)[1]
foldChange
# studyGroupDS 
# 2.752638 

ds_vs_hc <- contrast::contrast(fit, 
                               list(studyGroup = "DS"),
                               list(studyGroup = "TC")
)

print(ds_vs_hc)
ds_vs_hc$foldChange
# [,1]
# 1 2.752638

# more comprehensive model by time point -----------------------------------
fit2 = glm(pctParent ~ studyGroup*timePoint, data = data_, weights = data_$weights)
summary(fit2)

# plot histogram of residuals
hist(residuals(fit2), breaks = 20)
AIC(fit2)
coef(fit2)

boxplot(resid(fit2)~fitted(fit2)) 
plot(resid(fit2)~fitted(fit2)) 
boxplot(resid(fit2) ~ data_$studyGroup)  ## variances should be homogeneous for each group

emmeans(fit2, ~studyGroup | timePoint)

# fitted(fit2)

data_$predicted <- predict(fit2, newdata = data_, type = "response")


ggplot(data_, aes(x = studyGroup, y = pctParent)) + 
  theme_bw() +
  geom_boxplot(aes(fill = studyGroup), color = "black", outlier.shape = NA) +
  # geom_jitter(aes(fill = studyGroup, size = ageAtDraw), shape = 21, color = "black", size = 1, stroke = 0.5, position=position_jitterdodge(dodge.width = 0.9)) + 
  geom_jitter(aes(fill = studyGroup, size = ageAtDraw), shape = 21, color = "black", stroke = 0.5, position=position_jitterdodge(dodge.width = 1)) + 
  geom_point(aes(y = predicted), fill = "darkred", size = 3, shape = 21) +
  scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
  scale_color_manual(values = c("#56B4E9", "#E69F00")) + 
  facet_wrap(~timePoint) +
  labs(x = "Study group", y = "Percent parent", fill = element_blank(), title = "FCRL5+/IgD+/CD11c+ in entire B cell compartment") +
  theme(legend.position = "right")

## First contrast: DS vs TC ----------------------------------------------------
ds_vs_hc_2 <- contrast::contrast(fit2, 
                     list(studyGroup = "DS", timePoint = c("T1", "T2", "T3")),
                     list(studyGroup = "TC", timePoint = c("T1", "T2", "T3")),
                     type = "average"
)

print(ds_vs_hc_2, X = TRUE)
ds_vs_hc_2$foldChange
mean(ds_vs_hc_2$foldChange)

# Get t-value
t_value = ds_vs_hc_2$testStat

# Compute degrees of freedom
df = df.residual(ds_vs_hc_2)

# Compute two-tailed p-value
p_value <- 2 * pt(abs(t_value), df = df, lower.tail = FALSE)
p_value

## Second contrast: DS vs TC by time point -------------------------------------
ds_vs_hc_by_tp <- contrast::contrast(fit2, 
                                 list(studyGroup = "DS", timePoint = c("T1", "T2", "T3")),
                                 list(studyGroup = "TC", timePoint = c("T1", "T2", "T3"))
)

print(ds_vs_hc_by_tp, X = F)
ds_vs_hc_by_tp$foldChange


# Get t-value
t_value = ds_vs_hc_by_tp$testStat

# Compute degrees of freedom
df = df.residual(ds_vs_hc_by_tp)

# Compute two-tailed p-value
p_value <- 2 * pt(abs(t_value), df = df, lower.tail = FALSE)
p_value

## Third contrast: T1 vs T2 in healty -------------------------------------
differences_T1_T2 <- contrast::contrast(fit2, 
                                     list(studyGroup = c("TC"), timePoint = c("T2")),
                                     list(studyGroup = c("TC"), timePoint = c("T1"))
)

print(differences_T1_T2, X = F)
differences_T1_T2$foldChange


# Get t-value
t_value = differences_T1_T2$testStat

# Compute degrees of freedom
df = df.residual(differences_T1_T2)

# Compute two-tailed p-value
p_value <- 2 * pt(abs(t_value), df = df, lower.tail = FALSE)
p_value

# Beta regression -----------------------------------------------------------
ubset_ = "FCRL5+/IgD+/CD11c+"

data = data.frame(sample_name = colnames(pctParent),
                  pctParent = as.numeric(pctParent[subset_,])/100,# for beta regression
                  # pctParent = as.numeric(pctParent[subset_,]), # for other modeling
                  weights = as.numeric(weights[subset_,])
)

data = merge(data, design, by = "sample_name")

data_ = data %>% dplyr::filter(enrichment =="pre", 
                               specificity == "none")

data_$studyGroup = "TC"
data_$studyGroup[data_$patientType == "Down Syndrome"] = "DS"
data_$studyGroup = factor(data_$studyGroup, levels = c("TC", "DS"))

hist(data_$pctParent, breaks = 20)
min(data_$pctParent)
max(data_$pctParent)

data_$pctParent[data_$pctParent == 0] = 0.0001

fit = betareg(pctParent ~ studyGroup, data = data_, weights = data_$weights)
summary(fit)

# plot histogram of residuals
hist(residuals(fit), breaks = 20)
AIC(fit)

coef(fit)

boxplot(resid(fit)~fitted(fit)) 
plot(resid(fit)~fitted(fit)) 
boxplot(resid(fit) ~ data_$studyGroup)  ## variances should be homogeneous for each group

emmeans(fit, ~studyGroup)
# fitted(fit)

data_$predicted <- predict(fit, newdata = data_, type = "response")


ggplot(data_, aes(x = studyGroup, y = pctParent)) + 
  theme_bw() +
  geom_boxplot(aes(fill = studyGroup), color = "black", outlier.shape = NA) +
  geom_jitter(aes(fill = studyGroup), shape = 21, color = "black", size = 1, stroke = 0.5, position=position_jitterdodge(dodge.width = 0.9)) + 
  geom_point(aes(y = predicted), fill = "darkred", size = 3, shape = 21) +
  scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
  scale_color_manual(values = c("#56B4E9", "#E69F00")) +
  labs(x = "Study group", y = "Percent parent", fill = element_blank(), title = "Two group comparison") +
  theme(legend.position = "none")

# tab_model(fit)

# from previous modeling:
# coef(fit)[2]
# foldChange = (coef(fit)[2] + coef(fit)[1]) / coef(fit)[1]
# foldChange
# studyGroupDS 
# 2.752638 

# transforming after beta regression
hc = 1 / (1 + exp(-coef(fit)[1]))
ds = 1 / (1 + exp(-coef(fit)[1] - coef(fit)[2]))

foldChange = ds / hc
foldChange
# (Intercept) 
# 2.534455 

ds_vs_hc <- contrast::contrast(fit, 
                               list(studyGroup = "DS"),
                               list(studyGroup = "TC")
)

print(ds_vs_hc)
ds_vs_hc$foldChange
# [,1]
# 1 2.752638

## Include time point in the model -------------------------------------------
fit2 = betareg(pctParent ~ studyGroup*timePoint, data = data_, weights = data_$weights)
summary(fit2)

# plot histogram of residuals
hist(residuals(fit2), breaks = 20)
AIC(fit2)
coef(fit2)

boxplot(resid(fit2)~fitted(fit2)) 
plot(resid(fit2)~fitted(fit2)) 
boxplot(resid(fit2) ~ data_$studyGroup)  ## variances should be homogeneous for each group

emmeans(fit2, ~studyGroup | timePoint)

# fitted(fit2)

data_$predicted <- predict(fit2, newdata = data_, type = "response")


ggplot(dplyr::filter(data_, weights > 0)
       , aes(x = studyGroup, y = pctParent)) + 
  theme_bw() +
  geom_boxplot(aes(fill = studyGroup), color = "black", outlier.shape = NA) +
  # geom_jitter(aes(fill = studyGroup, size = ageAtDraw), shape = 21, color = "black", size = 1, stroke = 0.5, position=position_jitterdodge(dodge.width = 0.9)) + 
  geom_jitter(aes(fill = studyGroup, size = weights), shape = 21, color = "black", stroke = 0.5, position=position_jitterdodge(dodge.width = 1)) + 
  geom_point(aes(y = predicted), fill = "darkred", size = 3, shape = 21) +
  scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
  scale_color_manual(values = c("#56B4E9", "#E69F00")) + 
  facet_wrap(~timePoint) +
  labs(x = "Study group", y = "Percent parent", fill = element_blank(), title = "Two group comparison") +
  theme(legend.position = "right")

coefficients <- coef(fit2)

contrast.matrix_ds <- matrix(c(0, 1, 0, 0, 0, 0, 0), nrow = 1)  # Contrasting level "A" with
contrast_estimate_ds <- contrast.matrix_ds %*% coefficients
1 / (1 + exp(-contrast_estimate_ds))


contrast.matrix_hc <- matrix(c(1, 0, 0, 0, 0, 0, 0), nrow = 1) 
contrast_estimate_hc <- contrast.matrix_hc %*% coefficients

hc = 1 / (1 + exp(-contrast_estimate_hc))
ds = 1 / (1 + exp(-contrast_estimate_hc - contrast_estimate))

foldChange = ds / hc
foldChange

# Compute standard errors using delta method
# First, compute the variance-covariance matrix of coefficients
vcov_matrix <- vcov(fit2)

contrast.matrix <- matrix(c(-1, 1, 0, 0, 0, 0, 0), nrow = 1)  # Contrasting level "A" with
contrast_estimate <- contrast.matrix %*% coefficients
# Compute standard errors for the contrasts
contrast_se <- sqrt(contrast.matrix %*% vcov_matrix %*% t(contrast.matrix))

z_values <- contrast_estimate / contrast_se

p_values <- 2 * pnorm(abs(z_values), lower.tail = FALSE)
p_values


# compare the contrast estimates
# 
contrast_estimate
contrast_estimate_ds-contrast_estimate_hc
# so making the constrast matrix apropriatly works as well
# might have to go that route where I calculate the coefficient estimates for both levels for a logFoldChange
# calculation

# add age -----------------------------------
fit3 = glm(pctParent ~ studyGroup*timePoint + ageAtDraw, data = data_, weights = data_$weights)
summary(fit3)

# Include compartment -----------------------------------
subset_ = "FCRL5+/IgD+/CD11c+"

data = data.frame(sample_name = colnames(pctParent),
                  # pctParent = as.numeric(pctParent[subset_,])/100,# for beta regression
                  pctParent = as.numeric(pctParent[subset_,]), # for other modeling
                  weights = as.numeric(weights[subset_,])
)

data = merge(data, design, by = "sample_name")

data_ = data %>% dplyr::filter((enrichment =="pre" & specificity == "none") |
                               (enrichment =="enriched" & specificity == "antigen"), 
                               )

data_$studyGroup = "TC"
data_$studyGroup[data_$patientType == "Down Syndrome"] = "DS"
data_$studyGroup = factor(data_$studyGroup, levels = c("TC", "DS"))

data_$compartment = ifelse(data_$specificity == "antigen", "antigen", "allBcells")
data_$compartment = factor(data_$compartment, levels = c("allBcells", "antigen"))

# hist(data_$pctParent, breaks = 20)
# min(data_$pctParent)
# max(data_$pctParent)

fit = glm(pctParent ~ studyGroup*timePoint*compartment, data = data_, weights = data_$weights)
summary(fit)

# plot histogram of residuals
hist(residuals(fit), breaks = 20)
AIC(fit)

coef(fit)

boxplot(resid(fit)~fitted(fit)) 
plot(resid(fit)~fitted(fit)) 
boxplot(resid(fit) ~ data_$studyGroup)  ## variances should be homogeneous for each group

emmeans(fit, ~studyGroup)
# fitted(fit)

data_$predicted <- predict(fit, newdata = data_, type = "response")


ggplot(dplyr::filter(data_, weights>0), aes(x = studyGroup, y = pctParent)) + 
  theme_bw() +
  geom_boxplot(aes(fill = studyGroup), color = "black", outlier.shape = NA) +
  # geom_jitter(aes(fill = studyGroup, size = ageAtDraw), shape = 21, color = "black", size = 1, stroke = 0.5, position=position_jitterdodge(dodge.width = 0.9)) + 
  geom_jitter(aes(fill = studyGroup, size = weights), shape = 21, color = "black", stroke = 0.5, position=position_jitterdodge(dodge.width = 1)) + 
  geom_point(aes(y = predicted), fill = "darkred", size = 3, shape = 21) +
  scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
  scale_color_manual(values = c("#56B4E9", "#E69F00")) + 
  facet_grid(compartment~timePoint) +
  labs(x = "Study group", y = "Percent parent", title = "FCRL5+/IgD+/CD11c+ across both compartments", size = "log10(weights)") +
  theme(legend.position = "right")

x = dplyr::filter(data_, compartment == "antigen")
parentCount_CPM["FCRL5+/IgD+/CD11c+", "Export_Enrich_B01_AL004_agspecific"]
parentCount["FCRL5+/IgD+/CD11c+", "Export_Enrich_B01_AL004_agspecific"]
counts["FCRL5+/IgD+/CD11c+", "Export_Enrich_B01_AL004_agspecific"]
pctParent["FCRL5+/IgD+/CD11c+", "Export_Enrich_B01_AL004_agspecific"]


# loop over all populations and calulate stats -------------------------------

models = list()
#initialize a progress bar
pb <- txtProgressBar(min = 0, max = nrow(pctParent), style = 3)
i = 0

for (subset_ in row.names(pctParent)) {
  # update the progress bar
  i = i + 1
  setTxtProgressBar(pb, i)
  
  data = data.frame(sample_name = colnames(pctParent),
                    # pctParent = as.numeric(pctParent[subset_,])/100,# for beta regression
                    pctParent = as.numeric(pctParent[subset_,]), # for other modeling
                    weights = as.numeric(weights[subset_,])
  )
  
  data = merge(data, design, by = "sample_name")
  
  data_ = data %>% dplyr::filter((enrichment =="pre" & specificity == "none") |
                                   (enrichment =="enriched" & specificity == "antigen"), 
  )
  
  data_$studyGroup = "TC"
  data_$studyGroup[data_$patientType == "Down Syndrome"] = "DS"
  data_$studyGroup = factor(data_$studyGroup, levels = c("TC", "DS"))
  
  data_$compartment = ifelse(data_$specificity == "antigen", "antigen", "allBcells")
  data_$compartment = factor(data_$compartment, levels = c("allBcells", "antigen"))
  
  fit = glm(pctParent ~ studyGroup*timePoint*compartment, data = data_, weights = data_$weights)
  
  models[[subset_]] = fit
}
# close the progress bar
close(pb)

ds_vs_hc_by_tp <- contrast::contrast(fit, 
                                     list(studyGroup = "DS", timePoint = c("T1", "T2", "T3"), compartment = c("antigen", "allBcells")),
                                     list(studyGroup = "TC", timePoint = c("T1", "T2", "T3"), compartment = c("antigen", "allBcells"))
)

print(ds_vs_hc_by_tp, X = T)
ds_vs_hc_by_tp$foldChange


# Get t-value
t_value = ds_vs_hc_by_tp$testStat

# Compute degrees of freedom
df = df.residual(ds_vs_hc_by_tp)

# Compute two-tailed p-value
p_value <- 2 * pt(abs(t_value), df = df, lower.tail = FALSE)
p_value

data_$predicted <- predict(fit, newdata = data_, type = "response")

FC = ds_vs_hc_by_tp$foldChange
pval = ds_vs_hc_by_tp$Pvalue

stats = c()
pb <- txtProgressBar(min = 0, max = nrow(pctParent), style = 3)
i = 0
for (subset_ in row.names(pctParent)) {
  i = i + 1
  setTxtProgressBar(pb, i)
  
  contrasts = contrast::contrast(models[[subset_]], 
                                 list(studyGroup = "DS", timePoint = c("T1", "T2", "T3"), compartment = c("antigen", "allBcells")),
                                 list(studyGroup = "TC", timePoint = c("T1", "T2", "T3"), compartment = c("antigen", "allBcells"))
  )
  FC = as.numeric(contrasts$foldChange)
  pval = contrasts$Pvalue
  
  contrasts_names = paste0(contrasts$compartment, "_", contrasts$timePoint, "_DS_vs_TC")
  
  stats_ = data.frame(subset = subset_,
                      contrast = contrasts_names,
                      FC = FC,
                      pValue = pval
                     )
  
  stats = rbind(stats, stats_)
}
# close the progress bar
close(pb)


# for each unique contrast run multiple test correction on the p-values
for (contrast_ in unique(stats$contrast)) {
  stats_ = dplyr::filter(stats, contrast == contrast_)
  pvals = stats_$pValue
  pvals_corrected = p.adjust(pvals, method = "BH")
  stats$fdr[stats$contrast == contrast_] = pvals_corrected
}



ggplot(dplyr::filter(data_, weights>0), aes(x = studyGroup, y = pctParent)) + 
  theme_bw() +
  geom_boxplot(aes(fill = studyGroup), color = "black", outlier.shape = NA) +
  # geom_jitter(aes(fill = studyGroup, size = ageAtDraw), shape = 21, color = "black", size = 1, stroke = 0.5, position=position_jitterdodge(dodge.width = 0.9)) + 
  geom_jitter(aes(fill = studyGroup, size = weights), shape = 21, color = "black", stroke = 0.5, position=position_jitterdodge(dodge.width = 1)) + 
  geom_point(aes(y = predicted), fill = "darkred", size = 3, shape = 21) +
  scale_fill_manual(values = c("#56B4E9", "#E69F00")) +
  scale_color_manual(values = c("#56B4E9", "#E69F00")) + 
  facet_grid(compartment~timePoint) +
  labs(x = "Study group", y = "Percent parent", title = "FCRL5+/IgD+/CD11c+ across both compartments", size = "log10(weights)") +
  theme(legend.position = "right")
