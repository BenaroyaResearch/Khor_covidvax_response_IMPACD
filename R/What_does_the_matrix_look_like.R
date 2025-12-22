# 1) What do the matrix columns look like?
head(colnames(nonPB_Bcells$pctParent), 20)

# 2) What columns exist in the design?
names(nonPB_Bcells$design)

# 3) Show a few values for the candidate join field(s):
nonPB_Bcells$design %>% 
  dplyr::select(sampleName, dplyr::any_of(c("ALId","fcsName","fcsFiles","conditionLong","timePoint","patientType"))) %>%
  head(12)

# 4) If 'conditionLong' exists: what are its distinct values?
nonPB_Bcells$design %>% dplyr::distinct(conditionLong) %>% print(n=Inf)
