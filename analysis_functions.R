runModel = function(pctParent, weights, design, family = "gaussian") {
  models = list()
  
  # Message
  message("Running linear model using ", family, " response for ", nrow(pctParent), " subsets")
  
  pb <- txtProgressBar(min = 0, max = nrow(pctParent), style = 3)
  i = 0
  
  zeroCounts = c()
  
  for (subset_ in row.names(pctParent)) {
    # update the progress bar
    i = i + 1
    setTxtProgressBar(pb, i)
    
    data = data.frame(sampleName = colnames(pctParent),
                      pctParent = as.numeric(pctParent[subset_,]),
                      weights = as.numeric(weights[subset_,])
    )
    
    
    
    if (sum(data$pctParent) == 0) {
      zeroCounts = c(zeroCounts, subset_)
      next
    }
    
    data = merge(data, design, by.x = "sampleName", by.y = "sampleNameRoot")
    
    if (family == "gaussian") {
      data$weights[data$weights == 0] = 1e-10
      fit = glm(pctParent ~ compartment*timePoint*studyGroup*sex*ageAtDraw, data = data, weights = data$weights)
    } else if (family == "binomial") {
      
      # have to think about the weights - with a binomial model, they have to be integers (correspond to the "number of trials")
      data$weights = round(data$weights)
      data$weights = as.integer(data$weights)
      
      data$pctParent = data$pctParent/100
      fit = glm(pctParent ~ compartment*timePoint*studyGroup*sex*ageAtDraw, data = data, weights = data$weights, family = binomial(link = "logit"))
    }
    
    models[[subset_]] = fit

  }
  # close the progress bar
  close(pb)
  
  return(models)
}
