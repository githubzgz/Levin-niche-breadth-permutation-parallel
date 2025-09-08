#The permutation procedure in the spec.gen() function of EcolUtils package is time-consuming.
#This script provides an parallel alternative.

library(EcolUtils)
library(future.apply)
plan(multisession)

niche_width_analysis_parallel <- function(comm.tab, niche.width.method = "levins", 
                                          perm.method = "quasiswap", 
                                          n = 1000, probs = c(0.025, 0.975)) {
  
  occurrence <- function(x) {
    apply(ceiling(x / max(x)), 2, sum)
  }
  
  # True community data
  if (niche.width.method == "occurrence") {
    levin.index.real <- occurrence(comm.tab)
  } else {
    levin.index.real <- as.numeric(niche.width(comm.tab, method = niche.width.method))
  }
  names(levin.index.real) <- colnames(comm.tab)
  
  # Permutation and Levin's index calculation in parallel
  levin.index.simul <- future_lapply(1:n, function(i) {
    perm <- permatswap(comm.tab, perm.method, times = 1)$perm[[1]]
    if (niche.width.method == "occurrence") {
      occurrence(perm)
    } else {
      as.numeric(niche.width(perm, method = niche.width.method))
    }
  })
  
  levin.index.simul <- do.call(rbind, levin.index.simul)
  colnames(levin.index.simul) <- colnames(comm.tab)
  
  # Calculating the mean value and confidence interval
  media <- colMeans(levin.index.simul)
  ci <- apply(levin.index.simul, 2, quantile, probs = probs)
  
  # Construction of data.frame storing results
  resultats <- data.frame(
    observed = levin.index.real,
    mean.simulated = media,
    lowCI = ci[1, ],
    uppCI = ci[2, ],
    sign = NA
  )
  
  # Classify taxa into generalist or specialist
  resultats$sign <- ifelse(
    resultats$observed > resultats$uppCI, "GENERALIST",
    ifelse(
      resultats$observed < resultats$lowCI, "SPECIALIST",
      "NON SIGNIFICANT"
    )
  )
  
  resultats$sign <- as.factor(resultats$sign)
  resultats
}
