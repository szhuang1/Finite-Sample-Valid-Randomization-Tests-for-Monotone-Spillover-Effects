#' Stouffer combination by simply using the design to calculate # units to each exposures.

rm(list = ls())
gc()


library(dplyr)
source("../functions/functions.R")
source("../functions/functions_stats.R")

load("../Medellin_Data_readonly/medellin.rda")
load("../Medellin_Data_readonly/hs_network.rda")

medellin$crimeindex = (medellin$hmotos +  medellin$hcarros)*0.221 + medellin$homicidio*0.550 + medellin$lesiones*0.112 + medellin$hpersonas*0.116
medellin$crimeindex_14 = (medellin$hmotos_14 +  medellin$hcarros_14)*0.221 + medellin$homicidio_14*0.550 + medellin$lesiones_14*0.112 + medellin$hpersonas_14*0.116

medellin_hs = medellin %>% filter(hs == 1) %>% select(objectid, pTreat)

# spill radius = 225
hs_network = hs_network[hs_network$near_dist <= 225, ]

library(igraph)

G = graph_from_data_frame(hs_network[, 1:2], directed = F)
G = simplify(G, remove.multiple = T, remove.loops = F)
A = get.adjacency(G)
A2nd = A %*% A

exp_contrasts_lists = list(
  H1 = list(f1 = 0, f2 = 1),
  H2 = list(f1 = 1, f2 = 2),
  H3 = list(f1 = 2, f2 = 3:40)
)

# sample from the design to calculate expected number of units exposing to each of the hypothesis
NsampZ = 1e4
num_units_all = c()

set.seed(2025)
pb = txtProgressBar(min=0, max=NsampZ, style = 3)
for (i_Z in 1:NsampZ) {
  treatID_rand = medellin_hs[rbinom(nrow(medellin_hs), 1, medellin_hs$pTreat) == 1, "objectid"]
  W = get_exposure(treatID_rand, return_idx = T)
  W_exposures = W %>% filter(Tr == FALSE) %>% pull(total)

  num_units = c()
  for (i_H in 1:length(exp_contrasts_lists)) {
    H0k_exps = as.numeric(unlist(exp_contrasts_lists[[i_H]]))
    num_units[i_H] = sum(W_exposures %in% H0k_exps)
  }

  num_units_all = rbind(num_units_all, num_units)
  setTxtProgressBar(pb, i_Z)
}

save(num_units_all, file = "Expected_num_units_exposures.RData")

