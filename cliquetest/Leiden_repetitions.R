rm(list = ls())
gc()



library(dplyr)
source("../functions/functions.R")
source("../functions/functions_stats.R")
source("../functions/functions_cliques.R")
source("../functions/functions_netsplit.R")

load("../Medellin_Data_readonly/medellin.rda")
load("../Medellin_Data_readonly/hs_network.rda")

select = dplyr::select

set.seed(2024)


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



# 1. cluster the network
## first split to components, then cluster

conncomp = components(G)
# > conncomp$csize
# [1] 21756   937    76   105   186    67   108   108    68    71   205   152   139    10    30    10    14     5

Gsub = subgraph(G, names(which(conncomp$membership == 1)))


library(doParallel)
library(foreach)

nCores = as.numeric(Sys.getenv("SLURM_JOB_CPUS_PER_NODE"))
if (is.na(nCores)) {nCores = 1}
cl = makeCluster(nCores)
print(sprintf("%d slots were allocated", nCores))
registerDoParallel(cl)
NUM_REPETITIONS = 5000


LEIDEN_PARAS_ALL = expand.grid(RES = c(1e-2, 1e-3, 1e-4), 
                               BETA = c(1e-1, 1e-2, 1e-3),
                               NUMITER = c(100, 200))
LEIDEN_PARAS_ALL[, "mean_size"] = 0
LEIDEN_PARAS_ALL[, "num_rep"] = 0


for (ipara in 1:nrow(LEIDEN_PARAS_ALL)) {
  LEIDEN_RES_PARA = LEIDEN_PARAS_ALL[ipara, "RES"]
  LEIDEN_BETA = LEIDEN_PARAS_ALL[ipara, "BETA"]
  LEIDEN_NITER = LEIDEN_PARAS_ALL[ipara, "NUMITER"]
  
  nb_cls = foreach(isimu = 1:NUM_REPETITIONS, 
                   .packages = c("igraph"),
                   .errorhandling = "remove",
                   .combine = "c",
                   .inorder = FALSE) %dopar% 
    {
      leiden_cls = cluster_leiden(graph = Gsub,
                                  objective_function = "CPM",
                                  resolution_parameter = LEIDEN_RES_PARA, # this can affect
                                  beta = LEIDEN_BETA, # this can affect
                                  n_iterations = LEIDEN_NITER) # num of iterations
      nb_clusters = leiden_cls$nb_clusters + length(conncomp$csize) - 1
      nb_clusters
    }
  
  LEIDEN_PARAS_ALL[ipara, "mean_size"] = mean(nb_cls, na.rm = TRUE)
  LEIDEN_PARAS_ALL[ipara, "num_rep"] = sum(!is.na(nb_cls))
  
  cat(format(Sys.time(), "%b %d %X"), "ipara =", ipara, "done", '... \n')
}



filedir = "powersim"
if (!dir.exists(filedir)) {dir.create(filedir)}

save(list = c("LEIDEN_PARAS_ALL"),
     file = paste0(
       "powersim/",
       "Leiden_repetitions",
       ".RData"
     ))



################################################################################
rm(list=ls())
gc()
load(paste0(
  "powersim/",
  "Leiden_repetitions",
  ".RData"
))


#### num of communities vs (resolution, beta) --- Table A4
print(LEIDEN_PARAS_ALL %>% filter(NUMITER == 200))
#   RES  BETA NUMITER mean_size num_rep
# 1 1e-02 0.100     200 1840.9994    5000
# 2 1e-03 0.100     200  107.5032    5000
# 3 1e-04 0.100     200   54.7720    5000
# 4 1e-02 0.010     200 1826.9222    5000
# 5 1e-03 0.010     200  107.0208    5000
# 6 1e-04 0.010     200   54.7896    5000
# 7 1e-02 0.001     200 1824.3216    5000
# 8 1e-03 0.001     200  105.4694    5000
# 9 1e-04 0.001     200   54.6996    5000

LEIDEN_PARAS_ALL %>% arrange(BETA, RES, NUMITER)


