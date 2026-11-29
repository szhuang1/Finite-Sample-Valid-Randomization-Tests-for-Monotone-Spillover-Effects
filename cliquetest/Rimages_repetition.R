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

args = commandArgs(trailingOnly = TRUE) # random seed
repetition_id = as.numeric(args)
cat("Current repetition:", repetition_id, "\n")

LEIDEN_PARAS_ALL = expand.grid(RES = c(1e-3, 1e-4), BETA = c(1e-1, 1e-2, 1e-3)) 


NUNIF_BERN = TRUE # if True, then assume non-uniform BRE, otherwise use realZ
LEIDEN_RES_PARA = LEIDEN_PARAS_ALL[repetition_id %% nrow(LEIDEN_PARAS_ALL) + 1, "RES"]
LEIDEN_BETA = LEIDEN_PARAS_ALL[repetition_id %% nrow(LEIDEN_PARAS_ALL) + 1, "BETA"]
PARALLEL_ASSIGN = TRUE # if True, then NE density calc for clusters will be in a parallel fashion


cat("---------------------------------------------------------------- \n")

set.seed(2024 + repetition_id)


if (NUNIF_BERN) {
  ptreat_vec = medellin %>% filter(hs == 1) %>% select(objectid, pTreat)
} else {
  load("../Medellin_Data_readonly/simul.rda")
}

Nrand_NEdensity = 500 # number of Zs sampled to calculate NEdensities
Nrand_clique = 10000 # number of randomizations (apart from observed Z) for clique algorithm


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


conncomp = components(G)
# > conncomp$csize
# [1] 21756   937    76   105   186    67   108   108    68    71   205   152   139    10    30    10    14     5

Gsub = subgraph(G, names(which(conncomp$membership == 1)))
leiden_cls = cluster_leiden(graph = Gsub,
                            objective_function = "CPM",
                            resolution_parameter = LEIDEN_RES_PARA, # this can affect
                            beta = LEIDEN_BETA, # this can affect
                            n_iterations = 200) # 200 already saturates


stopifnot(all(leiden_cls$names == names(V(Gsub))))

aggre_cluster = list(
  nb_clusters = leiden_cls$nb_clusters + length(conncomp$csize) - 1,
  names = c(leiden_cls$names, names(which(conncomp$membership != 1))),
  membership = c(leiden_cls$membership,
                 as.numeric(conncomp$membership[conncomp$membership != 1] + leiden_cls$nb_clusters - 1))
)

stopifnot(all(sort(as.numeric(aggre_cluster$names)) == sort(as.numeric(names(V(G))))))

# visualize_cluster(aggre_cluster)

# sample a small subset of treatments (realZ or iidBernoulli) to estimate NEdensities
treat_lst_sampled = vector("list", Nrand_NEdensity)
if (NUNIF_BERN) {
  for (ii in 1:Nrand_NEdensity) {
    treat_lst_sampled[[ii]] = ptreat_vec[rbinom(nrow(ptreat_vec), 1, ptreat_vec$pTreat) == 1, "objectid"]
  }
} else {
  for (ii in 1:Nrand_NEdensity) {
    treat_lst_sampled[[ii]] = get_treated_randID(sample(1:10000, 1))
  }
}

# can parallel here
if (PARALLEL_ASSIGN) {
  library(doParallel)
  library(foreach)
  nCores = as.numeric(Sys.getenv("SLURM_JOB_CPUS_PER_NODE"))
  if (is.na(nCores)) {nCores = 1}
  cl = makeCluster(nCores)
  print(sprintf("%d slots were allocated", nCores))
  registerDoParallel(cl)
}


unit_assignedH_out = assign_cls_H(cls_out = aggre_cluster, 
                                  exp_contrasts_lists = exp_contrasts_lists, 
                                  treat_lst = treat_lst_sampled, 
                                  parallel_calc = PARALLEL_ASSIGN,
                                  assign_method = "max_min_sumdensity") 

unit_assignedH = unit_assignedH_out$unit_assign_df 
NEdensities_summary = unit_assignedH_out$NEdensities_summary

netsplit_H = unit_assignedH %>% left_join(medellin %>% select(objectid, cx, cy), by = "objectid")
# visualize_Hsplit(netsplit_H)


# 2. construct NE graph for each sub-network
## 2.1 Build treatments
Z_all = list()
Z_all[[1]] = medellin %>% filter(Tr == 1) %>% pull(objectid) # the first is ALWAYS Zobs: Zobs_id = 1
for (i_rand in 1:Nrand_clique) {
  if (NUNIF_BERN) {
    treatID_sampled = ptreat_vec[rbinom(nrow(ptreat_vec), 1, ptreat_vec$pTreat) == 1, "objectid"]
  } else {
    treatID_sampled = get_treated_randID(sample(1:10000, 1))
  }
  Z_all[[i_rand + 1]] = treatID_sampled
}

## 2.2 Build NE graph
NEgraph_sub_all = c()
for (iH in 1:length(exp_contrasts_lists)) {
  
  cat("Construct NE graph for H0", iH, "\n")
  
  subnet = unit_assignedH %>% filter(unit_Hassign == iH) %>% pull(objectid)
  NEgraph_sub = NEgraph_construct(subnet, exp_contrasts_lists[[iH]], Z_all)
  
  NEgraph_sub_all[[iH]] = NEgraph_sub
}

# 3. NE decomposition
## 3.1 decompositions given a set of parameters
iMBEA_params = expand.grid("minr" = c(1,2,5), "minc" = c(50, 100, 150), "P_init" = c("basic", "shuffle"))
iMBEA_params = split(iMBEA_params, seq(nrow(iMBEA_params)))

decomp_budget_all = c()
for (iH in 1:3) {
  
  cat("Decompose NE graph for H0", iH, "\n")

  NEgraph_sub = NEgraph_sub_all[[iH]]
  decomp_budget = clique_decompose_iMBEA_timebudget(NEgraph_sub, Zobs_id = 1, iMBEA_params, maxtime_each = 900, stop_at_Zobs = F)
  
  decomp_budget_all[[iH]] = decomp_budget
}

## 3.2 select the best decomposition
clique_criterion = "prod"

decomps_all = list()
for (iH in 1:3) {

  decomp_budget = decomp_budget_all[[iH]]
  qualities = sapply(decomp_budget, 
                     function (cout) {
                       colMeans(clique_decom_quality(cout))
                     })
  
  if (clique_criterion == "prop") {
    best_decomp_id = which.max(qualities["num.a.uniq/num.a", ])
  } else if (clique_criterion == "prod") {
    best_decomp_id = which.max(qualities["num.f*num.a.uniq", ])
  } else if (clique_criterion == "thresprod") {
    best_decomp_id = which.max(qualities["thresprod", ])
  } else {
    stop("clique_criterion not specified")
  }
  cat("iH:", iH, "||",
      "decomp criterion:", clique_criterion, "||", 
      "best decompid:", best_decomp_id, "||",
      "\n")
  
  decomps_all[[iH]] = decomp_budget[[best_decomp_id]]
}


rm(list=c("NEgraph_sub_all", "NEgraph_sub"))
gc()


if (repetition_id < nrow(LEIDEN_PARAS_ALL)) { # save one copy for each set of para only
  
  filedir = "repetitions_imgtemp"
  if (!dir.exists(filedir)) {dir.create(filedir)}
  
  save(
    list = ls(),
    file = paste0("repetitions_imgtemp/image", repetition_id, ".RData")
  )
}

# 4. conduct test


outcome_type_lst = c("raw", "delta", "base")
tstat_type_lst = c("DiM", "rs5", "rs10", "rs20")
outcome_lst = c("homicidio", "lesiones", "hpersonas", "hcarros", "hmotos", "crimeindex")


all_test_paras = expand.grid(outcome_type = outcome_type_lst, 
                             tstat_type = tstat_type_lst, 
                             outcome = outcome_lst, stringsAsFactors = F)
test_summ = c()

for (i_test in 1:nrow(all_test_paras)) {
  
  test_paras = all_test_paras[i_test, ]
  outcome_type = test_paras$outcome_type
  tstat_type = test_paras$tstat_type
  outcome = test_paras$outcome
  baseline = paste(outcome, "_14", sep = "")
  
  pval_lists = c()
  focal_units = list()
  focal_assigns = list()
  
  for (iH in 1:length(exp_contrasts_lists)) {
    
    exp_contrasts = exp_contrasts_lists[[iH]]
    subnet = unit_assignedH %>% filter(unit_Hassign == iH) %>% pull(objectid)
    
    subclique = decomps_all[[iH]]
    subclique = find_clique(subclique, 1)
    Zobs_id_cliqueidx = which(1 == colnames(subclique))
    
    Ysub = medellin[match(subnet, medellin$objectid), c("objectid", outcome, baseline)] # first match to subnet
    Ysub = Ysub[as.numeric(rownames(subclique)), ] # then select focal units
    focal_units[[iH]] = Ysub[, "objectid"]
    focal_assigns[[iH]] = as.numeric(colnames(subclique))
    
    # reorder subclique so that Zobs is at the first column
    all_exps = subclique
    all_exps[, c(1, Zobs_id_cliqueidx)] = all_exps[, c(Zobs_id_cliqueidx, 1)]
    all_exps = (all_exps == 1) * 1 # binarize to 0/1
    
    if (outcome_type == "raw") {
      Yin = Ysub[, outcome]
    } else if (outcome_type == "delta") {
      Yin = Ysub[, outcome] - Ysub[, baseline]
    } else if (outcome_type == "base") {
      Yin = Ysub[, baseline]
    } else {stop("wrong outcome_type")}
    
    if (tstat_type == "DiM") {
      testout = rtest(Yin, all_exps, DiM)
    } else if (grepl("rs", tstat_type)) {
      testout = rtest_stephensum(Yin, all_exps, s=as.numeric(strsplit(tstat_type, "rs")[[1]][2]))
    } else {stop("wrong tstat_type")}
    
    pval_lists = c(pval_lists, testout$pval)
  }
  
  
  test_summ[[i_test]] = test_agg(pval_lists)
}


filedir = "repetitions_img"
if (!dir.exists(filedir)) {dir.create(filedir, recursive = TRUE)}

save(list = c("test_summ", "focal_units", "focal_assigns", "unit_assignedH_out"),
     file = glue::glue("repetitions_img/repid{repetition_id}_Bern{NUNIF_BERN}.RData"))



# 5. visualization --- Figure A5, A6 and A7
library(ggplot2)
library(patchwork)


visualize_netsplit_ggplot = function (cur_file, save_file, saveTRUE = TRUE) {
  
  if (!file.exists(cur_file)) {next}
  load(cur_file)
  select = dplyr::select
  
  cls_out = aggre_cluster
  
  num_cls = cls_out$nb_clusters
  colplate = hcl.colors(num_cls, palette = "Temps")
  cat("number of clusters =", num_cls, "\n")
  node_ls = as.numeric(cls_out$names)
  
  ### 
  medsub_all = c()
  
  for (icls_ in 1:num_cls) {
    objid_cls = node_ls[cls_out$membership == icls_]
    cxcy_cls = medellin %>% filter(objectid %in% objid_cls) %>% select(cx, cy)
    cxcy_cls = cxcy_cls %>% mutate(icls = paste0("cls", as.character(icls_)), shape = 20, size = 0.7, rank = icls_)
    medsub_all = rbind(medsub_all, cxcy_cls)
  }
  
  medellin_all = medellin %>% mutate(icls = "street", shape = 20, size = 0.5, rank = 0) %>% select(cx, cy, icls, shape, size, rank)
  treated_hs = medellin %>% filter(hs == 1, Tr == 1) %>% select(cx, cy) %>% mutate(icls = "treated hs", shape = 20, size = 0.6, rank = num_cls+1)
  control_hs = medellin %>% filter(hs == 1, Tr == 0) %>% select(cx, cy) %>% mutate(icls = "controlled hs", shape = 20, size = 0.6, rank = num_cls+2)
  
  medsub_all = rbind(medellin_all, treated_hs, control_hs, medsub_all)
  medsub_all$shape = as.character(medsub_all$shape)
  medsub_all$size = as.character(medsub_all$size)
  
  Med_map = ggplot() +
    geom_point(data = medsub_all %>% arrange(rank), aes(x = cx, y = cy, color = icls, shape = shape, size = size)) +
    theme_bw() +
    labs(title = glue::glue("Splitting of Medellín, num cls = {num_cls}"), x = "", y = "") +
    scale_shape_manual(values = c("2" = 2, "20" = 20)) +
    scale_size_manual(values = c("0.5" = 0.5, "0.6" = 0.6, "0.7" = 0.7)) +
    scale_color_manual(name = "", guide = "legend",
                       values = setNames(
                         c("black", "dark blue", "dark blue",
                           hcl.colors(num_cls+1, palette = "Temps")[1:num_cls]),
                         c("street", "treated hs", "controlled hs", paste0("cls", as.character(1:num_cls)))
                       )) +
    theme(plot.title = element_text(hjust = 0.5, size = 16),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.ticks = element_blank(),
          axis.text = element_blank(),
          legend.position = "none",
          legend.text = element_text(size = 12)) +
    guides(color = guide_legend(override.aes = list(size = 2)), size = "none", shape = "none")
  
  if (saveTRUE) {
    ggsave(save_file, 
           plot = Med_map, width = 6, height = 6) # 6 x 6 or 8 x 8 
  }
  
}

visualize_Hsplit_ggplot = function (cur_file, save_file, saveTRUE = TRUE) {
  
  if (!file.exists(cur_file)) {next}
  load(cur_file)
  
  unit_Hypo = unit_assignedH_out$unit_assign_df
  
  medsub_all = c()
  for (i_net in 1:length(exp_contrasts_lists)) {
    subnetids = unit_Hypo %>% filter(unit_Hassign == i_net) %>% pull(objectid)
    medsub = medellin[medellin$objectid %in% subnetids, c("cx", "cy")]
    medsub = medsub %>% mutate(inet = paste0("H0", i_net), shape = 20, size = 0.7, rank = i_net)
    medsub_all = rbind(medsub_all, medsub)
  }
  
  medellin_all = medellin %>% mutate(inet = "street", shape = 20, size = 0.5, rank = 0) %>% select(cx, cy, inet, shape, size, rank)
  treated_hs = medellin %>% filter(hs == 1, Tr == 1) %>% select(cx, cy) %>% mutate(inet = "treated hs", shape = 20, size = 0.6, rank = length(exp_contrasts_lists)+1)
  control_hs = medellin %>% filter(hs == 1, Tr == 0) %>% select(cx, cy) %>% mutate(inet = "controlled hs", shape = 20, size = 0.6, rank = length(exp_contrasts_lists)+2)
  
  medsub_all = rbind(medellin_all, treated_hs, control_hs, medsub_all)
  medsub_all$shape = as.character(medsub_all$shape)
  medsub_all$size = as.character(medsub_all$size)
  
  Med_map = ggplot() +
    geom_point(data = medsub_all %>% arrange(rank), aes(x = cx, y = cy, color = inet, shape = shape, size = size)) +
    theme_bw() +
    labs(title = "Splitting of Medellín", x = "", y = "") +
    scale_shape_manual(values = c("2" = 2, "20" = 20)) +
    scale_size_manual(values = c("0.5" = 0.5, "0.6" = 0.6, "0.7" = 0.7)) +
    scale_color_manual(name = "", guide = "legend",
                       values = setNames(
                         c("black", "red", "green",
                           hcl.colors(length(exp_contrasts_lists)+1, palette = "Dynamic")[1:length(exp_contrasts_lists)]),
                         c("street", "treated hs", "controlled hs", paste0("H0", as.character(1:length(exp_contrasts_lists))))
                       )) +
    theme(plot.title = element_text(hjust = 0.5, size = 16),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.ticks = element_blank(),
          axis.text = element_blank(),
          legend.position = c(0.1, 0.9),
          legend.text = element_text(size = 12)) +
    guides(color = guide_legend(override.aes = list(size = 2)), size = "none", shape = "none")
  
  if (saveTRUE) {
    ggsave(save_file, 
           plot = Med_map, width = 6, height = 6) # 6 x 6 or 8 x 8 
  }
  
}


visualize_focals_ggplot = function (cur_file, save_file, plot_hs = FALSE, saveTRUE = TRUE) {
  
  # cur_file = glue::glue("{img_file}/repid{repid}_Bern{NUNIF_BERN}.RData")
  if (!file.exists(cur_file)) {next}
  load(cur_file)
  
  medsub_all = c()
  for (i_net in 1:length(exp_contrasts_lists)) {
    medsub = medellin[medellin$objectid %in% focal_units[[i_net]], c("cx", "cy")]
    medsub = medsub %>% mutate(inet = paste0("focal u H0", i_net), shape = 2, size = 0.7, rank = i_net)
    medsub_all = rbind(medsub_all, medsub)
  }
  
  medellin_all = medellin %>% mutate(inet = "street", shape = 20, size = 0.5, rank = 0) %>% select(cx, cy, inet, shape, size, rank)
  treated_hs = medellin %>% filter(hs == 1, Tr == 1) %>% select(cx, cy) %>% mutate(inet = "treated hs", shape = 20, size = 0.6, rank = length(exp_contrasts_lists)+1)
  control_hs = medellin %>% filter(hs == 1, Tr == 0) %>% select(cx, cy) %>% mutate(inet = "controlled hs", shape = 20, size = 0.6, rank = length(exp_contrasts_lists)+2)
  
  if (plot_hs) {
    medsub_all = rbind(medellin_all, treated_hs, control_hs, medsub_all)
  } else {
    medsub_all = rbind(medellin_all, medsub_all)
  }
  
  medsub_all$shape = as.character(medsub_all$shape)
  medsub_all$size = as.character(medsub_all$size)
  
  if (plot_hs) {
    scale_color_manual_values = setNames(
      c("black", "red", "green",
        hcl.colors(length(exp_contrasts_lists)+1, palette = "Dynamic")[1:length(exp_contrasts_lists)]),
      c("street", "treated hs", "controlled hs", paste0("focal u H0", as.character(1:length(exp_contrasts_lists))))
    )
  } else {
    scale_color_manual_values = setNames(
      c("black",
        hcl.colors(length(exp_contrasts_lists)+1, palette = "Dynamic")[1:length(exp_contrasts_lists)]),
      c("street", paste0("focal u H0", as.character(1:length(exp_contrasts_lists))))
    )
  }
  
  Med_map = ggplot() +
    geom_point(data = medsub_all %>% arrange(rank), aes(x = cx, y = cy, color = inet, shape = shape, size = size)) +
    theme_bw() +
    labs(title = "Splitting of Medellín", x = "", y = "") +
    scale_shape_manual(values = c("2" = 2, "20" = 20)) +
    scale_size_manual(values = c("0.5" = 0.5, "0.6" = 0.6, "0.7" = 0.7)) +
    scale_color_manual(name = "", guide = "legend",
                       values = scale_color_manual_values) +
    theme(plot.title = element_text(hjust = 0.5, size = 16),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.ticks = element_blank(),
          axis.text = element_blank(),
          legend.position = c(0.1, 0.9),
          legend.text = element_text(size = 12)) +
    guides(color = guide_legend(override.aes = list(size = 2)), size = "none", shape = "none")
  
  if (saveTRUE) {
    ggsave(save_file, 
           plot = Med_map, width = 6, height = 6) # 6 x 6 or 8 x 8 
  }
  
}


SAVE_FORMAT = "png" # png, pdf

filedir = "split_focal_plots"
if (!dir.exists(filedir)) {dir.create(filedir, recursive = TRUE)}


#### Figure A5
repid = 0
visualize_netsplit_ggplot(glue::glue("repetitions_imgtemp/image{repid}.RData"),
                          glue::glue("split_focal_plots/netsplit_Leiden{repid}.{SAVE_FORMAT}"))
cur_file = glue::glue("repetitions_img/repid{repid}_Bern{NUNIF_BERN}.RData")
visualize_Hsplit_ggplot(cur_file, glue::glue("split_focal_plots/Hsplit_Leiden{repid}.{SAVE_FORMAT}"))
visualize_focals_ggplot(cur_file, glue::glue("split_focal_plots/focal_Leiden{repid}.{SAVE_FORMAT}"))


#### Figure A6
repid = 1
visualize_netsplit_ggplot(glue::glue("repetitions_imgtemp/image{repid}.RData"),
                          glue::glue("split_focal_plots/netsplit_Leiden{repid}.{SAVE_FORMAT}"))
cur_file = glue::glue("repetitions_img/repid{repid}_Bern{NUNIF_BERN}.RData")
visualize_Hsplit_ggplot(cur_file, glue::glue("split_focal_plots/Hsplit_Leiden{repid}.{SAVE_FORMAT}"))
visualize_focals_ggplot(cur_file, glue::glue("split_focal_plots/focal_Leiden{repid}.{SAVE_FORMAT}"))


#### Figure A7
cur_file = glue::glue("repetitions_img/repid_Bern{NUNIF_BERN}_10krands_prevsplit.RData")
visualize_Hsplit_ggplot(cur_file, glue::glue("split_focal_plots/Hsplit_prev_10krands.{SAVE_FORMAT}"))
visualize_focals_ggplot(cur_file, glue::glue("split_focal_plots/focal_prev_10krands.{SAVE_FORMAT}"))



