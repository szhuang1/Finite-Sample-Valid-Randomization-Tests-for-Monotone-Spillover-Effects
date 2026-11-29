rm(list = ls())
gc()

#################################### NOTE ######################################
####    `SEED_NUM` affects the randomness in the random focal algo
####    `HYPO_NUM` set to be 3 gives Figure 8, and 5 gives Figure A13
SEED_NUM = 2024 # 2024 or 2025
HYPO_NUM = 3 # 3 or 5
################################################################################

PLOTSAVE_TYPE = 'png'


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


set.seed(SEED_NUM)
num_rands = 5000

if (HYPO_NUM == 3) {
  minsize_ls = c(100, 100, Inf) # all eligible focal units for H1 will be realized, so smaller minsize
  exp_contrasts_lists = list(
    H1 = list(f1 = 0, f2 = 1),
    H2 = list(f1 = 1, f2 = 2),
    H3 = list(f1 = 2, f2 = 3:40)
  )
}

if (HYPO_NUM == 5) {
  minsize_ls = c(60, 80, 100, 120, Inf) # all eligible focal units for H1 will be realized, so smaller minsize
  exp_contrasts_lists = list(
    H1 = list(f1 = 0, f2 = 1),
    H2 = list(f1 = 1, f2 = 2),
    H3 = list(f1 = 2, f2 = 3),
    H4 = list(f1 = 3, f2 = 4),
    H5 = list(f1 = 4, f2 = 5:40)
  )
}


############################## eligible focal units
# realized treatment
W = get_exposure(medellin[medellin$Tr == 1, "objectid"], return_idx = T)


eli_f_units_lists = c()
eli_f_hs_lists = c()

for (i_Hypo in 1:length(exp_contrasts_lists)) {
  
  exp_contrasts = exp_contrasts_lists[[i_Hypo]]
  
  # cond_treated: conditional on previous treatment, every hs treated
  cond_treated = setdiff(medellin[medellin$hs == 1, "objectid"], 
                         W %>% filter(hs == 1, objectid %in% unlist(eli_f_hs_lists), Tr == FALSE) %>% pull(objectid))
  W_cond = get_exposure(cond_treated, return_idx = T) %>% mutate(total_alltreat = total) %>% select(objectid, hs, total_alltreat)
  
  # cond_treated: conditional on previous treatment, every hs untreated
  cond_untreated = W %>% filter(hs == 1, objectid %in% unlist(eli_f_hs_lists), Tr == TRUE) %>% pull(objectid)
  W_cond_un = get_exposure(cond_untreated, return_idx = T) %>% mutate(total_untreat = total) %>% select(objectid, total_untreat)
  
  W_cond = W_cond %>% left_join(W_cond_un, by = "objectid")
  # eligibility criteria: 
  #   1. non-hs
  #   2. # hs neighbors in exp_contrasts, conditional on previous Zobs
  #   3. has variability of exposures, conditional on previous Zobs
  
  W_cond = W_cond %>% mutate(in1_alltreat = total_alltreat %in% exp_contrasts$f1, 
                             in2_alltreat = total_alltreat %in% exp_contrasts$f2,
                             in1_untreat = total_untreat %in% exp_contrasts$f1,
                             in2_untreat = total_untreat %in% exp_contrasts$f2)
  
  eligible_focal_units = W_cond %>% 
    filter(hs == F, in2_alltreat) %>% ## criteria 1 & 2
    filter(in2_alltreat + in2_untreat < 2) %>% ## criteria 3
    pull(objectid) %>% as.character
  
  # filter out those not connected
  eligible_focal_units = eligible_focal_units[eligible_focal_units %in% rownames(A2nd)] 
  
  # filter out those used in previous hypotheses
  eligible_focal_units = eligible_focal_units[!(eligible_focal_units %in% unlist(eli_f_units_lists))]
  
  # filter out units whose neighboring hs are all in previous eli_f_hs_lists
  # they should be in additional fu, if share the same hs.
  hs_network_filter = hs_network %>%
    mutate(neihs_used = (near_objectid %in% unlist(eli_f_hs_lists))) %>%
    group_by(objectid) %>% 
    summarise(fil_out = all(neihs_used)) %>%
    filter(fil_out == TRUE)
  eligible_focal_units = eligible_focal_units[!(eligible_focal_units %in% hs_network_filter$objectid)]
  
  # construct the remaining sub-network
  A2nd_sub = (A2nd[eligible_focal_units, eligible_focal_units] > 0) * 1
  
  eli_f_units = focalu_greedy(A2nd_sub, minsize = minsize_ls[i_Hypo])
  eli_f_units_lists[[i_Hypo]] = eli_f_units
  
  # find focal units' neibh hs
  eli_f_hs_lists[[i_Hypo]] = hs_network %>% filter(objectid %in% eli_f_units) %>% pull(near_objectid)
}

### "add-back" after selections
#' when N(add_efu) not in one focal hs set, priority is to give larger i_Hypo, i.e., 3>2>1

add_eligible_fu = list() # data frame
add_eligible_fu_all = list() # vector
for (i_Hypo in rev(1:length(exp_contrasts_lists))) {
  
  exp_contrasts = exp_contrasts_lists[[i_Hypo]]
  eli_f_units = eli_f_units_lists[[i_Hypo]]
  
  # eligible focal units' neighboring hs
  eli_f_hs = hs_network %>% filter(objectid %in% eli_f_units) %>% select(objectid, near_objectid) %>%
    group_by(objectid) %>% summarise(neihs = list(sort(near_objectid))) %>% ungroup()
  
  eli_fu_add = hs_network %>% 
    filter(objectid %in% as.character(W[(W$hs == F), "objectid"])) %>%
    filter(!objectid %in% unlist(eli_f_units_lists)) %>% 
    filter(!objectid %in% unlist(add_eligible_fu_all)) %>%
    mutate(objectid_add = objectid) %>% select(objectid_add, near_objectid) %>% 
    group_by(objectid_add) %>% summarise(neihs = list(sort(near_objectid))) %>% ungroup()

  same_hs_fu = inner_join(eli_f_hs, eli_fu_add, by = "neihs")
  
  add_eligible_fu[[i_Hypo]] = same_hs_fu
  add_eligible_fu_all[[i_Hypo]] = same_hs_fu %>% pull(objectid_add)
}


overlaps = c(intersect(add_eligible_fu_all[[1]], add_eligible_fu_all[[2]]),
             intersect(add_eligible_fu_all[[2]], add_eligible_fu_all[[3]]),
             intersect(add_eligible_fu_all[[1]], add_eligible_fu_all[[3]]))
stopifnot(length(overlaps) == 0)


############################## randomization test

exp_rands_lists = c()
focal_units_active_lists = c()

for (i_Hypo in 1:length(exp_contrasts_lists)) {
  
  exp_contrasts = exp_contrasts_lists[[i_Hypo]]
  eli_f_units = eli_f_units_lists[[i_Hypo]]
  
  # 2. construct active focal units
  focal_units_active = intersect(
    as.character(W[(W$total %in% unlist(exp_contrasts)) & (W$Tr == F), "objectid"]),
    eli_f_units
  )
  
  ## add back the focal units
  add_fu_active = add_eligible_fu[[i_Hypo]] %>% filter(objectid %in% focal_units_active)
  focal_units_active_lists[[i_Hypo]] = c(focal_units_active, add_fu_active %>% pull(objectid_add))
  cat(paste0("# active focal units for H", i_Hypo), "is:", 
      paste(length(focal_units_active), length(add_fu_active %>% pull(objectid_add)), sep = " + "), 
      "=", length(focal_units_active_lists[[i_Hypo]]),
      "\n")
  
  # 3. sample randomizations. 
  # Now it's a "clustered" sampling: additional active FU always have same exposures to active FU
  ## 3.1 calculate sampling probabilities conditional on Zobs_{<k}
  cond_Zprob = medellin %>% select(objectid, pTreat)
  if (i_Hypo > 1) {
    cond_Zprob[cond_Zprob$objectid %in% unlist(eli_f_hs_lists[1:(i_Hypo-1)]), "pTreat"] = 
      W[W$objectid %in% unlist(eli_f_hs_lists[1:(i_Hypo-1)]), "Tr"] * 1
  } # orders of `cond_Zprob` and `W` are the same
  
  hs_network_withp = hs_network %>% left_join(cond_Zprob, by = c("near_objectid" = "objectid"))
  
  
  exposure_sample_prob = cal_expprob(hs_network_withp %>% filter(objectid %in% focal_units_active), 0:40)
  sample_prob = exposure_sample_prob %>% filter(exps %in% unlist(exp_contrasts))
  sample_prob = sample_prob %>% group_by(objectid) %>% mutate(probs = probs / sum(probs))
  
  ## 3.2 sample according to the probabilities
  exps_rand = gen_rand_focal(sample_prob, num_rands = num_rands)
  
  ## 3.3 add the clustered structure back
  exps_rand$all_rand = rbind(exps_rand$all_rand,
                             exps_rand$all_rand[match(add_fu_active$objectid, exps_rand$objid), ])
  
  exps_rand$objid = c(exps_rand$objid, add_fu_active$objectid_add)
  
  
  exp_rands_lists[[i_Hypo]] = exps_rand
}


# 4. conduct test

outcome = "crimeindex" # homicidio, lesiones, hpersonas, hcarros, hmotos, crimeindex
baseline = paste(outcome, "_14", sep = "") 
pval_lists = c()

par(mfrow = c(1, length(exp_contrasts_lists)))

for (i_Hypo in 1:length(exp_contrasts_lists)) {
  
  exp_contrasts = exp_contrasts_lists[[i_Hypo]]
  exps_rand = exp_rands_lists[[i_Hypo]]
  
  all_exps = exps_rand$all_rand
  all_exps = cbind(W[match(exps_rand$objid, W$objectid), "total"], all_exps) # bind with observed exp
  all_exps = apply(all_exps, 2, function (col) {col %in% exp_contrasts[[2]]}) * 1 # binarize to 0/1

  print(glue::glue("H0{i_Hypo}, numfu = {nrow(all_exps)}, avg(sd) = {round(mean(apply(all_exps, 1, sd)), 4)}, #(sd=0) = {sum(apply(all_exps, 1, sd) < 1e-5)}"))
  
  Ysub = medellin[match(exps_rand$objid, medellin$objectid), c("objectid", outcome, baseline)]
 
  # testout = rtest(Ysub[, outcome] - Ysub[, baseline], all_exps, DiM)
  # testout = rtest(Ysub[, outcome], all_exps, DiM)
  
  # testout = rtest(Ysub[, outcome] - Ysub[, baseline], all_exps, stephensum, s=20)
  # testout = rtest(Ysub[, outcome], all_exps, stephensum, s=5)
  # testout = rtest(Ysub[, baseline], all_exps, stephensum, s=5)
  # testout = rtest(Ysub[, baseline], all_exps, DiM)
  testout = rtest_stephensum(Ysub[, outcome], all_exps, s=5)
  
  # par(mfrow = c(1, 3))
  # hist(Ysub[, outcome], breaks = 30, main = "raw Y")
  # hist(Ysub[, outcome] - Ysub[, baseline], breaks = 30, main = "diff Y")
  hist(testout$trand, breaks = 30, main = paste0("raw Y, rs5, Hypo=", i_Hypo, ", pval=",round(testout$pval,4)), xlab = "T rand")
  abline(v = testout$tobs, col = "red")
 
  pval_lists = c(pval_lists, testout$pval) 
}


test_agg(pval_lists)


library(ggplot2)
library(patchwork)
library(glue)


# visualization
visualize_network_ggplot = function (save_dir) {
  
  medsub_all = c()
  for (i_net in 1:length(exp_contrasts_lists)) {
    medsub = medellin[medellin$objectid %in% focal_units_active_lists[[i_net]], c("cx", "cy")]
    medsub = medsub %>% mutate(inet = paste0("focal u H0", i_net), shape = 2, size = 1.4, rank = i_net)
    medsub_all = rbind(medsub_all, medsub)
  }
  
  medellin_all = medellin %>% mutate(inet = "street", shape = 20, size = 1.2, rank = 0) %>% select(cx, cy, inet, shape, size, rank)
  treated_hs = medellin %>% filter(hs == 1, Tr == 1) %>% select(cx, cy) %>% mutate(inet = "treated hs", shape = 20, size = 1.2, rank = length(exp_contrasts_lists)+1)
  control_hs = medellin %>% filter(hs == 1, Tr == 0) %>% select(cx, cy) %>% mutate(inet = "controlled hs", shape = 20, size = 1.2, rank = length(exp_contrasts_lists)+2)
  
  medsub_all = rbind(medellin_all, treated_hs, control_hs, medsub_all)
  medsub_all$shape = as.character(medsub_all$shape)
  medsub_all$size = as.character(medsub_all$size)
  
  Med_map = ggplot() + 
    geom_point(data = medsub_all %>% arrange(rank), aes(x = cx, y = cy, color = inet, shape = shape, size = size)) + 
    theme_bw() + 
    labs(title = "Splitting of Medellín", x = "", y = "") + 
    scale_shape_manual(values = c("2" = 2, "20" = 20)) + 
    scale_size_manual(values = c("1.2" = 1.2, "1.4" = 1.4, "0.7" = 0.7)) + 
    scale_color_manual(name = "", guide = "legend",
                       values = setNames(
                         c("black", "red", "green",
                           hcl.colors(length(exp_contrasts_lists)+1, palette = "Dynamic")[1:length(exp_contrasts_lists)]),
                         c("street", "treated hs", "controlled hs", paste0("focal u H0", as.character(1:length(exp_contrasts_lists))))
                       )) +
    theme(plot.title = element_text(hjust = 0.5, size = 32),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.ticks = element_blank(), 
          axis.text = element_blank(),
          legend.position = c(0.11, 0.85), 
          legend.text = element_text(size = 13),
          legend.background = element_rect(fill = NA, color = NA)) + 
    guides(color = guide_legend(override.aes = list(size = 2)), size = "none", shape = "none")
  
  ggsave(save_dir, plot = Med_map, width = 6, height = 6) # 6 x 6 or 8 x 8
  
}


visualize_network_ggplot(glue::glue("randomf_{HYPO_NUM}Hs_seed{SEED_NUM}.{PLOTSAVE_TYPE}"))

