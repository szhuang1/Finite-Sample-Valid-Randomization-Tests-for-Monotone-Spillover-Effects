#' Test the monotone hypothesis for treated units: Y(1, w) decreasing in w
#'   by Max AFU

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

############################### hyper params ###################################

SEED = 2024
minsize_ls = c(50, 50, Inf)


set.seed(SEED)
num_rands = 5000
N_AlgoRep = 2000 # num algo repetitions
N_MC_ExAFUs = 50 # num MC to find E[AFU]

exp_contrasts_lists = list(
  H1 = list(f1 = 0, f2 = 1),
  H2 = list(f1 = 1, f2 = 2),
  H3 = list(f1 = 2, f2 = 3:40)
)


cat(format(Sys.time(), "%b %d %X"), 
    "seed =", SEED, 
    "minsize_ls =", minsize_ls, 
    "N_AlgoRep =", N_AlgoRep, "N_MC_ExAFUs =", N_MC_ExAFUs,
    "\n")


################################################################################


library(doParallel)
library(foreach)

nCores = as.numeric(Sys.getenv("SLURM_JOB_CPUS_PER_NODE"))
if (is.na(nCores)) {nCores = 1}
cl = makeCluster(nCores)
print(sprintf("%d slots were allocated", nCores))
registerDoParallel(cl)


############################## eligible focal units
# realized treatment
treated_hs = medellin[medellin$Tr == 1, "objectid"]
W = get_exposure(treated_hs, return_idx = T)


# EFUs and ERUs
eli_f_units_lists = c()
eli_f_hs_lists = c()
# append the results by units with same neighbor
add_eligible_fu = list() # data frame
add_eligible_fu_all = list() # vector

# AFUs and ARUs
focal_units_active_lists = c()
add_fu_active_lists = c()
focal_units_active_all_lists = c()

for (i_Hypo in 1:length(exp_contrasts_lists)) {
  
  ######################### 1. construct eligible focal units #########################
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
  #   1. is hs
  #   2. # hs neighbors in exp_contrasts, conditional on previous Zobs
  #   3. has variability of exposures, conditional on previous Zobs
  
  W_cond = W_cond %>% mutate(in1_alltreat = total_alltreat %in% exp_contrasts$f1, 
                             in2_alltreat = total_alltreat %in% exp_contrasts$f2,
                             in1_untreat = total_untreat %in% exp_contrasts$f1,
                             in2_untreat = total_untreat %in% exp_contrasts$f2)
  
  eligible_focal_units = W_cond %>% 
    filter(hs == T, in2_alltreat) %>% ## criteria 1 & 2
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
  
  
  AlgoRep_all = foreach(isimu = 1:N_AlgoRep, 
                        .packages = c("dplyr"),
                        .errorhandling = "remove") %dopar% 
    {
      
      ### step i: the greedy algorithm
      eli_f_units = focalu_greedy(A2nd_sub, minsize = minsize_ls[i_Hypo])
      
      ### step ii: "add-back" after selections. 
      # For testing hypothesis on Y(1, w), few are added back.
      # eligible focal units' neighboring hs
      eli_f_hs = hs_network %>% filter(objectid %in% eli_f_units) %>% select(objectid, near_objectid) %>%
        group_by(objectid) %>% summarise(neihs = list(sort(near_objectid))) %>% ungroup()
      
      eli_fu_add = hs_network %>% 
        filter(objectid %in% as.character(W[(W$hs == T), "objectid"])) %>%
        filter(!objectid %in% c(unlist(eli_f_units_lists), eli_f_units)) %>% 
        filter(!objectid %in% unlist(add_eligible_fu_all)) %>%
        mutate(objectid_add = objectid) %>% select(objectid_add, near_objectid) %>% 
        group_by(objectid_add) %>% summarise(neihs = list(sort(near_objectid))) %>% ungroup()
      
      same_hs_fu = inner_join(eli_f_hs, eli_fu_add, by = "neihs")
      
      # find E[AFUs] by MC. Note that sampling is conditional on Zobs_{<k}
      ExAFUs = replicate(
        N_MC_ExAFUs,
        {
          cond_units = c()
          if (i_Hypo > 1) {
            cond_units = c(unlist(eli_f_hs_lists[1:(i_Hypo-1)]), # ERU
                           unlist(eli_f_units_lists[1:(i_Hypo-1)]), # EFU
                           unlist(add_eligible_fu_all[1:(i_Hypo-1)])) # "add-back" EFU
          }
          medellin_hs_cond = medellin_hs %>% 
            mutate(conditioned = objectid %in% cond_units,
                   Tr = objectid %in% treated_hs)
          medellin_hs_cond[medellin_hs_cond$conditioned, "pTreat"] = medellin_hs_cond[medellin_hs_cond$conditioned, "Tr"] * 1
          
          W_sim = get_exposure(medellin_hs_cond[rbinom(nrow(medellin_hs_cond), 1, medellin_hs_cond$pTreat) == 1, "objectid"], return_idx = T)
          AFUs = intersect(
            as.character(W_sim[(W_sim$total %in% unlist(exp_contrasts)) & (W_sim$Tr == T), "objectid"]),
            eli_f_units
          )
          
          ## add back the focal units
          ## note that they need to be treated as well
          AFUs_add = same_hs_fu %>% 
            filter((objectid %in% AFUs) & (objectid_add %in% W_sim[W_sim$Tr == T, "objectid"]))

          length(AFUs) + nrow(AFUs_add)
        }
      )
      ExAFUs = mean(ExAFUs)
      
      
      list(
        ExAFUs = ExAFUs,
        eli_f_units = eli_f_units,
        same_hs_fu = same_hs_fu,
        eli_f_hs = hs_network %>% filter(objectid %in% eli_f_units) %>% pull(near_objectid), # focal units' neibh hs
        add_eligible_fu = same_hs_fu %>% pull(objectid_add)
      )
      
    }
  
  # maximizing E[AFUs]
  id_AlgoRep_all = which.max(sapply(AlgoRep_all, function (o) {o$ExAFUs} ))

  # EFUs
  eli_f_units_lists[[i_Hypo]] = AlgoRep_all[[id_AlgoRep_all]]$eli_f_units
  add_eligible_fu[[i_Hypo]] = AlgoRep_all[[id_AlgoRep_all]]$same_hs_fu
  add_eligible_fu_all[[i_Hypo]] = AlgoRep_all[[id_AlgoRep_all]]$add_eligible_fu # just extract objid
  
  # ERUs
  eli_f_hs_lists[[i_Hypo]] = AlgoRep_all[[id_AlgoRep_all]]$eli_f_hs
  
  # sanity check: EFUs are all hotspot
  stopifnot(all(eli_f_units_lists[[i_Hypo]] %in% medellin[medellin$hs == 1, "objectid"]))
  
  
  ######################### 2. construct active focal units #########################
  focal_units_active = intersect(
    as.character(W[(W$total %in% unlist(exp_contrasts)) & (W$Tr == T), "objectid"]),
    eli_f_units_lists[[i_Hypo]]
  )
  ## add back the focal units
  ## note that they need to be treated as well
  add_fu_active = add_eligible_fu[[i_Hypo]] %>%
    filter((objectid %in% focal_units_active) & (objectid_add %in% treated_hs))
  
  focal_units_active_lists[[i_Hypo]] = focal_units_active
  add_fu_active_lists[[i_Hypo]] = add_fu_active
  focal_units_active_all_lists[[i_Hypo]] = c(focal_units_active, add_fu_active %>% pull(objectid_add))
  
}

# sanity check: non-overlap
overlaps = c(intersect(add_eligible_fu_all[[1]], add_eligible_fu_all[[2]]),
             intersect(add_eligible_fu_all[[2]], add_eligible_fu_all[[3]]),
             intersect(add_eligible_fu_all[[1]], add_eligible_fu_all[[3]]))
stopifnot(length(overlaps) == 0)



######################### 3. sample randomizations  ###############################
# Now it's a "clustered" sampling: additional active FU always have same exposures to active FU
exp_rands_lists = c()
for (i_Hypo in 1:length(exp_contrasts_lists)) {
  exp_contrasts = exp_contrasts_lists[[i_Hypo]]
  focal_units_active = focal_units_active_lists[[i_Hypo]]
  add_fu_active = add_fu_active_lists[[i_Hypo]]
  
  ## 3.1 calculate sampling probabilities conditional on Zobs_{<k}
  ## Note, for testing hypothesis on Y(1, w), EFUs are hs as well, thus need to condition on their treatment as well
  cond_Zprob = medellin %>% select(objectid, pTreat)
  if (i_Hypo > 1) {
    cond_units = c(unlist(eli_f_hs_lists[1:(i_Hypo-1)]), # ERU
                   unlist(eli_f_units_lists[1:(i_Hypo-1)]), # EFU
                   unlist(add_eligible_fu_all[1:(i_Hypo-1)])) # "add-back" EFU
    cond_Zprob[cond_Zprob$objectid %in% cond_units, "pTreat"] = W[W$objectid %in% cond_units, "Tr"] * 1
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
outcome_lst = c("homicidio", "lesiones", "hpersonas", "hcarros", "hmotos", "crimeindex")
testall_lst = c()

for (outcome in outcome_lst) {
  
  baseline = paste(outcome, "_14", sep = "") 
  
  pval_lists_DiM_res = c()
  pval_lists_rs5_res = c()
  pval_lists_rs20_res = c()
  
  pval_lists_DiM_raw = c()
  pval_lists_rs5_raw = c()
  pval_lists_rs20_raw = c()
  
  pval_lists_DiM_delta = c()
  pval_lists_rs5_delta = c()
  pval_lists_rs20_delta = c()
  
  pval_lists_DiM_base = c()
  pval_lists_rs5_base = c()
  pval_lists_rs20_base = c()
  
  for (i_Hypo in 1:length(exp_contrasts_lists)) {
    
    exp_contrasts = exp_contrasts_lists[[i_Hypo]]
    exps_rand = exp_rands_lists[[i_Hypo]]
    
    all_exps = exps_rand$all_rand
    all_exps = cbind(W[match(exps_rand$objid, W$objectid), "total"], all_exps) # bind with observed exp
    all_exps = apply(all_exps, 2, function (col) {col %in% exp_contrasts[[2]]}) * 1 # binarize to 0/1
    
    Ysub = medellin[match(exps_rand$objid, medellin$objectid), 
                    c("objectid", outcome, baseline, 
                      "near_comunitario", "near_educacion", "near_justicia", "near_transporte", "near_institucional", 
                      "near_recreacion", "near_salud", "near_policia", "near_religioso", "length", "q_seg_count", "q_hs_count")]
    
    # test using regression adjustment
    Ysub_res = lm(as.formula(paste(outcome, "~ .")), data = Ysub[, -1])
    Ysub_res = Ysub_res$residuals
    testout_DiM_res = rtest(Ysub_res, all_exps, DiM)
    testout_rs5_res = rtest_stephensum(Ysub_res, all_exps, s=5)
    testout_rs20_res = rtest_stephensum(Ysub_res, all_exps, s=20)
    
    pval_lists_DiM_res = c(pval_lists_DiM_res, testout_DiM_res$pval)
    pval_lists_rs5_res = c(pval_lists_rs5_res, testout_rs5_res$pval)
    pval_lists_rs20_res = c(pval_lists_rs20_res, testout_rs20_res$pval)
    
    # test using post treatment
    testout_DiM_raw = rtest(Ysub[, outcome], all_exps, DiM)
    testout_rs5_raw = rtest_stephensum(Ysub[, outcome], all_exps, s=5)
    testout_rs20_raw = rtest_stephensum(Ysub[, outcome], all_exps, s=20)
    
    pval_lists_DiM_raw = c(pval_lists_DiM_raw, testout_DiM_raw$pval) 
    pval_lists_rs5_raw = c(pval_lists_rs5_raw, testout_rs5_raw$pval) 
    pval_lists_rs20_raw = c(pval_lists_rs20_raw, testout_rs20_raw$pval) 
    
    # test using post - base treatment
    testout_DiM_delta = rtest(Ysub[, outcome] - Ysub[, baseline], all_exps, DiM)
    testout_rs5_delta = rtest_stephensum(Ysub[, outcome] - Ysub[, baseline], all_exps, s=5)
    testout_rs20_delta = rtest_stephensum(Ysub[, outcome] - Ysub[, baseline], all_exps, s=20)
    
    pval_lists_DiM_delta = c(pval_lists_DiM_delta, testout_DiM_delta$pval) 
    pval_lists_rs5_delta = c(pval_lists_rs5_delta, testout_rs5_delta$pval) 
    pval_lists_rs20_delta = c(pval_lists_rs20_delta, testout_rs20_delta$pval) 
    
    # test using base treatment
    testout_DiM_base = rtest(Ysub[, baseline], all_exps, DiM)
    testout_rs5_base = rtest_stephensum(Ysub[, baseline], all_exps, s=5)
    testout_rs20_base = rtest_stephensum(Ysub[, baseline], all_exps, s=20)
    
    pval_lists_DiM_base = c(pval_lists_DiM_base, testout_DiM_base$pval) 
    pval_lists_rs5_base = c(pval_lists_rs5_base, testout_rs5_base$pval) 
    pval_lists_rs20_base = c(pval_lists_rs20_base, testout_rs20_base$pval) 
    
  }
  
  testall_raw = cbind(test_agg(pval_lists_DiM_raw)[,1:2], test_agg(pval_lists_rs5_raw)[,2], test_agg(pval_lists_rs20_raw)[,2])
  testall_delta = cbind(test_agg(pval_lists_DiM_delta)[,2], test_agg(pval_lists_rs5_delta)[,2], test_agg(pval_lists_rs20_delta)[,2])
  testall_base = cbind(test_agg(pval_lists_DiM_base)[,2], test_agg(pval_lists_rs5_base)[,2], test_agg(pval_lists_rs20_base)[,2])
  testall_res = cbind(test_agg(pval_lists_DiM_res)[,2], test_agg(pval_lists_rs5_res)[,2], test_agg(pval_lists_rs20_res)[,2])
  
  testall = cbind(testall_raw, 
                  testall_delta,
                  testall_base,
                  testall_res,
                  c(sapply(add_eligible_fu_all, length) + sapply(eli_f_units_lists, length), NA, NA), 
                  c(sapply(focal_units_active_lists, length), NA, NA))
  
  colnames(testall)[2:15] = c("pval_DiM_raw", "pval_rs5_raw", "pval_rs20_raw",
                             "pval_DiM_delta", "pval_rs5_delta", "pval_rs20_delta",
                             "pval_DiM_base", "pval_rs5_base", "pval_rs20_base",
                             "pval_DiM_res", "pval_rs5_res", "pval_rs20_res",
                             "eli_fu", "act_fu")
  
  testall_lst[[outcome]] = testall
  
}

# 4.1. testing the reversed monotonicity (increasing)
testall_lst_inc = c()

for (outcome in outcome_lst) {
  
  baseline = paste(outcome, "_14", sep = "") 
  
  pval_lists_DiM_res = c()
  pval_lists_rs5_res = c()
  pval_lists_rs20_res = c()
  
  pval_lists_DiM_raw = c()
  pval_lists_rs5_raw = c()
  pval_lists_rs20_raw = c()
  
  pval_lists_DiM_delta = c()
  pval_lists_rs5_delta = c()
  pval_lists_rs20_delta = c()
  
  pval_lists_DiM_base = c()
  pval_lists_rs5_base = c()
  pval_lists_rs20_base = c()
  
  for (i_Hypo in 1:length(exp_contrasts_lists)) {
    
    exp_contrasts = exp_contrasts_lists[[i_Hypo]]
    exps_rand = exp_rands_lists[[i_Hypo]]
    
    all_exps = exps_rand$all_rand
    all_exps = cbind(W[match(exps_rand$objid, W$objectid), "total"], all_exps) # bind with observed exp
    all_exps = apply(all_exps, 2, function (col) {col %in% exp_contrasts[[2]]}) * 1 # binarize to 0/1
    all_exps = 1 - all_exps # reverse the label
    
    Ysub = medellin[match(exps_rand$objid, medellin$objectid), 
                    c("objectid", outcome, baseline, 
                      "near_comunitario", "near_educacion", "near_justicia", "near_transporte", "near_institucional", 
                      "near_recreacion", "near_salud", "near_policia", "near_religioso", "length", "q_seg_count", "q_hs_count")]
    
    # test using regression adjustment
    Ysub_res = lm(as.formula(paste(outcome, "~ .")), data = Ysub[, -1])
    Ysub_res = Ysub_res$residuals
    testout_DiM_res = rtest(Ysub_res, all_exps, DiM)
    testout_rs5_res = rtest_stephensum(Ysub_res, all_exps, s=5)
    testout_rs20_res = rtest_stephensum(Ysub_res, all_exps, s=20)
    
    pval_lists_DiM_res = c(pval_lists_DiM_res, testout_DiM_res$pval)
    pval_lists_rs5_res = c(pval_lists_rs5_res, testout_rs5_res$pval)
    pval_lists_rs20_res = c(pval_lists_rs20_res, testout_rs20_res$pval)
    
    # test using post treatment
    testout_DiM_raw = rtest(Ysub[, outcome], all_exps, DiM)
    testout_rs5_raw = rtest_stephensum(Ysub[, outcome], all_exps, s=5)
    testout_rs20_raw = rtest_stephensum(Ysub[, outcome], all_exps, s=20)
    
    pval_lists_DiM_raw = c(pval_lists_DiM_raw, testout_DiM_raw$pval) 
    pval_lists_rs5_raw = c(pval_lists_rs5_raw, testout_rs5_raw$pval) 
    pval_lists_rs20_raw = c(pval_lists_rs20_raw, testout_rs20_raw$pval) 
    
    # test using post - base treatment
    testout_DiM_delta = rtest(Ysub[, outcome] - Ysub[, baseline], all_exps, DiM)
    testout_rs5_delta = rtest_stephensum(Ysub[, outcome] - Ysub[, baseline], all_exps, s=5)
    testout_rs20_delta = rtest_stephensum(Ysub[, outcome] - Ysub[, baseline], all_exps, s=20)
    
    pval_lists_DiM_delta = c(pval_lists_DiM_delta, testout_DiM_delta$pval) 
    pval_lists_rs5_delta = c(pval_lists_rs5_delta, testout_rs5_delta$pval) 
    pval_lists_rs20_delta = c(pval_lists_rs20_delta, testout_rs20_delta$pval) 
    
    # test using base treatment
    testout_DiM_base = rtest(Ysub[, baseline], all_exps, DiM)
    testout_rs5_base = rtest_stephensum(Ysub[, baseline], all_exps, s=5)
    testout_rs20_base = rtest_stephensum(Ysub[, baseline], all_exps, s=20)
    
    pval_lists_DiM_base = c(pval_lists_DiM_base, testout_DiM_base$pval) 
    pval_lists_rs5_base = c(pval_lists_rs5_base, testout_rs5_base$pval) 
    pval_lists_rs20_base = c(pval_lists_rs20_base, testout_rs20_base$pval) 
    
  }
  
  testall_raw = cbind(test_agg(pval_lists_DiM_raw)[,1:2], test_agg(pval_lists_rs5_raw)[,2], test_agg(pval_lists_rs20_raw)[,2])
  testall_delta = cbind(test_agg(pval_lists_DiM_delta)[,2], test_agg(pval_lists_rs5_delta)[,2], test_agg(pval_lists_rs20_delta)[,2])
  testall_base = cbind(test_agg(pval_lists_DiM_base)[,2], test_agg(pval_lists_rs5_base)[,2], test_agg(pval_lists_rs20_base)[,2])
  testall_res = cbind(test_agg(pval_lists_DiM_res)[,2], test_agg(pval_lists_rs5_res)[,2], test_agg(pval_lists_rs20_res)[,2])
  
  testall = cbind(testall_raw, 
                  testall_delta,
                  testall_base,
                  testall_res,
                  c(sapply(add_eligible_fu_all, length) + sapply(eli_f_units_lists, length), NA, NA), 
                  c(sapply(focal_units_active_lists, length), NA, NA))
  
  colnames(testall)[2:15] = c("pval_DiM_raw", "pval_rs5_raw", "pval_rs20_raw",
                              "pval_DiM_delta", "pval_rs5_delta", "pval_rs20_delta",
                              "pval_DiM_base", "pval_rs5_base", "pval_rs20_base",
                              "pval_DiM_res", "pval_rs5_res", "pval_rs20_res",
                              "eli_fu", "act_fu")
  
  testall_lst_inc[[outcome]] = testall
  
}


## save EFUs and AFUs
Focals = list(eli_f_units_lists=eli_f_units_lists, 
              add_eligible_fu_all=add_eligible_fu_all, 
              focal_units_active_lists=focal_units_active_lists)



filedir = "actual_data"
if (!dir.exists(filedir)) {dir.create(filedir)}

save(list = c("testall_lst", "testall_lst_inc", "summ_all", "Focals"),
     file = paste0(
       "actual_data/trt_ExAFU_",
       "minsize_ls_", paste(minsize_ls, collapse = "_"),
       "_SEED_", SEED,
       "_NAlgoRep_", N_AlgoRep,
       "_NMC_", N_MC_ExAFUs,
       "_DiMrs520_basedeltarawres",
       ".RData"
     ))


cat(format(Sys.time(), "%b %d %X"), "done... \n")



################################################################################
rm(list=ls())
gc()

library(dplyr)
library(ggplot2)
library(patchwork)

#########################################
# decreasingH0 = TRUE, Outcomeadj = 4 --> Table A15 Column 4
# decreasingH0 = FALSE, Outcomeadj = 4 --> Table A15 Column 5
#########################################

decreasingH0 = T # TRUE: y(0, f) decreasing in f, FALSE then increasing
nH = 3
minsize_ls = c(50, 50, Inf)

Outcomeadj = 4 # 1: raw, 4: Delta, 7: baseline, 10: regression residual
Outcomeadjname = ""
if (Outcomeadj == 1) {
  Outcomeadjname = "raw"
} else if (Outcomeadj == 4) {
  Outcomeadjname = "Delta"
} else if (Outcomeadj == 7) {
  Outcomeadjname = "baseline"
} else if (Outcomeadj == 10) {
  Outcomeadjname = "regres"
}

SEED = 2024
num_rands = 5000
N_AlgoRep = 2000 # num algo repetitions
N_MC_ExAFUs = 50 # num MC to find E[AFU]


load(paste0(
  "actual_data/trt_ExAFU_",
  "minsize_ls_", paste(minsize_ls, collapse = "_"),
  "_SEED_", SEED,
  "_NAlgoRep_", N_AlgoRep,
  "_NMC_", N_MC_ExAFUs,
  "_DiMrs520_basedeltarawres",
  ".RData"
))

pval_FCT = function (pvals) {
  Tstat = -2 * sum(log(pvals))
  1 - pchisq(Tstat, df = 2 * length(pvals))
}

#### p values of monotone null, combined and individual.
outcome_lst = c("homicidio", "lesiones", "hpersonas", "hcarros", "hmotos", "crimeindex")
outcome_lst_names = c("homicides", "assault", "robbery", "car theft", "moto theft", "crime index")
tstat_lst_names = c("DiM", "rs5", "rs20")

pval_tab = expand.grid("Hypothesis" = 1:(nH+1), "test stat" = tstat_lst_names)
pval_tab[outcome_lst_names] = 0


for (i_outcome in 1:length(outcome_lst)) {
  outcome_pvals = vector("list", length = nH+1) # H01, H02, ..., H monotone, 1 x (nH+1) for each outcome, then 3 cols for test stat
  outcome = outcome_lst[i_outcome]
  outcome_name = outcome_lst_names[i_outcome]
  
  for (i_ts in 1:length(tstat_lst_names)) {
    
    ts_name = tstat_lst_names[i_ts]
    
    for (i_h in 1:(nH+1)) {
      
      if (decreasingH0) {
        pvals = testall_lst[[outcome]][i_h, Outcomeadj + i_ts]
      } else {
        pvals = testall_lst_inc[[outcome]][i_h, Outcomeadj + i_ts]
      }
      pval_tab[pval_tab$Hypothesis == i_h & pval_tab$`test stat` == ts_name, outcome_name] = pvals
    }
    
  }
  
}

# pval_tab$Hypothesis = rep(c(paste("H0", 1:nH, sep = ""), "H0 FCT"), length(tstat_lst_names))
# print(xtable::xtable(pval_tab, 
#                      caption =
#                        paste0("Algo maximizing ExAFUs. nH=", nH, ", outcomeadj=", Outcomeadjname, "decreasing null=", decreasingH0), 
#                      digits = 4),
#       include.rownames = F)


testall_lst[[1]][, c("hypothesis", "eli_fu", "act_fu")]
#   hypothesis eli_fu act_fu
# 1        H01     54     20
# 2        H02     50     20
# 3        H03     70     21
# 4  H_all_FCT     NA     NA
# 5 H_all_Bonf     NA     NA


#### rejections for crime index --- Table A15 column 4 and 5
crime_index_df = pval_tab[, c("Hypothesis", "test stat", "crime index")]
crime_index_df[, "eli_fu"] = rep(testall_lst[[outcome]]$eli_fu[1:4], 3)
crime_index_df[, "act_fu"] = rep(testall_lst[[outcome]]$act_fu[1:4], 3)
print(xtable::xtable(crime_index_df, 
                     caption =
                       paste0("Algo maximizing ExAFUs. nH=", nH, ", outcomeadj=", Outcomeadjname, "decreasing null=", decreasingH0), 
                     digits = 4),
      include.rownames = F)


