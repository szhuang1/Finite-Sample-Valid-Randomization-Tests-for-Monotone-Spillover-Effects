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


set.seed(2024)
num_rands = 5000
N_AlgoRep = 2000

#### nH specifies the number of hypotheses
nH = as.numeric(commandArgs(trailingOnly = TRUE))

if (nH == 3) {
  minsize_ls = c(100, 100, Inf)
  exp_contrasts_lists = list(
    H1 = list(f1 = 0, f2 = 1),
    H2 = list(f1 = 1, f2 = 2),
    H3 = list(f1 = 2, f2 = 3:40)
  )
} else if (nH == 5) {
  minsize_ls = c(60, 80, 100, 120, Inf)
  exp_contrasts_lists = list(
    H1 = list(f1 = 0, f2 = 1),
    H2 = list(f1 = 1, f2 = 2),
    H3 = list(f1 = 2, f2 = 3),
    H4 = list(f1 = 3, f2 = 4),
    H5 = list(f1 = 4, f2 = 5:40)
  )
} else {
  stop("nH not well-specified")
}


library(doParallel)
library(foreach)

nCores = as.numeric(Sys.getenv("SLURM_JOB_CPUS_PER_NODE"))
if (is.na(nCores)) {nCores = 1}
cl = makeCluster(nCores)
print(sprintf("%d slots were allocated", nCores))
registerDoParallel(cl)


############################## tests ################################
# realized treatment
treated_hs = medellin[medellin$Tr == 1, "objectid"]
W = get_exposure(treated_hs, return_idx = T)

# EFUs
# results from one run of greedy algorithm
eli_f_units_lists = c()
eli_f_hs_lists = c()
# append the results by units with same neighbor
add_eligible_fu = list() # data frame
add_eligible_fu_all = list() # vector

# AFUs
focal_units_active_lists = c()
add_fu_active_lists = c()
focal_units_active_all_lists = c()

for (i_Hypo in 1:length(exp_contrasts_lists)) {
  
  ######################### 1. construct eligible focal units #########################
  exp_contrasts = exp_contrasts_lists[[i_Hypo]]
  
  # cond_treated: conditional on previous treatment, every hs treated
  cond_treated = setdiff(medellin[medellin$hs == 1, "objectid"], 
                         W %>% filter(hs == 1, objectid %in% unlist(eli_f_hs_lists)) %>% pull(objectid))
  cond_treated = c(cond_treated, W[(W$hs == 1) & (W$objectid %in% unlist(eli_f_hs_lists)) & (W$Tr == TRUE), "objectid"])
  W_cond = get_exposure(cond_treated, return_idx = T) %>% mutate(total_alltreat = total) %>% select(objectid, hs, total_alltreat)
  
  # cond_untreated: conditional on previous treatment, every hs untreated
  cond_untreated = W %>% filter(hs == 1, objectid %in% unlist(eli_f_hs_lists), Tr == TRUE) %>% pull(objectid)
  W_cond_un = get_exposure(cond_untreated, return_idx = T) %>% mutate(total_untreat = total) %>% select(objectid, total_untreat)
  
  W_cond = W_cond %>% left_join(W_cond_un, by = "objectid")
  # eligibility criteria: 
  #   1. non-hs
  #   2. # hs neighbors in exp_contrasts, conditional on previous Zobs
  #   3. has variability of exposures, conditional on previous Zobs
  
  W_cond = W_cond %>% mutate(in2_alltreat = total_alltreat %in% exp_contrasts$f2,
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
  
  
  AlgoRep_all = foreach(isimu = 1:N_AlgoRep, 
                        .packages = c("dplyr"),
                        .errorhandling = "remove") %dopar% 
    {
      
      ### step i: the greedy algorithm
      eli_f_units = focalu_greedy(A2nd_sub, minsize = minsize_ls[i_Hypo])
      
      ### step ii: "add-back" after selections
      eli_f_hs = hs_network %>% filter(objectid %in% eli_f_units) %>% select(objectid, near_objectid) %>%
        group_by(objectid) %>% summarise(neihs = list(sort(near_objectid))) %>% ungroup()
      
      eli_fu_add = hs_network %>% 
        filter(objectid %in% as.character(W[(W$hs == F), "objectid"])) %>% # non hs
        filter(!objectid %in% c(unlist(eli_f_units_lists), eli_f_units)) %>% # not previous or current EFU
        filter(!objectid %in% unlist(add_eligible_fu_all)) %>% # not previous or current EFU
        mutate(objectid_add = objectid) %>% select(objectid_add, near_objectid) %>% 
        group_by(objectid_add) %>% summarise(neihs = list(sort(near_objectid))) %>% ungroup() # id -- sorted(nei hs)
      
      same_hs_fu = inner_join(eli_f_hs, eli_fu_add, by = "neihs") # inner join to match exactly neighbors
      
      
      # find E[AFUs] by MC. Note that sampling is conditional on Zobs_{<k}
      if (i_Hypo == 1) {
        ExAFUs = length(eli_f_units) + nrow(same_hs_fu)
      } else {
        ExAFUs = replicate(
          50,
          {
            medellin_hs_cond = medellin_hs %>% 
              mutate(conditioned = objectid %in% unlist(eli_f_hs_lists),
                     Tr = objectid %in% treated_hs)
            medellin_hs_cond[medellin_hs_cond$conditioned, "pTreat"] = medellin_hs_cond[medellin_hs_cond$conditioned, "Tr"] * 1
            
            W_sim = get_exposure(medellin_hs_cond[rbinom(nrow(medellin_hs_cond), 1, medellin_hs_cond$pTreat) == 1, "objectid"], return_idx = T)
            AFUs = intersect(
              as.character(W_sim[(W_sim$total %in% unlist(exp_contrasts)) & (W_sim$Tr == F), "objectid"]),
              eli_f_units
            )
            AFUs_add = same_hs_fu %>% filter(objectid %in% AFUs)
            
            length(AFUs) + nrow(AFUs_add)
          }
        )
        ExAFUs = mean(ExAFUs)
      }
      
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
  
  
  ######################### 2. construct active focal units #########################
  focal_units_active = intersect(
    as.character(W[(W$total %in% unlist(exp_contrasts)) & (W$Tr == F), "objectid"]),
    eli_f_units_lists[[i_Hypo]]
  )
  ## add back the focal units
  add_fu_active = add_eligible_fu[[i_Hypo]] %>% filter(objectid %in% focal_units_active)
  
  focal_units_active_lists[[i_Hypo]] = focal_units_active
  add_fu_active_lists[[i_Hypo]] = add_fu_active
  focal_units_active_all_lists[[i_Hypo]] = c(focal_units_active, add_fu_active %>% pull(objectid_add))
} 


######################### 3. sample randomizations  ###############################
# Now it's a "clustered" sampling: additional active FU always have same exposures to active FU
exp_rands_lists = c()
for (i_Hypo in 1:length(exp_contrasts_lists)) {
  exp_contrasts = exp_contrasts_lists[[i_Hypo]]
  focal_units_active = focal_units_active_lists[[i_Hypo]]
  add_fu_active = add_fu_active_lists[[i_Hypo]]
  
  ## 3.1 calculate sampling probabilities conditional on Zobs_{<k}
  cond_Zprob = medellin %>% select(objectid, pTreat)
  if (i_Hypo > 1) {
    cond_Zprob[cond_Zprob$objectid %in% unlist(eli_f_hs_lists[1:(i_Hypo-1)]), "pTreat"] = 
      W[W$objectid %in% unlist(eli_f_hs_lists[1:(i_Hypo-1)]), "Tr"] * 1
  } # ordering of `cond_Zprob` and `W` are the same
  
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
                  c(sapply(focal_units_active_all_lists, length), NA, NA))
  
  colnames(testall)[2:15] = c("pval_DiM_raw", "pval_rs5_raw", "pval_rs20_raw",
                              "pval_DiM_delta", "pval_rs5_delta", "pval_rs20_delta",
                              "pval_DiM_base", "pval_rs5_base", "pval_rs20_base",
                              "pval_DiM_res", "pval_rs5_res", "pval_rs20_res",
                              "eli_fu", "act_fu")
  
  testall_lst[[outcome]] = testall
  
}

filedir = "actual_data"
if (!dir.exists(filedir)) {dir.create(filedir)}

save(list = c("testall_lst"),
     file = paste0(
       "actual_data/",
       "ExFUs_nH_",
       nH,
       ".RData"
     ))



################################################################################
rm(list=ls())
gc()

library(dplyr)
library(ggplot2)
library(patchwork)


#########################################
# decreasingH0 = TRUE, nH = 3, Outcomeadj = 4 --> Table 2 Column 4; Table A11
# decreasingH0 = FALSE, nH = 3, Outcomeadj = 4 --> Table 2 Column 5; Table A12
# decreasingH0 = TRUE, nH = 5, Outcomeadj = 4 --> Table A14
#########################################

decreasingH0 = TRUE # TRUE: y(0, f) decreasing in f (beneficial), FALSE then increasing (harmful)
nH = 3 # 3 or 5
Outcomeadj = 4 # 1: raw, 4: Delta, 7: baseline, 10: regression residual
Outcomeadjname = ""


if (Outcomeadj == 1) {
  Outcomeadjname = "raw"
} else if (Outcomeadj == 4) {
  Outcomeadjname = "Delta"
} else if (Outcomeadjname == 7) {
  Outcomeadjname = "baseline"
} else if (Outcomeadjname == 10) {
  Outcomeadjname = "regres"
}

load(paste0(
  "actual_data/",
  "ExFUs_nH_",
  nH,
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
        if (i_h != nH+1) {
          # individual null
          pvals = 1 - testall_lst[[outcome]][i_h, Outcomeadj + i_ts]
        } else {
          # FCT
          pvals = pval_FCT(1 - testall_lst[[outcome]][1:nH, Outcomeadj + i_ts])
        }
      }
      pval_tab[pval_tab$Hypothesis == i_h & pval_tab$`test stat` == ts_name, outcome_name] = pvals
    }
    
  }
  
}

### rejections --- Table 2 Column 4 and 5; Table A11; Table A12; Table A14
pval_tab$Hypothesis = rep(c(paste("H0", 1:nH, sep = ""), "H0 FCT"), length(tstat_lst_names))
print(xtable::xtable(pval_tab, 
                     caption =
                       paste0("Algo maximizing ExAFUs. nH=", nH, ", outcomeadj=", Outcomeadjname, "decreasing null=", decreasingH0), 
                     digits = 4),
      include.rownames = F)



### number of focals in the module set that maximizes E[|AFU|]
testall_lst[[1]][, c("hypothesis", "eli_fu", "act_fu")]

#   hypothesis eli_fu act_fu
# 1        H01   5558   5558
# 2        H02   1980   1360
# 3        H03   1054    564
# 4  H_all_FCT     NA     NA
# 5 H_all_Bonf     NA     NA

#   hypothesis eli_fu act_fu
# 1        H01   4087   4087
# 2        H02   1713   1177
# 3        H03   1025    498
# 4        H04    360    178
# 5        H05    172    129
# 6  H_all_FCT     NA     NA
# 7 H_all_Bonf     NA     NA



