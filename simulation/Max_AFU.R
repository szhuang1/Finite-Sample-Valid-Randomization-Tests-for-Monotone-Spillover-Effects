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

#' simplified from `functions.R/get_exposure` to return only `total` --- speeding up
get_exposure_total = function(treated_id, med=medellin, hs_net=hs_network, return_idx = FALSE) {
  
  stopifnot(all(med %>% filter(objectid %in% treated_id) %>% pull(hs))) # check if all hotspots.
  net1 = hs_net %>% mutate(nei_hs_treated=(near_objectid %in% treated_id)) # treated neighbors in {0,1}
  # net1 =
  #   objectid, near_objectid, near_dist, nei_hs_treated
  #    ..       .               ...        0
  net1 = net1  %>% group_by(objectid) %>% summarize(total=sum(nei_hs_treated))
  
  m1 = medellin[ , c("objectid", "hs")] %>% left_join(net1, by = "objectid")
  m1[is.na(m1)] = 0 # NA can happen because of a street that appears in MEDELLIN data but in HS_NETWORK
  
  Tr_vec = (m1$objectid %in% treated_id)
  
  if (return_idx) {
    W = m1 %>% mutate(Tr=Tr_vec) %>% select(objectid, hs, Tr, total)
  } else {
    W = m1 %>% mutate(Tr=Tr_vec) %>% select(Tr, total)
  }
  
  return(W)
}


############################# simulation params ################################
# CASE = "calibrated" for calibrated simulation --- Table A7
#      = "Gam12" for simulating from Gamma(1,2) --- Table A8
CASE = "calibrated"

if (CASE == "calibrated") {
  paras = expand.grid("tau" = c(-0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.5),
                      stringsAsFactors = F)
  gam_para = c(0.075, 3.6)
} else if (CASE == "Gam12") {
  paras = expand.grid("tau" = c(0, 0.02, 0.05, 0.1),
                      stringsAsFactors = F)
  gam_para = c(1, 2)
}


args = commandArgs(trailingOnly = TRUE) # input two integers: first for `task_id`, second for `N_AlgoRep`
task_id = as.integer(args[1]) # parallel by tau
N_AlgoRep = as.integer(args[2]) # num algo repetitions, 1 / 50 / 100 / 200

SEED = 2024 + task_id
tau = paras[task_id %% nrow(paras) + 1, "tau"]
nH = 3

N_MC_ExAFUs = 50 # num MC to find E[AFU]
N_sims = 25 # num simulations in a batch
num_rands = 2000 # num of randomizations in the test

cat(format(Sys.time(), "%b %d %X"), 
    "CASE =", CASE,
    "task id =", task_id,
    "tau =", tau, 
    "N rep =", N_AlgoRep,
    "N MC =", N_MC_ExAFUs,
    "N sims in the batch=", N_sims,
    "\n")

set.seed(SEED)
################################################################################

minsize_ls = c(100, 100, Inf)
exp_contrasts_lists = list(
  H1 = list(f1 = 0, f2 = 1),
  H2 = list(f1 = 1, f2 = 2),
  H3 = list(f1 = 2, f2 = 3:40)
)


library(lmtest)
library(sandwich)

pvals_simu = c()
for (isimu in 1:N_sims) 
{
  
  ############################## realized treatment, draw a new Zobs, and outcome
  treatID_rand = medellin_hs[rbinom(nrow(medellin_hs), 1, medellin_hs$pTreat) == 1, "objectid"]
  W = get_exposure_total(treatID_rand, return_idx = T) # observed W
  
  # exposure defined as # treated neighbors, but we group those [>=3]:
  exposure = W$total
  exposure[exposure >= 3] = 3
  
  # the actual model
  exposure_active = exposure
  
  
  ######################### randomization test ########################
  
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
    W_cond = get_exposure_total(cond_treated, return_idx = T) %>% mutate(total_alltreat = total) %>% select(objectid, hs, total_alltreat)
    
    # cond_untreated: conditional on previous treatment, every hs untreated
    cond_untreated = W %>% filter(hs == 1, objectid %in% unlist(eli_f_hs_lists), Tr == TRUE) %>% pull(objectid)
    W_cond_un = get_exposure_total(cond_untreated, return_idx = T) %>% mutate(total_untreat = total) %>% select(objectid, total_untreat)
    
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
    
    ExAFUs_max = 0
    for (i_algorep in 1:N_AlgoRep) {
      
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
          N_MC_ExAFUs,
          {
            medellin_hs_cond = medellin_hs %>% 
              mutate(conditioned = objectid %in% unlist(eli_f_hs_lists),
                     Tr = objectid %in% treatID_rand)
            medellin_hs_cond[medellin_hs_cond$conditioned, "pTreat"] = medellin_hs_cond[medellin_hs_cond$conditioned, "Tr"] * 1
            
            W_sim = get_exposure_total(medellin_hs_cond[rbinom(nrow(medellin_hs_cond), 1, medellin_hs_cond$pTreat) == 1, "objectid"], return_idx = T)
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
      
      # maximizing E[AFUs]
      if (ExAFUs > ExAFUs_max) {
        ExAFUs_max = ExAFUs
        eli_f_units_best = eli_f_units
        same_hs_fu_best = same_hs_fu
        eli_f_hs_best = hs_network %>% filter(objectid %in% eli_f_units) %>% pull(near_objectid) # focal units' neibh hs
        add_eligible_fu_best = same_hs_fu %>% pull(objectid_add)
      }
    }
    
    # EFUs
    eli_f_units_lists[[i_Hypo]] = eli_f_units_best
    add_eligible_fu[[i_Hypo]] = same_hs_fu_best
    # ERUs
    eli_f_hs_lists[[i_Hypo]] = eli_f_hs_best
    add_eligible_fu_all[[i_Hypo]] = add_eligible_fu_best
    
    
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
  
  
  ######################### 4. conduct test  #############################
  # Outcome model: Y(Z, f) = Y0 * exp(- Z + tau * f * (1 - 0.5 * Z) )
  Y0 = rgamma(nrow(W), shape = gam_para[1], rate = gam_para[2])
  Yobs = Y0 * exp(- W$Tr + tau * exposure_active * (1 - 0.5 * W$Tr))
  
  ##################### regression based test ########################
  # log Y ~ 1 + Z + F + ZF
  OLSfit_logY_long = lm(log(Yobs) ~ W$Tr * exposure)
  OLSfit_logY_long = coeftest(OLSfit_logY_long, vcov = vcovHC(OLSfit_logY_long, type = "HC0"))
  OLSpval_logY_long = pnorm(OLSfit_logY_long["exposure", "t value"], lower.tail = FALSE) # one-sided p-value
  OLSpval_coef = OLSfit_logY_long["exposure", "Estimate"]
  
  
  ######################### rand test  ###############################
  
  pvals_DiM = c()
  pvals_logeps = c()
  pvals_logY = c()
  pvals_QiM = c()
  pvals_rs5 = c()
  pvals_rs20 = c()
  
  for (i_Hypo in 1:length(exp_contrasts_lists)) {
    
    exp_contrasts = exp_contrasts_lists[[i_Hypo]]
    exps_rand = exp_rands_lists[[i_Hypo]]
    
    all_exps = exps_rand$all_rand
    all_exps = cbind(W[match(exps_rand$objid, W$objectid), "total"], all_exps) # bind with observed exp
    all_exps = apply(all_exps, 2, function (col) {col %in% exp_contrasts[[2]]}) * 1 # binarize to 0/1
    
    Ysub = Yobs[match(exps_rand$objid, W$objectid)]
    
    pval_DiM = rtest(Ysub, all_exps, DiM)
    pvals_DiM = c(pvals_DiM, pval_DiM$pval)
    
    pval_QiM = rtest(Ysub, all_exps, QiM)
    pvals_QiM = c(pvals_QiM, pval_QiM$pval)
    
    pval_logY = rtest(log(Ysub), all_exps, DiM)
    pvals_logY = c(pvals_logY, pval_logY$pval)
    
    pval_logYeps = rtest(log(Ysub + 1e-10), all_exps, DiM)
    pvals_logeps = c(pvals_logeps, pval_logYeps$pval)
    
    pval_rs5 = rtest_stephensum(Ysub, all_exps, s=5)
    pvals_rs5 = c(pvals_rs5, pval_rs5$pval)
    
    pval_rs20 = rtest_stephensum(Ysub, all_exps, s=20)
    pvals_rs20 = c(pvals_rs20, pval_rs20$pval)
  }
  
  # return
  outpvals = list(pvals_DiM, pvals_logY, pvals_logeps, pvals_QiM, 
                  pvals_rs5, pvals_rs20,
                  sapply(eli_f_units_lists, length) + sapply(add_eligible_fu_all, length), 
                  sapply(focal_units_active_all_lists, length),
                  OLSpval_coef, OLSpval_logY_long)
  
  
  pvals_simu[[isimu]] = outpvals
  cat(format(Sys.time(), "%b %d %X"), "isimu =", isimu, "done \n")
  
}


filedir = paste0("powersimu_MaxAFU", CASE, "/", "DGParray_tau_", tau)
if (!dir.exists(filedir)) {dir.create(filedir, recursive = TRUE)}


save(list = c("task_id", "tau", "N_AlgoRep", "N_MC_ExAFUs", "pvals_simu"),
     file = paste0(
       "powersimu_MaxAFU",
       CASE, "/",
       "DGParray_tau_", tau,
       "/simout_array",
       "_Nsims_", N_sims,
       "_NAlgoRep_", N_AlgoRep,
       "_NMC_", N_MC_ExAFUs,
       "_task_", task_id,
       ".RData"
     ))



################################################################################
rm(list=ls())
gc()

# CASE = "calibrated" for calibrated simulation --- Table A7
#      = "Gam12" for simulating from Gamma(1,2) --- Table A8
CASE = "calibrated"

if (CASE == "calibrated") {
  tau_table_values = c(-0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.5)
} else if (CASE == "Gam12") {
  tau_table_values = c(0, 0.02, 0.05, 0.1)
}
tau_grid = tau_table_values


library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyr)


TEST_STAT_SELECT = c(1, 5, 6)

Stouffer_comb = function (pvs, w) {
  pvs = pmin(pvs, 1 - 1e-4)
  pvs = pmax(1e-4, pvs)
  tstat = sum(qnorm(pvs) * w) / sqrt(sum(w^2))
  pv_c = pnorm(tstat)
  pv_c
}


########################### hyper params val ####################################

nH = 3
N_sims = 25 # num simulations in a batch
N_AlgoRep = 200 # num algo repetitions, M = 1 / 50 / 100 / 200 
N_MC_ExAFUs = 50 # num MC to find E[AFU]

N_sims_str = paste0("_Nsims_", N_sims, "_")
N_AlgoRep_str = paste0("_NAlgoRep_", N_AlgoRep, "_")
N_MC_str = paste0("_NMC_", N_MC_ExAFUs, "_")
str_check = c(N_sims_str, N_AlgoRep_str, N_MC_str) # can drop `N_sims_str` to combine all results


#################################################################################

ts_names = c("DiM", "logY", "logeps", "QiM", "rs5", "rs20", "eli_fu", "act_fu", "OLScoef", "OLSpval")

# all the 3 p-values for 6 test stats, #efu, and #afu
ts_pvals = vector("list", 8)
for (its in 1:8) {
  ts_pvals[[its]] = vector("list", length(tau_grid))
}

# OLS pval and coef
OLS_pval = vector("list", length(tau_grid))
OLS_coef = vector("list", length(tau_grid))

# FCT and Stouffer
ts_pvals_FCT = vector("list", 6)
ts_pvals_Stouffer = vector("list", 6) # only the first 6 are test stats

# number of EFUs and AFUs
nEFUs = vector("list", length(tau_grid))
nAFUs = vector("list", length(tau_grid))

for (i_tau in 1:length(tau_grid)) {
  tau = tau_grid[i_tau]
  
  tau_files = list.files(paste0("powersimu_MaxAFU", CASE, "/DGParray_tau_", tau))
  pvals_simu_allseed = c()
  
  for (fn in tau_files) {
    check = all(unlist(Map(function (p, s) {grepl(p, s)}, str_check, fn)))
    if (!check) { next }
    load(paste0("powersimu_MaxAFU", CASE, "/DGParray_tau_", tau, "/", fn))
    pvals_simu_allseed = c(pvals_simu_allseed, pvals_simu)
    
    
  }
  
  rm(list=c("pvals_simu"))
  pvals_simu = pvals_simu_allseed
  
  for (its in 1:8) {
    ts_pvals[[its]][[i_tau]] = lapply(pvals_simu, function (pv) {pv[[its]]})
  }
  OLS_pval[[i_tau]] = sapply(pvals_simu, function (simout) {simout[[10]]})
  OLS_coef[[i_tau]] = sapply(pvals_simu, function (simout) {simout[[9]]})
  
  nEFUs[[i_tau]] = sapply(pvals_simu, function (simout) {simout[[7]]})
  nAFUs[[i_tau]] = sapply(pvals_simu, function (simout) {simout[[8]]})
}


########## nEFUs and nAFUs --- Table A6
# average across all taus and simus
avg_tau = sapply(nAFUs, function (tt) {rowMeans(tt)})
avg_tau_row = rowMeans(avg_tau)

numAFU_df = data.frame("H01" = avg_tau_row[1], "H02" = avg_tau_row[2], "H03" = avg_tau_row[3])
rownames(numAFU_df) = "#AFUs"

print(xtable::xtable(numAFU_df,
                     caption = paste0("Max ExFUs, Nrep=", N_AlgoRep, ", #AFUs"),
                     digits = 2),
      include.rownames = T)


for (its in 1:6) {
  
  # FCT
  ts_pvals_FCT[[its]] = lapply(ts_pvals[[its]], function (pval_tau) {
    lapply(pval_tau, function (pvals) {
      Tstat = -2 * sum(log(pvals))
      1 - pchisq(Tstat, df = 2 * 3)
    })
  })
  
  # Stouffer
  Stouffer_temp = vector("list", length(tau_grid))
  for (itau in 1:length(tau_grid)) {
    for (irep in 1:length(ts_pvals[[its]][[itau]])) {
      Stouffer_temp[[itau]][[irep]] = Stouffer_comb(ts_pvals[[its]][[itau]][[irep]], ts_pvals[[8]][[itau]][[irep]])
    }
  }
  ts_pvals_Stouffer[[its]] = Stouffer_temp
  
}

Nsims_tot = length(ts_pvals_FCT[[1]][[1]])
cat("tot #sim =", Nsims_tot, "\n")

alpha = 0.05

### FCT rejection
rejs_tests = c()
color_lists = palette.colors(n = 7,palette = "R4")
for (its in (1:6)[TEST_STAT_SELECT]) {
  rejs_tests = rbind(
    rejs_tests,
    data.frame(tstat = ts_names[its], 
               tau = tau_grid,
               color_used = color_lists[its],
               rej = unlist(lapply(ts_pvals_FCT[[its]], function (pvals) {mean(pvals <= alpha, na.rm=T)})))
  )
}
rejs_tests = rbind(
  rejs_tests, 
  data.frame(tstat = "OLS", 
             tau = tau_grid,
             color_used = color_lists[its],
             rej =  unlist(lapply(OLS_pval, function (pvals) {mean(pvals <= alpha, na.rm=T)})))
)

rejs_tests = rejs_tests %>% filter(round(tau, 3) %in% tau_table_values) %>% select(!color_used)

rejs_tests_pivoted = rejs_tests %>%
  filter(tstat != "OLS") %>%
  mutate(rej = 100*rej) %>%
  pivot_wider(
    names_from = tau,   # Columns will be created based on the 'tau' values
    values_from = rej   # Values will come from the 'rej' column
  )

########## --- Table A7 / A8, results for Fisher Combination
print(xtable::xtable(rejs_tests_pivoted, 
                     caption = paste0("Max ExFUs, Nrep=", N_AlgoRep, ", Fisher", ", Nsim=", Nsims_tot),
                     digits = 2),
      include.rownames = F)

cat('\n\n\n')


### Stouffer rejection
rejs_tests = c()
color_lists = palette.colors(n = 7,palette = "R4")
for (its in (1:6)[TEST_STAT_SELECT]) {
  rejs_tests = rbind(
    rejs_tests,
    data.frame(tstat = ts_names[its], 
               tau = tau_grid,
               color_used = color_lists[its],
               rej = unlist(lapply(ts_pvals_Stouffer[[its]], function (pvals) {mean(pvals <= alpha, na.rm=T)})))
  )
}
rejs_tests = rbind(
  rejs_tests, 
  data.frame(tstat = "OLS", 
             tau = tau_grid,
             color_used = color_lists[its],
             rej =  unlist(lapply(OLS_pval, function (pvals) {mean(pvals <= alpha, na.rm=T)})))
)

rejs_tests = rejs_tests %>% filter(round(tau, 3) %in% tau_table_values) %>% select(!color_used)

rejs_tests_pivoted = rejs_tests %>%
  filter(tstat != "OLS") %>%
  mutate(rej = 100*rej) %>%
  pivot_wider(
    names_from = tau,   # Columns will be created based on the 'tau' values
    values_from = rej   # Values will come from the 'rej' column
  )


########## --- Table A7 / A8, results for Stouffer Combination
print(xtable::xtable(rejs_tests_pivoted, 
                     caption = paste0("Max ExFUs, Nrep=", N_AlgoRep, ", Stouffer"),
                     digits = 2),
      include.rownames = F)




