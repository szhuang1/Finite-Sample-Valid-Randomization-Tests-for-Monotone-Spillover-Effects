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

############################# simulation params ################################
SEED = 2024
set.seed(SEED)

paras = expand.grid("tau" = c(-0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.5),
                    stringsAsFactors = F)


args = commandArgs(trailingOnly = TRUE)
tau = paras[as.numeric(args), ]

N_sims = 1000 # num simulations in a batch
N_AlgoRep = 50 # num algo repetitions (to take median of pvals), M = 50 / 100

cat("seed =", SEED, "N_sims =", N_sims, "N_AlgoRep =", N_AlgoRep, "\n")


################################################################################

### outcome model to simulate from and minsize_ls

gam_para = c(0.075, 3.6)
minsize_ls = c(100, 100, Inf)


library(doParallel)
library(foreach)

nCores = as.numeric(Sys.getenv("SLURM_JOB_CPUS_PER_NODE"))
if (is.na(nCores)) {nCores = 1}
cl = makeCluster(nCores)
print(sprintf("%d slots were allocated", nCores))
registerDoParallel(cl)


num_rands = 2000


library(lmtest)
library(sandwich)

pvals_simu = list()

for (isimu in 1:N_sims) {
  
  ############################## realized treatment, draw a new Zobs, and outcome
  treatID_rand = medellin_hs[rbinom(nrow(medellin_hs), 1, medellin_hs$pTreat) == 1, "objectid"]
  W = get_exposure(treatID_rand, return_idx = T)
  
  # Outcome model: Y(Z, f) = Y0 * exp(- Z + tau * f * (1 - 0.5 * Z) )
  Y0 = rgamma(nrow(W), shape = gam_para[1], rate = gam_para[2])
  
  # exposure defined as # treated neighbors, but we group those [>=3]:
  exposure = W$total
  exposure[exposure >= 3] = 3
  
  # the actual model
  exposure_active = exposure
  
  Yobs = Y0 * exp(- W$Tr + tau * exposure_active * (1 - 0.5 * W$Tr))
  
  
  ##################### regression based test ########################
  # log Y ~ 1 + Z + F + ZF
  OLSfit_logY_long = lm(log(Yobs) ~ W$Tr * exposure)
  OLSfit_logY_long = coeftest(OLSfit_logY_long, vcov = vcovHC(OLSfit_logY_long, type = "HC0"))
  OLSpval_logY_long = pnorm(OLSfit_logY_long["exposure", "t value"], lower.tail = FALSE) # one-sided p-value
  OLSpval_coef = OLSfit_logY_long["exposure", "Estimate"]
  
  ########### repeat the focal algorithm multiple times, and aggregate results #########################
  
  all_randtests = foreach(i_algorep = 1:N_AlgoRep, 
                          .packages = c("dplyr"),
                          .errorhandling = "remove") %dopar% 
    {
      
      ############################## eligible focal units
      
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
                      sapply(add_eligible_fu_all, length) + sapply(eli_f_units_lists, length), 
                      sapply(focal_units_active_lists, length))
      
      
      outpvals
      
    }
  
  pvals_simu[[isimu]] = list(all_randtests, list(OLS_coef=OLSpval_coef, OLS_logY_pval=OLSpval_logY_long))
  
}


filedir = "powersim_twice_median"
if (!dir.exists(filedir)) {dir.create(filedir)}

save(list = c("tau", "pvals_simu"),
     file = paste0(
       "powersim_twice_median/",
       "simout_",
       "_SEED_", SEED,
       "_Nsims_", N_sims,
       "_NAlgoRep_", N_AlgoRep, "_",
       tau,
       ".RData"
     ))



################################################################################
rm(list=ls())
gc()


library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyr)


TEST_STAT_SELECT = c(1, 5, 6)

tau_table_values = c(-0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.5)
tau_grid = tau_table_values


SEED = 2024
N_sims = 1000 # num simulations in a batch
N_AlgoRep = 50 # num algo repetitions (to take median of pvals), M = 50 / 100


pval_FCT = function (pvals) {
  Tstat = -2 * sum(log(pvals))
  1 - pchisq(Tstat, df = 2 * length(pvals))
}

Stouffer_comb = function (pvs, w) {
  pvs = pmin(pvs, 1 - 1e-4)
  pvs = pmax(1e-4, pvs)
  tstat = sum(qnorm(pvs) * w) / sqrt(sum(w^2))
  pv_c = pnorm(tstat)
  pv_c
}


###
ts_names = c("DiM", "logY", "logeps", "QiM", "rs5", "rs20", "eli_fu", "act_fu", "OLScoef", "OLSpval")

# OLS pval and coef
OLS_pval = vector("list", length(tau_grid))
OLS_coef = vector("list", length(tau_grid))

# FCT and Stouffer, 2 * median of repetitions
ts_pvals_FCT = replicate(6, replicate(length(tau_grid), list(), simplify = FALSE), simplify = FALSE)
ts_pvals_Stouffer = replicate(6, replicate(length(tau_grid), list(), simplify = FALSE), simplify = FALSE)


pb = txtProgressBar(min=0, max=length(tau_grid)*6, style=3)
for (i_tau in 1:length(tau_grid)) {
  tau = tau_grid[i_tau]
  
  path = paste0(
    "powersim_twice_median/",
    "simout_",
    "_SEED_", SEED,
    "_Nsims_", N_sims,
    "_NAlgoRep_", N_AlgoRep, "_",
    tau,
    ".RData"
  )
  if (!file.exists(path)) {
    cat("\ntau=", tau, "is missing\n")
    next
  }
  load(path)
  
  for (its in 1:6) {
    for (isimu in 1:length(pvals_simu)) {
      reptemp = pvals_simu[[isimu]][[1]] # take the rand test replications. [[2]] are OLS results
      reptemp_summ = sapply(
        reptemp,
        function (ll) { 
          # each ll is one rand test replication
          # DiM as test stat: [[1]]
          c(
            tryCatch({pval_FCT(ll[[its]])}, error=function(msg) {return (NaN)}), # FCT p-value
            tryCatch({Stouffer_comb(ll[[its]], ll[[8]])}, error=function(msg) {return (NaN)}), # Stouffer p-value
            tryCatch({anyNA(ll[[1]]) | (!is.numeric(ll[[1]]))}, error=function(msg) {return(1)}) # whether any of the 3 sub-pval is NA
          ) 
        }
      )
      
      ts_pvals_FCT[[its]][[i_tau]][[isimu]] = 2 * median(reptemp_summ[1, ]) # all the N_AlgoRep repetitions of p-values
      ts_pvals_Stouffer[[its]][[i_tau]][[isimu]] = 2 * median(reptemp_summ[2, ])
    }
    
    setTxtProgressBar(pb, (i_tau-1)*6 + its)
  }
  
  for (isimu in 1:length(pvals_simu)) {
    OLS_pval[[i_tau]] = c(OLS_pval[[i_tau]], pvals_simu[[isimu]][[2]]$OLS_logY_pval)
    OLS_coef[[i_tau]] = c(OLS_coef[[i_tau]], pvals_simu[[isimu]][[2]]$OLS_coef)
  }
  
}
close(pb)



alpha = 0.05

### FCT rejection --- Table A9, results for Fisher Combination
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
  mutate(rej = 100*rej) %>%
  pivot_wider(
    names_from = tau,   # Columns will be created based on the 'tau' values
    values_from = rej   # Values will come from the 'rej' column
  )

print(xtable::xtable(rejs_tests_pivoted, 
                     caption = paste0("Twice median, Nrep=", N_AlgoRep, ", Fisher"),
                     digits = 2),
      include.rownames = F)

cat('\n\n\n')


### Stouffer rejection --- Table A9, results for Stouffer Combination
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
  mutate(rej = 100*rej) %>%
  pivot_wider(
    names_from = tau,   # Columns will be created based on the 'tau' values
    values_from = rej   # Values will come from the 'rej' column
  )

print(xtable::xtable(rejs_tests_pivoted, 
                     caption = paste0("Twice median, Nrep=", N_AlgoRep, ", Stouffer"),
                     digits = 2),
      include.rownames = F)

cat('\n\n\n')


