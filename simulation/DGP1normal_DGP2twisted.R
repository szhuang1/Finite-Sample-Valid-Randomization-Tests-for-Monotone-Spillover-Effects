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
set.seed(2024)

paras = expand.grid("outmod" = c("mono", "twisted"), # "mono": DGP1; "twisted": DGP2
                    stringsAsFactors = F)


args = commandArgs(trailingOnly = TRUE) # get the model to use
all_para = paras[as.numeric(args), ]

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

tau_grid = seq(-1, 1, by = 0.1)
all_sims_out = list() # simulation outcomes


################################################################################

library(lmtest)
library(sandwich)

for (i_tau in 1:length(tau_grid)) {
  
  tau = tau_grid[i_tau]
  
  
  pvals_simu = foreach(isimu = 1:2000, 
                       .packages = c("dplyr", "lmtest", "sandwich"),
                       .errorhandling = "remove") %dopar% 
    {
      
      ############################## realized treatment, draw a new Zobs, and outcome
      treatID_rand = medellin_hs[rbinom(nrow(medellin_hs), 1, medellin_hs$pTreat) == 1, "objectid"]
      W = get_exposure(treatID_rand, return_idx = T)
      
      # Outcome model: Y(Z, f) = Y0 * exp(- Z + tau * f * (1 - 0.5 * Z) )
      Y0 = rgamma(nrow(W), shape = gam_para[1], rate = gam_para[2])
      
      # exposure defined as # treated neighbors, but we group those [>=3]:
      exposure = W$total
      exposure[exposure >= 3] = 3
      
      # the actual model
      if (all_para$outmod == "mono") {
        exposure_active = exposure
      } else if (all_para$outmod == "twisted") {
        exposure_active = exposure
        exposure_active[exposure_active == 1] = -1 
      }
      
      Yobs = Y0 * exp(- W$Tr + tau * exposure_active * (1 - 0.5 * W$Tr))
      
      
      ##################### regression based test ########################
      # log Y ~ 1 + Z + F + ZF
      OLSfit_logY_long = lm(log(Yobs) ~ W$Tr * exposure)
      OLSfit_logY_long = coeftest(OLSfit_logY_long, vcov = vcovHC(OLSfit_logY_long, type = "HC0"))
      OLSpval_logY_long = pnorm(OLSfit_logY_long["exposure", "t value"], lower.tail = FALSE) # one-sided p-value
      OLSpval_coef = OLSfit_logY_long["exposure", "Estimate"]
      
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
                      sapply(focal_units_active_lists, length),
                      OLSpval_coef, OLSpval_logY_long)
      

      outpvals
      
    }
  
  all_sims_out[[i_tau]] = pvals_simu
  
  DiMpower = mean(sapply(pvals_simu, function (ll) {pval_FCT(ll[[1]])}) <= 0.05, na.rm=T)
  numNA = sum(is.na(sapply(pvals_simu, function (ll) {pval_FCT(ll[[1]])})))
  
  cat(format(Sys.time(), "%b %d %X"), "current tau =", tau, 
      "power =", round(DiMpower, 3), "numNA =", numNA, "totsim =", length(pvals_simu),
      '... \n')
  
}


filedir = "powersim_twisted"
if (!dir.exists(filedir)) {dir.create(filedir)}

save(list = c("tau_grid", "all_sims_out"),
     file = paste0(
       "powersim_twisted/",
       "simout_",
       paste(all_para, collapse = "_"),
       ".RData"
     ))




################################### summary ###############################
rm(list=ls())
gc()


library(ggplot2)
library(dplyr)
library(patchwork)


GEN_PLOT = FALSE
GEN_PLOT_png = FALSE
TEST_STAT_SELECT = c(1, 5, 6)


paras = expand.grid("outmod" = c("mono", "twisted"), # "mono": DGP1; "twisted": DGP2
                    stringsAsFactors = F)

Stouffer_comb = function (pvs, w, truneps = 1e-4) {
  pvs = pmin(pvs, 1 - truneps)
  pvs = pmax(truneps, pvs)
  tstat = sum(qnorm(pvs) * w) / sqrt(sum(w^2))
  pv_c = pnorm(tstat)
  pv_c
}

# load num_units_all: E[#{i: wi \in w_{H0k}}] for Stouffer combination
#  run the `Stouffer_numExpunits.R` in the same dir to get this number
load("Expected_num_units_exposures.RData")
Exp_num_units_exposures = colMeans(num_units_all)

for (args in 1:2) {
  
  all_para = paras[as.numeric(args), ]
  
  ### outcome model
  
  gam_para = c(0.075, 3.6)
  minsize_ls = c(100, 100, Inf)
  
  load(paste0(
    "powersim_twisted/",
    "simout_",
    paste(all_para, collapse = "_"),
    ".RData"
  ))
  
  cat("current para:",
      "Gamma:", paste(gam_para, collapse = ", "), "||",
      "outcome:", all_para, "||",
      "minsize:", minsize_ls,
      "\n")
  
  tau_grid_label = tau_grid
  tau_grid_label[seq(2, 20, 2)] = ""
  
  ts_names = c("DiM", "logY", "logeps", "QiM", "rs5", "rs20", "eli_fu", "act_fu", "OLScoef", "OLSpval")
  ts_pvals = vector("list", 8)
  ts_pvals_FCT = vector("list", 8)
  
  for (its in 1:8) {
    ts_pvals[[its]] = vector("list", length(tau_grid))
    for (itau in 1:length(tau_grid)) {
      ts_pvals[[its]][[itau]] = lapply(all_sims_out[[itau]], function (pv) {pv[[its]]})
    }
    ts_pvals_FCT[[its]] = lapply(ts_pvals[[its]], function (pval_tau) {
      lapply(pval_tau, function (pvals) {
        Tstat = -2 * sum(log(pvals))
        1 - pchisq(Tstat, df = 2 * 3)
      })
    })
  }
  
  ts_pvals_Stouffer = vector("list", 6) # only the first 6 are test stats
  for (its in 1:6) {
    
    Stouffer_temp = vector("list", length(tau_grid))
    
    for (itau in 1:length(tau_grid)) {
      for (irep in 1:length(ts_pvals[[its]][[itau]])) {
        Stouffer_temp[[itau]][[irep]] = Stouffer_comb(ts_pvals[[its]][[itau]][[irep]], Exp_num_units_exposures)
      }
    }
    
    ts_pvals_Stouffer[[its]] = Stouffer_temp
    
  }
  
  # OLS pval
  OLS_pval = vector("list", length(tau_grid))
  OLS_coef = vector("list", length(tau_grid))
  for (itau in 1:length(tau_grid)) {
    OLS_pval[[itau]] = sapply(all_sims_out[[itau]], function (simout) {simout[[10]]})
    OLS_coef[[itau]] = sapply(all_sims_out[[itau]], function (simout) {simout[[9]]})
  }
  
  
  alpha = 0.05
  
  ### plot FCT rejection --- for DGP2 used in Figure A1 (top panel left)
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
  
  rejs_tests = rejs_tests %>% group_by(tstat)
  rejs_tests$tstat = factor(rejs_tests$tstat, levels = c("DiM", "rs5", "rs20", "OLS"))
  
  rejs_tests = rejs_tests %>% filter(tau > -0.7 & tau < 0.7)
  
  # print the rejections --- Table 1
  cat("FCT rejections \n")
  for (TS_NAME in c("DiM", "rs5", "rs20", "OLS")) {
    tt = rejs_tests %>% 
      filter(round(tau, 3) %in% c(-0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.5)) %>%
      filter(tstat == TS_NAME) %>% pull(rej)
    cat(TS_NAME, "&", paste(format(tt * 100, nsmall=2), collapse = " & "), "\n")
  }
  
  
  plot_rejs = ggplot(rejs_tests, aes(x = tau_grid)) + 
    geom_line(aes(x = tau, y = rej, color = tstat, linetype = tstat)) + 
    geom_point(aes(x = tau, y = rej, color = tstat, shape = tstat), size = 2) + 
    theme_bw() + 
    labs(title = expression("FCT Rejections at" ~ alpha ~ "= 0.05"), x = expression(tau), y = "rejection") +
    scale_x_continuous(breaks = tau_grid, labels = tau_grid_label) + 
    scale_y_continuous(breaks = sort(c(seq(0, 1, 0.2), alpha)), labels = sort(c(seq(0, 1, 0.2), alpha)), limits = c(0, 1)) + 
    geom_hline(yintercept = alpha, linetype = "dotted", color = "black") + 
    theme(plot.title = element_text(hjust = 0.5, size = 24),
          legend.position = c(0.1, 0.7), 
          legend.title = element_blank(),
          legend.text=element_text(size= 20),
          axis.title = element_text(size = 18),
          axis.text.x = element_text(size = 18),
          axis.text.y = element_text(size = 18),
          legend.background = element_rect(fill = "transparent"))
  
  plot_rejs
  
  if (GEN_PLOT) {
    ggsave(glue::glue("powersim_twisted/powerplots_StoufferEexps/FCTminsize2_outmod{all_para}.pdf"),
           plot = plot_rejs, width = 6, height = 6)
  }
  
  if (GEN_PLOT_png) {
    ggsave(glue::glue("powersim_twisted/powerplots_StoufferEexps/FCTminsize2_outmod{all_para}.png"),
           plot = plot_rejs, device = "png", width = 6, height = 6)
  }
  
  
  ### plot Stouffer rejection --- for DGP2 used in Figure A1 (top panel right)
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
  
  rejs_tests = rejs_tests %>% group_by(tstat)
  rejs_tests$tstat = factor(rejs_tests$tstat, levels = c("DiM", "rs5", "rs20", "OLS"))
  
  rejs_tests = rejs_tests %>% filter(tau > -0.7 & tau < 0.7)
  
  
  # print the rejections --- Table 1
  cat("Stouffer rejections \n")
  for (TS_NAME in c("DiM", "rs5", "rs20", "OLS")) {
    tt = rejs_tests %>% 
      filter(round(tau, 3) %in% c(-0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.5)) %>%
      filter(tstat == TS_NAME) %>% pull(rej)
    cat(TS_NAME, "&", paste(format(tt * 100, nsmall=2), collapse = " & "), "\n")
  }
  
  plot_rejs = ggplot(rejs_tests, aes(x = tau_grid)) + 
    geom_line(aes(x = tau, y = rej, color = tstat, linetype = tstat)) + 
    geom_point(aes(x = tau, y = rej, color = tstat, shape = tstat), size = 2) + 
    theme_bw() + 
    labs(title = expression("Stouffer Rejections at" ~ alpha ~ "= 0.05"), x = expression(tau), y = "rejection") +
    scale_x_continuous(breaks = tau_grid, labels = tau_grid_label) + 
    scale_y_continuous(breaks = sort(c(seq(0, 1, 0.2), alpha)), labels = sort(c(seq(0, 1, 0.2), alpha)), limits = c(0, 1)) + 
    geom_hline(yintercept = alpha, linetype = "dotted", color = "black") + 
    theme(plot.title = element_text(hjust = 0.5, size = 24),
          legend.position = c(0.1, 0.7), 
          legend.title = element_blank(),
          legend.text=element_text(size= 20),
          axis.title = element_text(size = 18),
          axis.text.x = element_text(size = 18),
          axis.text.y = element_text(size = 18),
          legend.background = element_rect(fill = "transparent"))
  
  plot_rejs
  
  if (GEN_PLOT) {
    ggsave(glue::glue("powersim_twisted/powerplots_StoufferEexps/Stoufferminsize2_outmod{all_para}.pdf"),
           plot = plot_rejs, width = 6, height = 6)
  }
  
  if (GEN_PLOT_png) {
    ggsave(glue::glue("powersim_twisted/powerplots_StoufferEexps/Stoufferminsize2_outmod{all_para}.png"),
           plot = plot_rejs, device = "png", width = 6, height = 6)
  }
  
  
  
  ### plot individual rejection --- for DGP2 used in Figure A1 (bottom three plots)
  color_lists = palette.colors(n = 7,palette = "R4")
  rejs_all_layout = c()
  for (ih in 1:3) {
    
    rejs_tests_ih = c()
    for (its in (1:6)[TEST_STAT_SELECT]) {
      
      rejs_ts_i = rep(0, length(tau_grid))
      for (itau in 1:length(tau_grid)) {
        rejs_ts_i[itau] = mean(unlist(lapply(ts_pvals[[its]][[itau]], function (pvs) {pvs[[ih]] <= alpha})), na.rm=T)
      }
      rejs_tests_ih = rbind(
        rejs_tests_ih,
        data.frame(tstat = ts_names[its], 
                   tau = tau_grid,
                   color_used = color_lists[its],
                   rej = rejs_ts_i)
      )
    }
    
    rejs_tests_ih = rejs_tests_ih %>% group_by(tstat)
    rejs_tests_ih$tstat = factor(rejs_tests_ih$tstat, levels = c("DiM", "rs5", "rs20", "OLS"))
    
    rejs_tests_ih = rejs_tests_ih %>% filter(tau > -0.7 & tau < 0.7)
    
    plot_rejs = ggplot(rejs_tests_ih, aes(x = tau_grid)) + 
      geom_line(aes(x = tau, y = rej, color = tstat, linetype = tstat)) + 
      geom_point(aes(x = tau, y = rej, color = tstat, shape = tstat), size = 2) + 
      theme_bw() + 
      labs(title = bquote(H[0*.(ih)] ~ "Rejections at" ~ alpha ~ "= 0.05"), x = expression(tau), y = "rejection") +
      scale_x_continuous(breaks = tau_grid, labels = tau_grid_label) + 
      scale_y_continuous(breaks = sort(c(seq(0, 1, 0.2), alpha)), labels = sort(c(seq(0, 1, 0.2), alpha)), limits = c(0, 1)) + 
      geom_hline(yintercept = alpha, linetype = "dotted", color = "black") + 
      theme(plot.title = element_text(hjust = 0.5, size = 24),
            legend.position = c(0.1, 0.7), 
            legend.title = element_blank(),
            legend.text=element_text(size= 20),
            axis.title = element_text(size = 18),
            axis.text.x = element_text(size = 18),
            axis.text.y = element_text(size = 18),
            legend.background = element_rect(fill = "transparent"))
    
    rejs_all_layout[[ih]] = plot_rejs
    
    
  }
  
  rejs_all_layoutplot = rejs_all_layout[[1]] + rejs_all_layout[[2]] + rejs_all_layout[[3]]
  
  if (GEN_PLOT) {
    ggsave(glue::glue("powersim_twisted/powerplots_StoufferEexps/3H_minsize2_outmod{all_para}.pdf"),
           plot = rejs_all_layoutplot, width = 18, height = 6)
  }
  
  if (GEN_PLOT_png) {
    ggsave(glue::glue("powersim_twisted/powerplots_StoufferEexps/3H_minsize2_outmod{all_para}.png"),
           plot = rejs_all_layoutplot, device = "png", width = 18, height = 6)
  }
  
}



