rm(list = ls())
gc()


library(dplyr)
source("../functions/functions.R")
source("../functions/functions_stats.R")
source("../functions/functions_cliques.R")
source("../functions/functions_netsplit.R")



LEIDEN_PARAS_TYPE = as.numeric(commandArgs(trailingOnly = TRUE)) # Leiden algo para
cat("Current Leiden para:", LEIDEN_PARAS_TYPE, "\n")

# LEIDEN_PARAS_ALL = expand.grid(RES = c(1e-3, 1e-4), BETA = c(1e-1, 1e-2, 1e-3)) 


# generated from the Rimage from `Rimages_repetition.R`
load(paste0("netsplit0624/repetitions_imgtemp/image", LEIDEN_PARAS_TYPE, ".RData"))

select = dplyr::select

####################### conduct power simulation 

library(doParallel)
library(foreach)

nCores = as.numeric(Sys.getenv("SLURM_JOB_CPUS_PER_NODE"))
cl = makeCluster(nCores)
print(sprintf("%d slots were allocated", nCores))
registerDoParallel(cl)

num_rands = 2000

tau_grid = seq(-1, 1, by = 0.1)
gam_para = c(0.075, 3.6)


all_sims_out = list() # simulation outcomes


##############################################################################

library(lmtest)
library(sandwich)

for (i_tau in 1:length(tau_grid)) {
  
  tau = tau_grid[i_tau]
  
  pvals_simu = foreach(isimu = 1:num_rands, 
                       .packages = c("dplyr", "lmtest", "sandwich"),
                       .errorhandling = "remove") %dopar% 
    {
      
      # draw a new Zobs
      Zobs_id = sample(1:length(Z_all), 1)
      treat_ID_obs = Z_all[[Zobs_id]]
      W = get_exposure(treat_ID_obs, return_idx = T)
      
      # Outcome model: Y(Z, f) = Y0 * exp(- Z + tau * f * (1 - 0.5 * Z) )
      Y0 = rgamma(nrow(W), shape = gam_para[1], rate = gam_para[2])
      
      # exposure defined as # treated neighbors, but we group those [>=3]:
      exposure = W$total
      exposure[exposure >= 3] = 3
      
      exposure_active = exposure
      
      Yobs = Y0 * exp(- W$Tr + tau * exposure_active * (1 - 0.5 * W$Tr))
      
      
      ##################### regression based test ########################
      # log Y ~ 1 + Z + F + ZF
      OLSfit_logY_long = lm(log(Yobs) ~ W$Tr * exposure)
      OLSfit_logY_long = coeftest(OLSfit_logY_long, vcov = vcovHC(OLSfit_logY_long, type = "HC0"))
      OLSpval_logY_long = pnorm(OLSfit_logY_long["exposure", "t value"], lower.tail = FALSE) # one-sided p-value
      OLSpval_coef = OLSfit_logY_long["exposure", "Estimate"]
      
      
      #################### randomization test (step 4) ###################
      focal_units = c()
      focal_assigns = c()
      
      pvals_DiM = c()
      pvals_logeps = c()
      pvals_logY = c()
      pvals_QiM = c()
      pvals_rs5 = c()
      pvals_rs20 = c()
      
      for (iH in 1:length(exp_contrasts_lists)) {
        
        exp_contrasts = exp_contrasts_lists[[iH]]
        subnet = unit_assignedH %>% filter(unit_Hassign == iH) %>% pull(objectid)
        
        subclique = decomps_all[[iH]]
        subclique = find_clique(subclique, Zobs_id)
        Zobs_id_cliqueidx = which(Zobs_id == colnames(subclique))
        
        Ysub = Yobs[match(subnet, W$objectid)] # first match to subnet
        Ysub = Ysub[as.numeric(rownames(subclique))] # then select focal units
        
        focal_units[iH] = nrow(subclique)
        focal_assigns[iH] = ncol(subclique)
        
        # reorder subclique so that Zobs is at the first column
        all_exps = subclique
        all_exps[, c(1, Zobs_id_cliqueidx)] = all_exps[, c(Zobs_id_cliqueidx, 1)]
        all_exps = (all_exps == 1) * 1 # binarize to 0/1
        
        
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
                      focal_units, 
                      focal_assigns,
                      OLSpval_coef, OLSpval_logY_long)
      
      outpvals
      
    }
  
  all_sims_out[[i_tau]] = pvals_simu
  
  DiMpower = mean(sapply(pvals_simu, function (ll) {pval_FCT(ll[[1]])}) <= 0.05, na.rm=T)
  numNA = sum(is.na(sapply(pvals_simu, function (ll) {pval_FCT(ll[[1]])})))
  
  cat(format(Sys.time(), "%b %d %X"), "current tau =", tau, 
      "power =", round(DiMpower, 3), "numNA =", numNA, "totsim =", length(pvals_simu),
      '... \n')
  
  
  filedir = "powersim"
  if (!dir.exists(filedir)) {dir.create(filedir)}
  
  save(list = c("tau_grid", "all_sims_out"),
       file = paste0(
         "powersim/",
         "simout_",
         LEIDEN_PARAS_TYPE,
         ".RData"
       ))
  
}


################################################################################
rm(list=ls())
gc()


library(ggplot2)
library(dplyr)
library(patchwork)
library(tidyr)

# alpha = as.numeric(commandArgs(trailingOnly = TRUE))
alpha = 0.05
cat("alpha = ", alpha, "\n")

GEN_PLOT = FALSE
GEN_PLOT_png = TRUE
PLOT_OLS = FALSE
TEST_STAT_SELECT = c(1, 5, 6)

Stouffer_comb = function (pvs, w) {
  pvs = pmin(pvs, 1 - 1e-4)
  pvs = pmax(1e-4, pvs)
  tstat = sum(qnorm(pvs) * w) / sqrt(sum(w^2))
  pv_c = pnorm(tstat)
  pv_c
}


LEIDEN_PARAS_ALL = expand.grid(RES = c(1e-3, 1e-4), BETA = c(1e-1, 1e-2, 1e-3)) 

for (LEIDEN_PARAS_TYPE in 1:nrow(LEIDEN_PARAS_ALL)) {
  
  load(paste0("powersim/simout_",LEIDEN_PARAS_TYPE-1, ".RData"))
  
  PLOT_SAVE_DIR = glue::glue("powerplots/Leiden_10k/LEIDEN_TYPE{LEIDEN_PARAS_TYPE}")
  if (!file.exists(PLOT_SAVE_DIR)) {
    dir.create(PLOT_SAVE_DIR, recursive = TRUE)
  }
  
  tau_grid_label = tau_grid
  tau_grid_label[seq(2, 20, 2)] = ""
  
  ts_names = c("DiM", "logY", "logeps", "QiM", "rs5", "rs20", "fus", "fas", "OLScoef", "OLSpval")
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
        # stouffer weighted by # focal units
        Stouffer_temp[[itau]][[irep]] = Stouffer_comb(ts_pvals[[its]][[itau]][[irep]], ts_pvals[[8]][[itau]][[irep]])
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
  
  
  ### plot FCT rejection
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
  
  if (PLOT_OLS) {
    rejs_tests = rbind(
      rejs_tests, 
      data.frame(tstat = "OLS", 
                 tau = tau_grid,
                 color_used = color_lists[its],
                 rej =  unlist(lapply(OLS_pval, function (pvals) {mean(pvals <= alpha, na.rm=T)})))
    )
  }
  
  rejs_tests1 = rejs_tests %>% filter(round(tau, 3) %in% c(-0.5, 0, 0.2, 0.5, 1))
  rejs_tests1 = rejs_tests1[, c("tstat", "tau", "rej")]
  rejs_tests_pivoted = rejs_tests1 %>%
    mutate(rej = 100*rej) %>%
    pivot_wider(
      names_from = tau,   # Columns will be created based on the 'tau' values
      values_from = rej   # Values will come from the 'rej' column
    )
  
  print(xtable::xtable(rejs_tests_pivoted %>% filter(tstat == "DiM"), 
                       caption =
                         paste0("Leiden type=",paste(LEIDEN_PARAS_ALL[LEIDEN_PARAS_TYPE, ], collapse=", ")," Fisher combination"), 
                       digits = 2),
        include.rownames = F)
  
  cat('\n\n\n')
  
  rejs_tests = rejs_tests %>% group_by(tstat)
  rejs_tests$tstat = factor(rejs_tests$tstat, levels = c("DiM", "rs5", "rs20", "OLS"))
  
  rejs_tests = rejs_tests %>% filter(tau > -0.7 & tau < 0.7)
  
  plot_rejs = ggplot(rejs_tests, aes(x = tau_grid)) + 
    geom_line(aes(x = tau, y = rej, color = tstat, linetype = tstat)) + 
    geom_point(aes(x = tau, y = rej, color = tstat, shape = tstat), size = 2) + 
    theme_bw() + 
    labs(title = bquote("FCT Rejections at" ~ alpha ~ "=" ~ .(alpha)), x = expression(tau), y = "rejection") +
    scale_x_continuous(breaks = tau_grid, labels = tau_grid_label) + 
    scale_y_continuous(breaks = sort(c(seq(0, 1, 0.2), alpha)), labels = sort(c(seq(0, 1, 0.2), alpha)), limits = c(0, 1)) + 
    geom_hline(yintercept = alpha, linetype = "dotted", color = "black") + 
    # scale_color_manual(name = "Lines", guide = "legend",
    #                    values = setNames(color_lists, c(ts_names[1:6], "OLS"))) +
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
    ggsave(glue::glue("{PLOT_SAVE_DIR}/FCT_alpha{alpha}.pdf"),
           plot = plot_rejs, width = 6, height = 6)
  }
  
  if (GEN_PLOT_png) {
    ggsave(glue::glue("{PLOT_SAVE_DIR}/FCT_alpha{alpha}.png"),
           plot = plot_rejs, device = 'png', width = 6, height = 6)
  }
  
  
  ### plot Stouffer rejection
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
  
  if (PLOT_OLS) {
    rejs_tests = rbind(
      rejs_tests, 
      data.frame(tstat = "OLS", 
                 tau = tau_grid,
                 color_used = color_lists[its],
                 rej =  unlist(lapply(OLS_pval, function (pvals) {mean(pvals <= alpha, na.rm=T)})))
    )
  }
  
  rejs_tests = rejs_tests %>% group_by(tstat)
  rejs_tests$tstat = factor(rejs_tests$tstat, levels = c("DiM", "rs5", "rs20", "OLS"))
  
  rejs_tests = rejs_tests %>% filter(tau > -0.7 & tau < 0.7)
  
  plot_rejs = ggplot(rejs_tests, aes(x = tau_grid)) + 
    geom_line(aes(x = tau, y = rej, color = tstat, linetype = tstat)) + 
    geom_point(aes(x = tau, y = rej, color = tstat, shape = tstat), size = 2) + 
    theme_bw() + 
    labs(title = bquote("Stouffer Rejections at" ~ alpha ~ "=" ~ .(alpha)), x = expression(tau), y = "rejection") +
    scale_x_continuous(breaks = tau_grid, labels = tau_grid_label) + 
    scale_y_continuous(breaks = sort(c(seq(0, 1, 0.2), alpha)), labels = sort(c(seq(0, 1, 0.2), alpha)), limits = c(0, 1)) + 
    geom_hline(yintercept = alpha, linetype = "dotted", color = "black") + 
    # scale_color_manual(name = "Lines", guide = "legend",
    #                    values = setNames(color_lists, c(ts_names[1:6], "OLS"))) +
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
    ggsave(glue::glue("{PLOT_SAVE_DIR}/Stouffer_alpha{alpha}.pdf"),
           plot = plot_rejs, width = 6, height = 6)
  }
  
  if (GEN_PLOT_png) {
    ggsave(glue::glue("{PLOT_SAVE_DIR}/Stouffer_alpha{alpha}.png"),
           plot = plot_rejs, device = 'png', width = 6, height = 6)
  }
  
  
  
  ### plot individual rejection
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
      labs(title = bquote(H[0*.(ih)] ~ "Rejections at" ~ alpha ~ "=" ~ .(alpha)), x = expression(tau), y = "rejection") +
      scale_x_continuous(breaks = tau_grid, labels = tau_grid_label) + 
      scale_y_continuous(breaks = sort(c(seq(0, 1, 0.2), alpha)), labels = sort(c(seq(0, 1, 0.2), alpha)), limits = c(0, 1)) + 
      geom_hline(yintercept = alpha, linetype = "dotted", color = "black") + 
      # scale_color_manual(name = "Lines", guide = "legend",
      #                    values = setNames(color_lists[1:6], c(ts_names[1:6]))) +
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
    ggsave(glue::glue("{PLOT_SAVE_DIR}/3H_rej_alpha{alpha}.pdf"),
           plot = rejs_all_layoutplot, width = 18, height = 6)
  }
  
  if (GEN_PLOT_png) {
    ggsave(glue::glue("{PLOT_SAVE_DIR}/3H_rej_alpha{alpha}.png"),
           plot = rejs_all_layoutplot, device = 'png', width = 18, height = 6)
  }
  
  
}



