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

minsize_ls = c(60, 80, 100, 120, Inf) # all eligible focal units for H1 will be realized, so smaller minsize
exp_contrasts_lists = list(
  H1 = list(f1 = 0, f2 = 1),
  H2 = list(f1 = 1, f2 = 2),
  H3 = list(f1 = 2, f2 = 3),
  H4 = list(f1 = 3, f2 = 4),
  H5 = list(f1 = 4, f2 = 5:40)
)

library(doParallel)
library(foreach)

nCores = as.numeric(Sys.getenv("SLURM_JOB_CPUS_PER_NODE"))
if (is.na(nCores)) {nCores = 1}
cl = makeCluster(nCores)
print(sprintf("%d slots were allocated", nCores))
registerDoParallel(cl)


############################## eligible focal units
# realized treatment
W = get_exposure(medellin[medellin$Tr == 1, "objectid"], return_idx = T)

all_actual = foreach(isimu = 1:2000, 
                     .packages = c("dplyr"),
                     .errorhandling = "remove") %dopar% 
  {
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
    

    # 5. characteristics of streets
    
    ## each of the three hypotheses
    summ_all = c()
    for (i_Hypo in 1:length(exp_contrasts_lists)) {
      
      exps_rand = exp_rands_lists[[i_Hypo]]
      sub_ids = exps_rand$objid
      
      features = medellin %>% filter(objectid %in% sub_ids) %>%
        select(homicidio, homicidio_14, lesiones, lesiones_14, hpersonas, hpersonas_14, hcarros, hcarros_14, hmotos, hmotos_14, crimeindex, crimeindex_14,
               near_comunitario, near_educacion, near_justicia, near_transporte, near_institucional, 
               near_recreacion, near_salud, near_policia, near_religioso, length, q_seg_count, q_hs_count)
      
      summ = apply(features, 2, function (df) {c(mean(df), median(df), sd(df))})
      rownames(summ) = c("mean", "median", "sd")
      
      summ_all[[i_Hypo]] = summ
    }
    
    ## overall 
    sub_ids = unlist(lapply(exp_rands_lists, function (lll) {lll$objid}))
    features = medellin %>% filter(objectid %in% sub_ids) %>%
      select(homicidio, homicidio_14, lesiones, lesiones_14, hpersonas, hpersonas_14, hcarros, hcarros_14, hmotos, hmotos_14, crimeindex, crimeindex_14,
             near_comunitario, near_educacion, near_justicia, near_transporte, near_institucional, 
             near_recreacion, near_salud, near_policia, near_religioso, length, q_seg_count, q_hs_count)
    
    summ = apply(features, 2, function (df) {c(mean(df), median(df), sd(df))})
    rownames(summ) = c("mean", "median", "sd")
    
    summ_all[["overall"]] = summ
    
    list(testall_lst = testall_lst, summ_all = summ_all)
    
    
  }


filedir = "actual_data"
if (!dir.exists(filedir)) {dir.create(filedir)}

save(list = c("all_actual"),
     file = paste0(
       "actual_data/",
       "minsizels_",
       paste(minsize_ls, collapse = "_"),
       "_DiMrs520_basedeltarawres_5H",
       ".RData"
     ))


####################################################################################################
rm(list=ls())
gc()

library(dplyr)
library(ggplot2)
library(patchwork)

GEN_PLOT = FALSE
GEN_PLOT_png = FALSE
minsize_ls = c(60, 80, 100, 120, Inf) # all eligible focal units for H1 will be realized, so smaller minsize
nH = 5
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

exp_contrasts_lists = list(
  H1 = list(f1 = 0, f2 = 1),
  H2 = list(f1 = 1, f2 = 2),
  H3 = list(f1 = 2, f2 = 3),
  H4 = list(f1 = 3, f2 = 4),
  H5 = list(f1 = 4, f2 = 5:40)
)
load(paste0(
  "actual_data/",
  "minsizels_",
  paste(minsize_ls, collapse = "_"),
  "_DiMrs520_basedeltarawres_5H",
  ".RData"
))


#### histograms of eligible and active fu --- Figure A11
eli_fus = c()
active_fus = c()
fu_hist_all = c()

for (ih in 1:nH) {
  
  fus = data.frame(
    eli = unlist(lapply(all_actual, function (testall) {testall$testall_lst$crimeindex[ih, 14]})),
    act = unlist(lapply(all_actual, function (testall) {testall$testall_lst$crimeindex[ih, 15]}))
  )
  
  fu_hist = ggplot(fus) + 
    theme_bw() + 
    geom_histogram(aes(x = eli, fill = "eligible fu"), alpha = 0.5, bins = 30) +
    geom_histogram(aes(x = act, fill = "active fu") , alpha = 0.5, bins = 30) + 
    labs(x = "# Focal units", y = "Frequency") +
    ggtitle(bquote("Hist of focal units for" ~ H[0*.(ih)])) + 
    theme(plot.title = element_text(hjust = 0.5, size = 28),
          legend.position = c(0.2, 0.75), 
          legend.title = element_blank(),
          legend.text=element_text(size= 20),
          axis.title = element_text(size = 20),
          axis.text = element_text(size = 20),
          legend.background = element_rect(fill = "transparent"))
  
  
  fu_hist_all[[ih]] = fu_hist
  
  
}

fu_hist_all_layout = fu_hist_all[[1]] + fu_hist_all[[2]] + fu_hist_all[[3]] + fu_hist_all[[4]] + fu_hist_all[[5]]


filedir = "actual_data/5Hggplot2"
if (!dir.exists(filedir)) {dir.create(filedir)}

if (GEN_PLOT) { ggsave(glue::glue("actual_data/5Hggplot2/5H_fus.pdf"), plot = fu_hist_all_layout, width = 18, height = 6) }
if (GEN_PLOT_png) { ggsave(glue::glue("actual_data/5Hggplot2/5H_fus.png"), plot = fu_hist_all_layout, device = "png", width = 18, height = 12) }


#### p values of monotone null, combined and individual.
outcome_lst = c("homicidio", "lesiones", "hpersonas", "hcarros", "hmotos", "crimeindex")
outcome_lst_names = c("homicides", "assault", "robbery", "car theft", "moto theft", "crime index")
tstat_lst_names = c("DiM", "rs5", "rs20")


med_pval_tab = expand.grid("Hypothesis" = 1:(nH+1), "test stat" = tstat_lst_names)
med_pval_tab[outcome_lst_names] = 0

labxpv = seq(0, 1, by = 0.05)
labxpv[c(1, 3:20)] = ""


for (i_outcome in 1:length(outcome_lst)) {
  outcome_pvals = vector("list", length = 3) # H01, H02, H03, H monotone, 1 x 4 for each outcome, then 3 cols for test stat
  outcome = outcome_lst[i_outcome]
  outcome_name = outcome_lst_names[i_outcome]
  
  for (i_ts in 1:3) {
    
    ts_name = tstat_lst_names[i_ts]
    
    for (i_h in 1:(nH+1)) {
      
      pvals = data.frame(pvals = unlist(lapply(all_actual, function (testall) {testall$testall_lst[[outcome]][i_h, Outcomeadj + i_ts]})))
      
      med_pval_tab[med_pval_tab$Hypothesis == i_h & med_pval_tab$`test stat` == ts_name, outcome_name] = 
        round(2 * median(pvals$pvals), 4)
      
      if (i_h == nH+1) {
        plttitle = bquote(atop(.(outcome_name) ~ .(ts_name) ~ H[0] ~ "FCT", "2 med(pval) =" ~ .(round(2*median(pvals$pvals), 3))))
      } else {
        plttitle = bquote(atop(.(outcome_name) ~ .(ts_name) ~ H[0*.(i_h)], "2 med(pval) =" ~ .(round(2*median(pvals$pvals), 3))))
        
      }
      
      # plttitle = ifelse(i_h == 4, 
      #                   glue::glue("{outcome_name} {ts_name} H0 FCT\n 2 med(pval) = {round(2*median(pvals$pvals), 3)}"), 
      #                   glue::glue("{outcome_name} {ts_name} H0{i_h}\n 2 med(pval) = {round(2*median(pvals$pvals), 3)}"))
      
      pvals_dist = ggplot(pvals, aes(x = pvals)) + 
        theme_bw() + 
        geom_histogram(color = "darkblue", fill = "lightblue", binwidth = 0.05) + 
        labs(x = "p values", y = "Frequency") +
        scale_x_continuous(breaks = seq(0, 1, by = 0.05), labels = labxpv) + 
        ggtitle(plttitle) + 
        theme(plot.title = element_text(hjust = 0.5, size = 16),
              axis.title = element_text(size = 20),
              axis.text.x = element_text(size = 15)) + 
        coord_cartesian(xlim = c(0, 1))
      outcome_pvals[[i_ts]][[i_h]] = pvals_dist
    }
    
  }
  
  outcome_pvals_layout = 
    outcome_pvals[[1]][[1]] + outcome_pvals[[1]][[2]] + outcome_pvals[[1]][[3]] + outcome_pvals[[1]][[4]] + outcome_pvals[[1]][[5]] + outcome_pvals[[1]][[6]] + 
    outcome_pvals[[2]][[1]] + outcome_pvals[[2]][[2]] + outcome_pvals[[2]][[3]] + outcome_pvals[[2]][[4]] + outcome_pvals[[2]][[5]] + outcome_pvals[[2]][[6]] + 
    outcome_pvals[[3]][[1]] + outcome_pvals[[3]][[2]] + outcome_pvals[[3]][[3]] + outcome_pvals[[3]][[4]] + outcome_pvals[[3]][[5]] + outcome_pvals[[3]][[6]]
  outcome_pvals_layout = outcome_pvals_layout + plot_layout(nrow = 3, ncol = 6, byrow = T)
  if (GEN_PLOT) {
    ggsave(glue::glue("actual_data/5Hggplot2/{outcome}_{Outcomeadjname}.pdf"), plot = outcome_pvals_layout, width = 18, height = 12)
  }
  if (GEN_PLOT_png) {
    ggsave(glue::glue("actual_data/5Hggplot2/{outcome}_{Outcomeadjname}.png"), plot = outcome_pvals_layout, device = "png", width = 18, height = 12)
    
  }
  
}

#### twice-median p-values --- Table A13
med_pval_tab$Hypothesis = rep(c(paste("H0", 1:nH, sep = ""), "H0 FCT"), length(tstat_lst_names))
print(xtable::xtable(med_pval_tab, caption = paste0("Twice the median of $p$-values across repetitions. nH=", nH, ", outcomeadj=", Outcomeadjname), digits = 4), include.rownames = F)


# \begin{table}[ht]
# \centering
# \begin{tabular}{llrrrrrr}
# \hline
# Hypothesis & test stat & homicides & assault & robbery & car theft & moto theft & crime index \\ 
# \hline
# H01 & DiM & 0.2559 & 0.3885 & 1.4425 & 0.2190 & 0.5819 & 0.1750 \\ 
# H02 & DiM & 1.7962 & 0.1744 & 0.4449 & 0.4027 & 0.7315 & 0.8566 \\ 
# H03 & DiM & 1.2304 & 0.7407 & 0.3919 & 0.3747 & 0.8376 & 0.5235 \\ 
# H04 & DiM & 1.1424 & 1.1740 & 0.4782 & 0.9213 & 0.5259 & 0.5455 \\ 
# H05 & DiM & 1.1852 & 1.1622 & 1.3965 & 1.2170 & 1.2034 & 1.3709 \\ 
# H0 FCT & DiM & 1.0546 & 0.3616 & 0.5379 & 0.2351 & 0.6006 & 0.3128 \\ 
# H01 & rs5 & 0.0860 & 0.0856 & 0.1118 & 0.0928 & 0.0996 & 0.0988 \\ 
# H02 & rs5 & 0.1438 & 0.1046 & 0.1392 & 0.1372 & 0.1252 & 0.1308 \\ 
# H03 & rs5 & 0.3763 & 0.3609 & 0.2875 & 0.3297 & 0.3349 & 0.3693 \\ 
# H04 & rs5 & 1.0216 & 1.2274 & 1.0192 & 1.0564 & 0.9492 & 0.9618 \\ 
# H05 & rs5 & 0.8530 & 0.8204 & 1.0296 & 0.8250 & 0.8656 & 0.9980 \\ 
# H0 FCT & rs5 & 0.0580 & 0.0523 & 0.0590 & 0.0526 & 0.0517 & 0.0610 \\ 
# H01 & rs20 & 0.0748 & 0.0776 & 0.2272 & 0.1224 & 0.1902 & 0.1784 \\ 
# H02 & rs20 & 0.1936 & 0.0872 & 0.2613 & 0.2426 & 0.1754 & 0.2509 \\ 
# H03 & rs20 & 0.4795 & 0.4223 & 0.3131 & 0.3913 & 0.4269 & 0.4421 \\ 
# H04 & rs20 & 0.9496 & 1.4525 & 1.1354 & 1.1928 & 0.9202 & 0.9762 \\ 
# H05 & rs20 & 0.8760 & 0.8258 & 1.1994 & 0.8004 & 0.8858 & 1.1252 \\ 
# H0 FCT & rs20 & 0.0764 & 0.0618 & 0.1845 & 0.1069 & 0.1261 & 0.1660 \\ 
# \hline
# \end{tabular}
# \caption{Twice the median of $p$-values across repetitions. nH=5, outcomeadj=Delta} 
# \end{table}





