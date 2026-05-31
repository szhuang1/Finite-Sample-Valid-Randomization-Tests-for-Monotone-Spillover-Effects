visualize_cluster = function (cls_out) {
  
  num_cls = cls_out$nb_clusters
  colplate = hcl.colors(num_cls, palette = "Temps")
  cat("number of clusters =", num_cls, "\n")
  node_ls = as.numeric(cls_out$names)
  
  plot(medellin$cx, medellin$cy, pch=19, cex=0.5)
  
  for (icls in 1:num_cls) {
    objid_cls = node_ls[cls_out$membership == icls]
    cxcy_cls = medellin %>% filter(objectid %in% objid_cls) %>% select(cx, cy)
    points(cxcy_cls$cx, cxcy_cls$cy, pch = 19, cex = 0.5, col = colplate[icls])
  }
  
  points(medellin %>% filter(hs == 1) %>% pull(cx),
         medellin %>% filter(hs == 1) %>% pull(cy), pch=19,col="blue",cex=0.75) # hotspots
  points(medellin %>% filter(hs == 1, Tr == 1) %>% pull(cx),
         medellin %>% filter(hs == 1, Tr == 1) %>% pull(cy), pch=19,col="red",cex=0.75) # treated hotspots
  
  legend("topleft",
         legend=c("treated hs", "controlled hs", 1:num_cls),
         col=c("red", "blue", colplate), pch = rep(19, 2 + num_cls), bg='grey', cex = 0.6)
  
}

#' Assign cluster according to number of hs in that region.
assign_cls_H_numhs = function (cls_out, exp_contrasts_lists) {
  
  num_cls = cls_out$nb_clusters
  node_ls = as.numeric(cls_out$names)
  assign_vec = rep(0, num_cls)
  
  exp_contrasts_lists_Hlast_unbouned = exp_contrasts_lists
  exp_contrasts_lists_Hlast_unbouned[[length(exp_contrasts_lists_Hlast_unbouned)]]$f2 = 
    seq(min(exp_contrasts_lists_Hlast_unbouned[[length(exp_contrasts_lists_Hlast_unbouned)]]$f2),
        1e4)
  
  for (icls in 1:num_cls) {
    objid_cls = node_ls[cls_out$membership == icls]
    med_cls = medellin %>% filter(objectid %in% objid_cls) %>% select(objectid, cx, cy, hs)
    numhs_cls = sum(med_cls$hs)
    
    assign_vec[icls] = which(sapply(exp_contrasts_lists_Hlast_unbouned, 
                                    function (H_exps) {numhs_cls %in% H_exps$f2}))
    cat(icls, "num hs=", sum(med_cls$hs), "num unit=", nrow(med_cls), "\n")
    
  }
  
  unit_Hassign = assign_vec[cls_out$membership]
  
  data.frame(objectid = node_ls, unit_Hassign = unit_Hassign)
}


NEgraph_construct = function (subnetid, exp_contrast, treat_lst, Zobs_id = 1) {
  
  num_treat = length(treat_lst)
  # NEgraph_sub = Matrix::Matrix(0, nrow = length(subnetid), ncol = num_treat)
  NEgraph_sub = c()
  for (i_Z in 1:num_treat) {
    
    treated_id = treat_lst[[i_Z]]
    
    net_sub = hs_network %>% mutate(nei_hs_treated = (near_objectid %in% treated_id),
                                    nei_samenet = (near_objectid %in% subnetid))
    net_sub = net_sub  %>% group_by(objectid) %>% 
      summarize(exposure=sum(nei_hs_treated), nei_samenet=all(nei_samenet)) %>%
      filter(objectid %in% subnetid)
    
    NEgraph_sub_diff = rep(0, length(subnetid))
    # fully determined and controlled
    NEgraph_sub_diff[match(net_sub$objectid, subnetid)] = 
      (net_sub$exposure %in% exp_contrast$f2 - net_sub$exposure %in% exp_contrast$f1) * 
      net_sub$nei_samenet
    NEgraph_sub_diff = NEgraph_sub_diff * !(subnetid %in% treated_id)
    
    NEgraph_sub = cbind(NEgraph_sub, NEgraph_sub_diff)
    
    if (i_Z %% 1000 == 0) { cat(format(Sys.time(), "%b %d %X"), "i_Z =", i_Z, "is done \n") }
  }
  
  rownames(NEgraph_sub) = NULL
  colnames(NEgraph_sub) = NULL
  
  NEgraph_sub
}

#' Assign cluster according to NEgraph density
#' @param assign_method: "max_sum_density" or "max_min_sumdensity"
assign_cls_H = function (cls_out, exp_contrasts_lists, treat_lst, 
                         wHs_each = seq(0.1, 0.9, by = 0.1), 
                         parallel_calc = FALSE,
                         assign_method = "max_sum_density") {
  
  num_cls = cls_out$nb_clusters
  node_ls = as.numeric(cls_out$names)
  cls_size = as.numeric(table(cls_out$membership))

  ### step 1: calculate NE densities and related measures
  if (!parallel_calc) {
    # calculate NEgraph densities for each cluster
    NE_measures = c()
    pb = txtProgressBar(min = 1, max = num_cls, style = 3)
    for (icls in 1:num_cls) {
      objid_cls = node_ls[cls_out$membership == icls]
      
      NEdensities_icls = rep(0, length(exp_contrasts_lists))
      NErowsd_icls = rep(0, length(exp_contrasts_lists))
      NEcolsd_icls = rep(0, length(exp_contrasts_lists))
      for (i_H in 1:length(exp_contrasts_lists)) {
        exp_contrast = exp_contrasts_lists[[i_H]]
        NEout = NEgraph_construct(objid_cls, exp_contrast, treat_lst, Zobs_id = 1)
        NEdensities_icls[i_H] = mean(abs(NEout))
        NErowsd_icls[i_H] = mean(apply(abs(NEout), 1, sd))
        NEcolsd_icls[i_H] = mean(apply(abs(NEout), 2, sd))
      }
      
      NE_measures = rbind(NE_measures, c(NEdensities_icls, NErowsd_icls, NEcolsd_icls))
      setTxtProgressBar(pb, icls)
    }
    close(pb)
  } else {
    NE_measures = foreach(icls = 1:num_cls, 
                          .packages = c("dplyr"),
                          .export = c("NEgraph_construct", "hs_network"),
                          .combine = "rbind") %dopar% 
      {
        objid_cls = node_ls[cls_out$membership == icls]
        NEdensities_icls = rep(0, length(exp_contrasts_lists))
        NErowsd_icls = rep(0, length(exp_contrasts_lists))
        NEcolsd_icls = rep(0, length(exp_contrasts_lists))
        for (i_H in 1:length(exp_contrasts_lists)) {
          exp_contrast = exp_contrasts_lists[[i_H]]
          NEout = NEgraph_construct(objid_cls, exp_contrast, treat_lst, Zobs_id = 1)
          NEdensities_icls[i_H] = mean(abs(NEout))
          NErowsd_icls[i_H] = mean(apply(abs(NEout), 1, sd))
          NEcolsd_icls[i_H] = mean(apply(abs(NEout), 2, sd))
        }
        c(NEdensities_icls, NErowsd_icls, NEcolsd_icls)
      }
  }

  NEdensities = NE_measures[, 1:length(exp_contrasts_lists)]
  rownames(NEdensities) = NULL
  colnames(NEdensities) = paste("NEden", 1:length(exp_contrasts_lists), sep = "")

  NErowsds = NE_measures[, (length(exp_contrasts_lists)+1):(2*length(exp_contrasts_lists))]
  rownames(NErowsds) = NULL
  colnames(NErowsds) = paste("NEden", 1:length(exp_contrasts_lists), sep = "")

  NEcolsds = NE_measures[, (2*length(exp_contrasts_lists)+1):(3*length(exp_contrasts_lists))]
  rownames(NEcolsds) = NULL
  colnames(NEcolsds) = paste("NEden", 1:length(exp_contrasts_lists), sep = "")

  ### step 2: assign according to the methods
  # use a multiple knapsack solution -- Doesn't work well
  # ks_sol = mknapsack(NEdensities$size,
  #                    p = NEdensities$size, 
  #                    #cap = floor(sort(NEdensities$size, decreasing = T)[1:length(exp_contrasts_lists)] * 1.2))
  #                    cap = rep(floor(max(NEdensities$size) * 1.2), length(exp_contrasts_lists)))
  
  # solve an integer programming problem by grid search weight on each hypothesis, and grid search weight
  if (assign_method == "max_sum_density") {
    wHs = expand.grid(rep(list(wHs_each), length(exp_contrasts_lists)))
    optimize_results = c()
    for (i_wH in 1:nrow(wHs)) {
      wH = as.numeric(wHs[i_wH, ])
      assign_optout = max_sum_density_assign(NEdensities, cls_size, exp_contrasts_lists, wH)
      optimize_results[[i_wH]] = assign_optout
    }
  
    i_wH_opt = which.max(sapply(optimize_results, function (opt_res) {min(opt_res$num_units_eachH)}))
    assign_vec = optimize_results[[i_wH_opt]]$assign_vec
  }
  
  # solve an integer programming problem by maximize_{assign} minimum_{h} sum Density*Units
  if (assign_method == "max_min_sumdensity") {
    assign_opt = max_min_sumdensity_assign(NEdensities, cls_size, exp_contrasts_lists)
    assign_vec = assign_opt$assign_vec
  }

  ### step 3: return the assignment results
  NEdensities_summary = cbind(NEdensities, NErowsds, NEcolsds, cls_size, assign_vec)
  unit_Hassign = assign_vec[cls_out$membership]
  
  list(
    unit_assign_df = data.frame(objectid = node_ls, unit_Hassign = unit_Hassign),
    NEdensities_summary = NEdensities_summary
  )
  
}


#' optimal assignment of clusters to hypotheses by the following integer LP:
#'   max_{a \in {0,1} }  min_{h}  sum_{c} a_{c,h} NEden_{c,h} size_c
#'      s.t. sum_{h} a_{c,h} = 1, for all c
#'           sum_{c} a_{c,h} >= 1, for all h
#' Decision variable is a = (a11, a21, ..., aC1, a12, ..., aCH), C = #cls, H = #Hypo
#' 
#' Equivalent to 
#'   max_{a in {0,1} } t
#'      s.t. sum_{h} a_{c,h} = 1, for all c
#'           sum_{c} a_{c,h} >= 1, for all h
#'           sum_{c} a_{c,h} NEden_{c,h} size_c >= t, for all h
#'   Decision variable is a = (a11, a21, ..., aC1, a12, ..., aCH, t), C = #cls, H = #Hypo
max_min_sumdensity_assign = function (NEdensities, cls_size, exp_contrasts_lists) {

  numH = length(exp_contrasts_lists)
  numC = length(cls_size)
  
  # objective
  obj_fn = c(rep(0, numC * numH), 1)

  # constraint eq: sum_{h} a_{c,h} = 1 for all c
  constr_eq = c()
  for (iH in 1:numH) {
    constr_eq = cbind(constr_eq, diag(numC))
  }
  constr_eq = cbind(constr_eq, 0)
  constr_eq_dir = rep("=", numC)

  # constraint assign: sum_{c} a_{c,h} >= 1, for all h
  constr_assign = c()
  for (iH in 1:numH) {
    constr_assign_iH = rep(0, numC * numH)
    constr_assign_iH[((iH-1)*numC+1) : (iH*numC)] = 1
    constr_assign = rbind(constr_assign, constr_assign_iH)
  }
  constr_assign = cbind(constr_assign, 0)
  constr_eq_assign = rep(">=", numH)

  # constraint min: sum_{c} a_{c,h} NEden_{c,h} size_c >= t, for all h
  constr_min = c()
  for (iH in 1:numH) {
    constr_min_iH = rep(0, numC * numH)
    constr_min_iH[((iH-1)*numC+1) : (iH*numC)] = NEdensities[, iH] * cls_size
    constr_min = rbind(constr_min, constr_min_iH)
  }
  constr_min = cbind(constr_min, -1)
  constr_eq_min = rep(">=", numH)

  # solve integer LP
  lpsol = lpSolve::lp(direction = "max",
                      objective.in = obj_fn,
                      const.mat = rbind(constr_eq,
                                        constr_assign,
                                        constr_min),
                      const.dir = c(constr_eq_dir,
                                    constr_eq_assign,
                                    constr_eq_min),
                      const.rhs = c(rep(1, numC + numH),
                                    rep(0, numH)),
                      binary.vec = 1:(numC * numH))
  lpsol_sol = lpsol$solution
  
  assign_vec = c()
  for (iC in 1:numC) {
    assign_vec[iC] = which(lpsol_sol[seq(iC, numC * numH, by = numC)] == 1)
  }
  
  summary_data = data.frame(cbind(NEdensities, cls_size, assign_vec))
  # calculate size of each assignment
  num_units_eachH = summary_data %>% group_by(assign_vec) %>% 
    summarise(num_units = sum(cls_size)) %>% pull(num_units)
  
  list(assign_vec = assign_vec, num_units_eachH = num_units_eachH)
}


#' optimal assignment of clusters to hypotheses by the following integer LP:
#'   max_{a \in {0,1} }     sum_{c,h} a_{c,h} NEden_{c,h} size_c
#'      s.t. sum_{h} a_{c,h} = 1, for all c
#'           sum_{c} a_{c,h} >= 1, for all h
#' Decision variable is a = (a11, a21, ..., aC1, a12, ..., aCH), C = #cls, H = #Hypo
max_sum_density_assign = function (NEdensities, cls_size, exp_contrasts_lists, wH = rep(1, length(exp_contrasts_lists))) {
  
  numH = length(exp_contrasts_lists)
  numC = length(cls_size)
  stopifnot(length(wH) == numH)
  
  # objective
  obj_fn = c(NEdensities) * rep(cls_size, numH) * rep(wH, each = numC)
  
  # constraint eq: sum_{h} a_{c,h} = 1 for all c
  constr_eq = c()
  for (iH in 1:numH) {
    constr_eq = cbind(constr_eq, diag(numC))
  }
  constr_eq_dir = rep("=", numC)
  
  # constraint assign: sum_{c} a_{c,h} >= 1, for all h
  constr_assign = c()
  for (iH in 1:numH) {
    constr_assign_iH = rep(0, numC * numH)
    constr_assign_iH[((iH-1)*numC+1) : (iH*numC)] = 1
    constr_assign = rbind(constr_assign, constr_assign_iH)
  }
  constr_eq_assign = rep(">=", numH)
  
  # solve integer LP
  lpsol = lpSolve::lp(direction = "max",
                      objective.in = obj_fn,
                      const.mat = rbind(constr_eq,
                                        constr_assign),
                      const.dir = c(constr_eq_dir,
                                    constr_eq_assign),
                      const.rhs = 1,
                      all.bin = TRUE)
  lpsol_sol = lpsol$solution
  
  assign_vec = c()
  for (iC in 1:numC) {
    assign_vec[iC] = which(lpsol_sol[seq(iC, numC * numH, by = numC)] == 1)
  }
  
  summary_data = data.frame(cbind(NEdensities, cls_size, assign_vec))
  # calculate size of each assignment
  num_units_eachH = summary_data %>% group_by(assign_vec) %>% 
    summarise(num_units = sum(cls_size)) %>% pull(num_units)
  
  list(assign_vec = assign_vec, num_units_eachH = num_units_eachH)
  
}


#' From `adagio` package
mknapsack <- function(w, p, cap) {
  stopifnot(is.numeric(p), is.numeric(w), is.numeric(cap))
  if (any(w <= 0) || any(p <= 0))
    stop("Profits 'w' and weights 'p' must be vectors of positive numbers.")
  
  m <- length(cap)
  n <- length(p)  # == length(w)
  if (length(w) != n)
    stop("Profits 'p' and weights 'w' must be vectors of equal length.")
  
  if (n == 1) {
    inds <- which(cap >= w)
    if (length(inds) == 0) {
      return(list(ksack = 0, val = 0))
    } else {
      ind <- inds[1]
      return(list(ksack = ind, val = p, bs = 0))
    }
  }
  
  if (m == 1) {
    sol <- lpSolve::lp(direction = "max",
                       objective.in = p,
                       const.mat = matrix(w, nrow = 1),
                       const.dir = "<=",
                       const.rhs = cap,
                       all.bin = TRUE)
    return(list(ksack = sol$solution, val = sol$objval, bs = 0))
  }
  
  obj <- rep(p, m)
  cm1 <- matrix(0, nrow = m, ncol = m * n)
  for (k in 1:m) {
    cm1[k, ((k-1)*n+1):(k*n)] <- w
  }
  cm2 <- diag(1, n)
  for (k in 2:m) {
    cm2 <- cbind(cm2, diag(1, n))
  }
  cm <- rbind(cm1, cm2)
  
  sol <- lpSolve::lp(direction = "max",
                     objective.in = obj,
                     const.mat = cm,
                     const.dir = rep("<=", n + m),
                     const.rhs = c(cap, rep(1, n)),
                     all.bin = TRUE)
  
  sls = sol$solution
  my = sls[1:n]
  for (k in 2:m) {
    my = my + k * sls[((k-1)*n+1):(k*n)]
  }
  
  return(list(ksack = my, val = sol$objval, bs = 0))
}


visualize_Hsplit = function (unit_Hypo) {
  
  plot(medellin$cx, medellin$cy, pch=19, cex=0.5)
  colplate = hcl.colors(length(unique(unit_Hypo$unit_Hassign)), palette = "Temps")
  
  for (i_Hypo in sort(unique(unit_Hypo$unit_Hassign))) {
    points(unit_Hypo %>% filter(unit_Hassign == i_Hypo) %>% pull(cx),
           unit_Hypo %>% filter(unit_Hassign == i_Hypo) %>% pull(cy),
           pch = 19, cex = 0.5, col = colplate[i_Hypo])
  }
  
  points(medellin %>% filter(hs == 1) %>% pull(cx),
         medellin %>% filter(hs == 1) %>% pull(cy), pch=19,col="blue",cex=0.75) # hotspots
  points(medellin %>% filter(hs == 1, Tr == 1) %>% pull(cx),
         medellin %>% filter(hs == 1, Tr == 1) %>% pull(cy), pch=19,col="red",cex=0.75) # treated hotspots
  
  legend("topleft",
         legend=c("treated hs", "controlled hs", paste("H", sort(unique(unit_Hypo$unit_Hassign)), sep = "")),
         col=c("red", "blue", colplate), 
         pch = rep(19, 2 + length(unique(unit_Hypo$unit_Hassign))), 
         bg='grey', cex = 0.6)
  
}
