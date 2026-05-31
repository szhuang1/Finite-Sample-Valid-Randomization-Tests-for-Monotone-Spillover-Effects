# Safe sampling helpers:
# - sample_one(x): returns one ELEMENT of x, even if length(x)=1
# - sample_n(x, k): returns k elements of x without replacement (unless replace=TRUE)
sample_one = function(x) {
  x[sample.int(length(x), 1)]
}

sample_n = function(x, k, replace = FALSE) {
  if (k <= 0) return(x[0])
  x[sample.int(length(x), k, replace = replace)]
}


############################################################
# Sinclair, McConnell, Green (2012) calibrated simulator
# - Population: 4,897 zips; 47,851 HH; 71,127 individuals
# - Constraints: HH size in {1,2,3}; per-zip HH count in [3,15];
#   >=2 two-person HH per zip; 1 core HH (2-person) per zip
# - Design: 25% zips "control via core HH control";
#   else: 1/3 core-only, 1/3 half-of-others (floor), 1/3 all;
#   within each treated HH, treat exactly one randomly chosen person
############################################################

make_sinclair_population = function(
    n_zip = 4897,
    n_households = 47851,
    n_individuals = 71127,
    H3 = 3500,
    min_hh_per_zip = 3,
    max_hh_per_zip = 15,
    seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)
  
  draw_trunc_pois = function(n, lambda, lo, hi) {
    out = integer(n)
    for (i in seq_len(n)) {
      repeat {
        x = rpois(1, lambda)
        if (x >= lo && x <= hi) { out[i] = x; break }
      }
    }
    out
  }
  
  lambda = n_households / n_zip
  H = draw_trunc_pois(n_zip, lambda, min_hh_per_zip, max_hh_per_zip)
  diff = n_households - sum(H)
  
  # IMPORTANT: safe sampling when idx might have length 1
  while (diff != 0) {
    if (diff > 0) {
      idx = which(H < max_hh_per_zip)
      j = sample_one(idx)
      H[j] = H[j] + 1L
      diff = diff - 1L
    } else {
      idx = which(H > min_hh_per_zip)
      j = sample_one(idx)
      H[j] = H[j] - 1L
      diff = diff + 1L
    }
  }
  
  # Choose global HH size totals (H1,H2,H3) exactly matching totals
  delta = n_individuals - n_households
  if (2 * H3 > delta) stop("H3 too large given (n_individuals - n_households).")
  H2 = delta - 2 * H3
  H1 = n_households - H2 - H3
  if (H1 < 0) stop("Invalid (H1<0). Reduce H3.")
  if (H2 < 2 * n_zip) stop("Invalid: need at least 2 two-person HH per zip. Reduce H3.")
  
  # Reserve 2 two-person HH per zip
  slots = H - 2L
  if (any(slots < 1L)) stop("Some zip has <3 HH; check min_hh_per_zip or H draw.")
  
  allocate_with_capacity = function(K, slots) {
    pos = rep(seq_along(slots), times = slots)
    picked = sample_n(pos, K, replace = FALSE)   # safe (even if K=1)
    tabulate(picked, nbins = length(slots))
  }
  
  H3_by_zip = allocate_with_capacity(H3, slots)
  slots2 = slots - H3_by_zip
  
  H2_extra = H2 - 2L * n_zip
  if (H2_extra > sum(slots2)) stop("Not enough capacity after placing 3-person HH.")
  
  H2extra_by_zip = allocate_with_capacity(H2_extra, slots2)
  
  hh_zip = integer(0)
  hh_size = integer(0)
  
  for (z in seq_len(n_zip)) {
    n2 = 2L + H2extra_by_zip[z]
    n3 = H3_by_zip[z]
    n1 = H[z] - n2 - n3
    if (n1 < 0) stop("Negative n1 in zip allocation; bug in allocation logic.")
    
    sizes_z = c(rep(2L, n2), rep(3L, n3), rep(1L, n1))
    
    # safe shuffle: use sample.int on indices
    sizes_z = sizes_z[sample.int(length(sizes_z))]
    
    hh_zip  = c(hh_zip, rep(z, length(sizes_z)))
    hh_size = c(hh_size, sizes_z)
  }
  
  households = data.frame(
    zip_id = hh_zip,
    hh_size = hh_size
  )
  households$hh_id = seq_len(nrow(households))
  
  # Select one 2-person "core household" per zip
  two_hh = households[households$hh_size == 2L, c("zip_id", "hh_id")]
  
  core_hh_id = tapply(two_hh$hh_id, two_hh$zip_id, function(v) {
    # safe even if v length 1 (shouldn't happen under constraints, but robust)
    sample_one(v)
  })
  core_hh_id = as.integer(core_hh_id)
  
  households$core_hh = households$hh_id %in% core_hh_id
  
  households$hh_type = NA_character_
  households$hh_type[households$hh_size == 1L] = "hh1"
  households$hh_type[households$hh_size == 3L] = "hh3"
  households$hh_type[households$hh_size == 2L & households$core_hh] = "hh2_core"
  households$hh_type[households$hh_size == 2L & !households$core_hh] = "hh2_noncore"
  
  individuals = data.frame(
    hh_id   = rep(households$hh_id, households$hh_size),
    zip_id  = rep(households$zip_id, households$hh_size),
    hh_size = rep(households$hh_size, households$hh_size),
    hh_type = rep(households$hh_type, households$hh_size),
    core_hh = rep(households$core_hh, households$hh_size),
    member  = sequence(households$hh_size)
  )
  individuals$id = seq_len(nrow(individuals))
  
  list(individuals = individuals, households = households)
}


assign_sinclair_design_fast = function(pop, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  individuals = pop$individuals
  households  = pop$households
  n_zip = max(households$zip_id)
  

  # --- 1) one-shot 4-way arm draw per zip (exactly equivalent here) ---
  arms4 = c("control", "core_only", "half", "all")
  zip_design = sample(arms4, n_zip, replace = TRUE)  # equal probs by default
  
  # --- 2) household treatment: vectorize core/all parts ---
  households$zip_design = zip_design[households$zip_id]
  hh_treat = integer(nrow(households))
  
  # all-arm: treat every HH in those zips
  all_zip = zip_design == "all"
  hh_treat[all_zip[households$zip_id]] = 1L
  
  # core_only or half: treat the core household in those zips
  core_zip = zip_design %in% c("core_only", "half")
  hh_treat[households$core_hh & core_zip[households$zip_id]] = 1L
  
  # --- 3) half-arm: treat core + floor((H-1)/2) of other HHs ---
  half_zips = which(zip_design == "half")
  if (length(half_zips) > 0) {
    # Split non-core households by zip for half-arm zips
    noncore = households$hh_id[!households$core_hh & households$zip_id %in% half_zips]
    noncore_by_zip = split(noncore, households$zip_id[!households$core_hh & households$zip_id %in% half_zips])
    
    # For each half zip: sample floor(#noncore/2) noncore households
    for (z_chr in names(noncore_by_zip)) {
      v = noncore_by_zip[[z_chr]]
      k = floor(length(v) / 2L)
      if (k > 0L) hh_treat[match(sample_n(v, k), households$hh_id)] = 1L
    }
  }
  
  households$hh_treat = hh_treat
  
  # --- 4) individual treatment: exactly 1 treated person per treated HH (vectorized) ---
  individuals$zip_design = zip_design[individuals$zip_id]
  individuals$hh_treat   = hh_treat[match(individuals$hh_id, households$hh_id)]
  individuals$ind_treat  = 0L
  
  treated_hh = which(hh_treat == 1L)
  if (length(treated_hh) > 0) {
    # individuals were created as rep(hh_id, hh_size) in hh_id order,
    # so each household occupies a contiguous block.
    hh_size  = households$hh_size
    hh_start = cumsum(c(1L, head(hh_size, -1L)))  # start row index in individuals for each hh_id
    
    # pick one member uniformly within each treated household
    offsets = floor(runif(length(treated_hh)) * hh_size[treated_hh])  # 0..(size-1)
    chosen  = hh_start[treated_hh] + offsets
    individuals$ind_treat[chosen] = 1L
  }
  
  # spillover flag: untreated person in treated HH with size>1
  individuals$hh_spill = as.integer(individuals$hh_treat == 1L &
                                       individuals$hh_size > 1L &
                                       individuals$ind_treat == 0L)
  
  # --- 5) zip exposure (Table A1-style) ---
  individuals$zip_exposure = NA_character_
  individuals$zip_exposure[individuals$zip_design == "control"]   = "none"
  individuals$zip_exposure[individuals$zip_design == "half"]      = "half"
  individuals$zip_exposure[individuals$zip_design == "all"]       = "all"
  individuals$zip_exposure[individuals$zip_design == "core_only" &
                             individuals$core_hh]                   = "none"
  individuals$zip_exposure[individuals$zip_design == "core_only" &
                             !individuals$core_hh]                  = "one_other"
  
  # --- 6) map to cells ---
  individuals$cell = NA_character_
  
  idx = individuals$zip_exposure == "none"
  individuals$cell[idx & individuals$ind_treat == 1L] = "y001"
  individuals$cell[idx & individuals$ind_treat == 0L & individuals$hh_spill == 1L] = "y010"
  individuals$cell[idx & individuals$ind_treat == 0L & individuals$hh_spill == 0L] = "y000"
  
  idx = individuals$zip_exposure == "one_other"
  individuals$cell[idx & individuals$ind_treat == 0L & individuals$hh_spill == 0L] = "ylow00"
  
  idx = individuals$zip_exposure == "half"
  individuals$cell[idx & individuals$ind_treat == 1L] = "y.501"
  individuals$cell[idx & individuals$ind_treat == 0L & individuals$hh_spill == 1L] = "y.510"
  individuals$cell[idx & individuals$ind_treat == 0L & individuals$hh_spill == 0L] = "y.500"
  
  idx = individuals$zip_exposure == "all"
  individuals$cell[idx & individuals$ind_treat == 1L] = "y101"
  individuals$cell[idx & individuals$ind_treat == 0L & individuals$hh_spill == 1L] = "y110"
  
  if (anyNA(individuals$cell)) {
    bad = individuals[is.na(individuals$cell),
                       c("zip_design","zip_exposure","hh_treat","ind_treat","hh_spill","hh_size","core_hh")]
    print(head(bad, 20))
    stop("Undefined cell exists. See diagnostics above.")
  }
  
  individuals
}



simulate_turnout_tableA1 = function(dat, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  # voting rates in probabilities from Appendix Table A1 in Sinclair et al. 2012 
  prob_df = rbind(
    data.frame(hh_type="hh3",        cell=c("y000","ylow00","y.500","y.501","y.510","y101","y110"),
               p=c(0.2141,0.1884,0.2121,0.2519,0.2269,0.2500,0.2149)),
    data.frame(hh_type="hh2_noncore",cell=c("y000","ylow00","y.500","y.501","y.510","y101","y110"),
               p=c(0.2155,0.2288,0.2285,0.2559,0.2440,0.2704,0.2508)),
    data.frame(hh_type="hh2_core",   cell=c("y000","y001","y010","y.501","y.510","y101","y110"),
               p=c(0.2520,0.2779,0.2219,0.2691,0.2523,0.2599,0.2409)),
    data.frame(hh_type="hh1",        cell=c("y000","ylow00","y.500","y.501","y101"),
               p=c(0.1642,0.1714,0.1586,0.2102,0.2064))
  )
  
  key = paste(prob_df$hh_type, prob_df$cell, sep="|")
  p_map = setNames(prob_df$p, key)
  
  dat$key = paste(dat$hh_type, dat$cell, sep="|")
  dat$pY = as.numeric(p_map[dat$key])
  
  if (any(is.na(dat$pY))) {
    miss = unique(dat[is.na(dat$pY), c("hh_type","cell")])
    stop("Missing probability for some (hh_type, cell):\n", paste(capture.output(print(miss)), collapse="\n"))
  }
  
  dat$Y = rbinom(nrow(dat), 1, dat$pY)
  dat$key = NULL
  dat
}


aggregate_to_household = function(ind_dat) {
  # ind_dat is the individual-level dataset produced by:
  #   ind = assign_sinclair_design_fast(pop, ...)
  #   ind = simulate_turnout_tableA1(ind, ...)
  
  # One row per household carrying design/structure variables
  hh = ind_dat[!duplicated(ind_dat$hh_id),
                c("zip_id","hh_id","hh_size","hh_type","core_hh",
                  "zip_design","zip_exposure","hh_treat")]
  rownames(hh) = as.character(hh$hh_id)
  
  # Household outcomes: count / rate / any
  y_count = rowsum(ind_dat$Y, ind_dat$hh_id)  # rownames are hh_id
  hh$Y_h_count = as.integer(y_count[rownames(hh), 1])
  hh$Y_h_rate  = hh$Y_h_count / hh$hh_size
  hh$Y_h_any   = as.integer(hh$Y_h_count > 0L)
  
  rownames(hh) = NULL
  hh
}


collapse_assignment_to_household = function(ind_assign) {
  keep = intersect(
    c("zip_id","hh_id","hh_size","hh_type","core_hh","zip_design","zip_exposure","hh_treat"),
    names(ind_assign)
  )
  hh = ind_assign[!duplicated(ind_assign$hh_id), keep]
  rownames(hh) = NULL
  
  # sanity check: hh_treat constant within HH
  s = rowsum(ind_assign$hh_treat, ind_assign$hh_id)[,1]
  if (any(s != hh$hh_treat * hh$hh_size)) {
    stop("hh_treat not constant within some households; assignment bug upstream.")
  }
  hh
}


simulate_household_turnout_tau = function(
    hh_design,
    tau1 = 0, tau2 = 0, tau3 = 0,               # exposure effects: core_only / half / all vs control
    direct_pp = 0.044,                          # optional: treated person's turnout increase (pp)
    within_pp = 0.013,                          # optional: other members' increase in treated HH (pp)
    eps = 1e-6,
    seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)
  
  # Baseline per-person turnout in pure control (Appendix Table A1, y000 row)
  # hh_type: hh3, hh2_noncore, hh2_core, hh1
  # p0_map = c(
  #   hh3 = 0.2141,
  #   hh2_noncore = 0.2155,
  #   hh2_core = 0.2520,
  #   hh1 = 0.1642
  # )
  # homogeneous p0:
  p0_map = c(
    hh3 = (0.2141 + 0.2155 + 0.2520 + 0.1642) / 4,
    hh2_noncore = (0.2141 + 0.2155 + 0.2520 + 0.1642) / 4,
    hh2_core = (0.2141 + 0.2155 + 0.2520 + 0.1642) / 4,
    hh1 = (0.2141 + 0.2155 + 0.2520 + 0.1642) / 4
  )
  
  # Exposure effect mapping by zip_design
  tau_map = c(control = 0, core_only = tau1, half = tau2, all = tau3)
  
  # Fetch baseline p0 by household type
  p0 = as.numeric(p0_map[hh_design$hh_type])
  if (any(is.na(p0))) stop("Unknown hh_type found in hh_design.")
  
  # Household-level expected voting RATE under "control" saturation but same t1:
  # - if hh_treat=0: everyone has p0
  # - if hh_treat=1: one treated member has p0+direct_pp, others have p0+within_pp
  pT = p0 + direct_pp
  pS = p0 + within_pp
  
  # clamp individual probs
  clamp = function(x) pmin(1 - eps, pmax(eps, x))
  pT = clamp(pT); pS = clamp(pS); p0 = clamp(p0)
  
  s = hh_design$hh_size
  treat = hh_design$hh_treat
  
  # expected household voting rate before exposure
  p_hh_base = ifelse(
    treat == 0L,
    p0,
    (pT + (s - 1L) * pS) / s
  )
  
  # add exposure effect based on realized zip_design (t2)
  tau = as.numeric(tau_map[hh_design$zip_design])
  if (any(is.na(tau))) stop("Unknown zip_design found in hh_design.")
  
  p_hh = clamp(p_hh_base + tau)
  
  # simulate household vote count, then derive rate/any
  Y_count = rbinom(nrow(hh_design), size = s, prob = p_hh)
  
  out = hh_design
  out$p_hh   = p_hh
  out$Y_h_count = Y_count
  out$Y_h_rate  = Y_count / s
  out$Y_h_any   = as.integer(Y_count > 0L)
  
  out
}


# wrapper for simulating one dataset
draw_one_sinclair_rep_hh = function(seed_pop = 1, seed_assign = 2, seed_y = 3, H3 = 3500,
                                     return_individuals = FALSE) {
  pop = make_sinclair_population(seed = seed_pop, H3 = H3)
  ind = assign_sinclair_design_fast(pop, seed = seed_assign)
  ind = simulate_turnout_tableA1(ind, seed = seed_y)  # Table A1-calibrated marginals
  hh  = aggregate_to_household(ind)
  
  if (return_individuals) return(list(households = hh, individuals = ind))
  hh
}

# wrapper for simulating one dataset w/ treatment/spillover effects
draw_one_rep_hh_tau = function(
    seed_pop = 1, seed_assign = 2, seed_y = 3,
    H3 = 3500,
    tau1 = 0, tau2 = 0, tau3 = 0,
    direct_pp = 0.044, within_pp = 0.013
) {
  pop = make_sinclair_population(seed = seed_pop, H3 = H3)
  ind_assign = assign_sinclair_design_fast(pop, seed = seed_assign)
  
  hh_design = collapse_assignment_to_household(ind_assign)
  
  hh_out = simulate_household_turnout_tau(
    hh_design,
    tau1 = tau1, tau2 = tau2, tau3 = tau3,
    direct_pp = direct_pp, within_pp = within_pp,
    seed = seed_y
  )
  hh_out
}



