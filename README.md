This repository contains data and codes to replicate all results in the paper [Finite-Sample Valid Randomization Tests for Monotone Spillover Effects](https://arxiv.org/abs/2501.02454). Section 1 describes the different folders at a high level, and Section 2 links specific scripts to the corresponding results in the paper.



## 1. Folders

The `cliquetest` folder contains scripts for the clique-based randomization test.



The `functions` folder contains scripts for auxiliary functions. Some functions about the clique-based test are from [GitHub - BicliqueRT](https://github.com/dpuelz/BicliqueRT) and [GitHub - biclique](https://github.com/YupingLu/biclique).



The `Medellin_Data_readonly` folder contains the data set used in the paper from [Collazos et al. (2021)](https://link.springer.com/article/10.1007/s11292-019-09390-1#Ack1). Specifically,

- `medellin.rda` contains the streets in the experiment, with their observed treatment status, outcomes, and covariates.
- `hs_network.rda` contains the neighborhood information, which records the pairwise distance between each street and each hotspot street.
- `simul.rda` contains 10,000 randomizations conducted by the original authors following their design.



The `realdata` folder contains scripts for empirical results using the real Medellín data.



The `rsdesign` folder contains scripts for the calibrated simulation results of random saturation designs based on [Sinclair et al. (2012)](https://onlinelibrary.wiley.com/doi/abs/10.1111/j.1540-5907.2012.00592.x).



The `simulation` folder contains scripts for the simulation results using module-based randomization test.



## 2. Results in the paper
### 2.1 Section 6 "Simulated Studies"

- Figure 5 map of Medellín and histogram of degrees: `realdata/paper_plots.R`

- Table 1 simulations DGP1--DGP4:

  - DGP1 and DGP2: `simulation/DGP1normal_DGP2twisted.R`

  - DGP3: `simulation/DGP3degree_confounding.R`

  - DGP4: `simulation/DGP4network_correlated.R`



### 2.2 Section 7 "Application"

- Figure 6 histograms of outcomes: `realdata/paper_plots.R`

- Figure 7 histograms of focals: `realdata/real_3Hs_repetition.R`

- Figure 8 two realizations of random focal algorithms:

  - `realdata/random_focal_illustration.R`, setting `SEED_NUM` to be `2024` or `2025` and `HYPO_NUM = 3`.

- Table 2 test results:

  - Column 3 (twice-median): `realdata/real_3Hs_repetition.R`

  - Column 4 and 5 (Max AFU): `realdata/real_3Hs_5Hs_ExFUs.R`. Specifically

    - setting `decreasingH0=TRUE, nH=3` gives Table 2 Column 4

    - setting `decreasingH0=FALSE, nH=3` gives Table 2 Column 5

  - OLS results: `realdata/OLSbaseline.R`



### 2.3 Appendix B "Combination of p-value"

- Figure A1 individual and combined rejections: `simulation/DGP1normal_DGP2twisted.R`



### 2.4 Appendix D "Partial Interference"

- Table A2 homogeneous simulations: `rsdesign/rsdesign_power_Sinclair_homo.R`
- Table A3 heterogeneous simulations: `rsdesign/rsdesign_power_Sinclair_hetero.R`



### 2.5 Appendix E "Extension to Arbitrary Designs"

* Table A4 Leiden algorithm number of communities: `cliquetest/Leiden_repetitions.R`
* Figure A5--A7 illustration of Leiden and naive splitting:  `cliquetest/Rimages_repetition.R`
* Figure A8 and Table A5 simulation power: `cliquetest/Clique_power.R`



### 2.6 Appendix F "Additional Simulations for Module-Set Construction"

- Table A6 number of focals: `simulation/Max_AFU.R`, specifically:

  - Setting `CASE` to `calibrated` for the calibrated simulation (Table A7); `Gam12` for Gamma(1,2) (Table A8)

  - Setting `N_AlgoRep` to be 1, 50, 100, 200 corresponds to M = 1, 50, 100, 200, for Tables A6--A8.

- Table A7 Max AFU simulations, calibrated: see Table A6
- Table A8 Max AFU simulations, Gamma(1,2): see Table A6
- Table A9 twice-median simulations, calibrated: `simulation/twice_median.R`



### 2.7 Appendix G "More Empirical Results"

#### 2.7.1 "A check of grouping exposure levels"

- Figure A9 randomization test for grouping exposures: `realdata/exposure_grouping.R`

#### 2.7.2 "Confounding factors"

- Figure A10 degree confounding: `realdata/paper_plots.R`

#### 2.7.3 "More results on the monotone hypothesis"

- Figure A11 and Table A10 twice-median for 3 hypotheses: `realdata/real_3Hs_repetition.R`
- Table A11 Max AFU for beneficial hypothesis: `realdata/real_3Hs_5Hs_ExFUs.R`, setting `decreasingH0=TRUE, nH=3` 
- Table A12 Max AFU for displacement hypothesis: `realdata/real_3Hs_5Hs_ExFUs.R`, setting `decreasingH0=FALSE, nH=3` 

#### 2.7.4 "Monotone null hypothesis with six exposure levels"

- Figure A12 histograms of focals: `realdata/real_5Hs_repetition.R`
- Figure A13 two realizations of random focal algorithms: `realdata/random_focal_illustration.R`, setting `SEED_NUM` to be 2024 or 2025 and `HYPO_NUM = 5`.
- Table A13 twice-median: `realdata/real_5Hs_repetition.R`
- Table A14 Max AFU: `realdata/real_3Hs_5Hs_ExFUs.R`, setting `decreasingH0=TRUE, nH=5` 

#### 2.7.5"Monotone null hypothesis on treated units"

- Table A15 test results:
  - Column 3 (twice-median): `realdata/real_trt_3Hs_repetition.R`
  - Column 4 and 5 (Max AFU): `realdata/real_trt_3Hs_ExFUs.R`
  - OLS results: `realdata/OLSbaseline.R`

