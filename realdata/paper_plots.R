rm(list = ls())
gc()

GEN_PLOT = FALSE
GEN_PLOT_png = FALSE


library(dplyr)
source("../functions/functions.R")
source("../functions/functions_stats.R")

load("../Medellin_Data_readonly/medellin.rda")
load("../Medellin_Data_readonly/hs_network.rda")
load("../Medellin_Data_readonly/simul.rda")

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
minsize_ls = c(100, 100, Inf) # all eligible focal units for H1 will be realized, so smaller minsize

exp_contrasts_lists = list(
  H1 = list(f1 = 0, f2 = 1),
  H2 = list(f1 = 1, f2 = 2),
  H3 = list(f1 = 2, f2 = 3:40)
)

# minsize_ls = c(60, 80, 100, 120, Inf) # all eligible focal units for H1 will be realized, so smaller minsize
# 
# exp_contrasts_lists = list(
#   H1 = list(f1 = 0, f2 = 1),
#   H2 = list(f1 = 1, f2 = 2),
#   H3 = list(f1 = 2, f2 = 3),
#   H4 = list(f1 = 3, f2 = 4),
#   H5 = list(f1 = 4, f2 = 5:40)
# )

# hotspot and degree
hs_ID = medellin[medellin$hs == 1, "objectid"] # length = 967
W_alltreat = get_exposure(hs_ID, return_idx = T)

# realized treatment
W = get_exposure(medellin[medellin$Tr == 1, "objectid"], return_idx = T)

# a dataframe contains objid, hs, Tr, exposure and degree
Tr_exposures_deg = W %>% mutate(exposure = total) %>% 
  select(objectid, hs, Tr, exposure) %>%
  left_join(W_alltreat %>% mutate(deg = total) %>% select(objectid, deg), by = c("objectid"))

Tr_exposures_deg[Tr_exposures_deg$exposure >= 3, "exposure"] = 3

# correlations of treatment assignments from the actual designs
cormat = cor(t(simul[, 2:10001]))
rownames(cormat) = colnames(cormat) = as.character(simul[, 1])

id_gtr_0.5 = which(abs(cormat) >= 0.5, arr.ind = T)
id_gtr_0.5 = id_gtr_0.5[id_gtr_0.5[,1] != id_gtr_0.5[,2], ]

avg_cormat = rowMeans(abs(cormat), na.rm = T)
# > summary(avg_cormat[avg_cormat < 0.05])
# Min.      1st Qu.   Median     Mean  3rd Qu.     Max. 
# 0.008379 0.009115 0.009442 0.009880 0.010830 0.015268 


library(ggplot2)
######### geography of Medellin --- Figure 5 left
spilled_cxcy = W %>% filter(total > 0) %>% select(objectid, total) %>%
  left_join(medellin %>% select(objectid, cx, cy), by = "objectid")

Med_map = ggplot(medellin, aes(x = cx, y = cy, color = "street")) +
  theme_bw() + 
  geom_point(color = "black", size = 1) +
  geom_point(data = spilled_cxcy,
             aes(x = cx, y = cy, color = "225 m spilled"), size = 1.2) + 
  geom_point(data = medellin %>% filter(hs == 1, Tr == 1) %>% select(cx, cy),
             aes(x = cx, y = cy, color = "treated hs"), size = 1.2) +
  geom_point(data = medellin %>% filter(hs == 1, Tr == 0) %>% select(cx, cy),
             aes(x = cx, y = cy, color = "controlled hs"), size = 1.2) +
  labs(title = "Map of Medellín", x = "", y = "") +
  scale_color_manual(name = "", guide = "legend",
                     values = c("street" = "black", "treated hs" = "red", "controlled hs" = "green", "225 m spilled" = "lightblue")) + 
  theme(plot.title = element_text(hjust = 0.5, size = 36),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.ticks = element_blank(), 
        axis.text = element_blank(),
        legend.position = c(0.1, 0.9), 
        legend.text = element_text(size = 20)) + 
  guides(color = guide_legend(override.aes = list(size = 2)))
Med_map
if (GEN_PLOT) { ggsave("Med_map_8x8.pdf", plot = Med_map, width = 8, height = 8) } # prev: 6x6
if (GEN_PLOT_png) { ggsave("Med_map.png", plot = Med_map, device = "png", width = 8, height = 8) } # prev: 6x6


######### histogram of degrees --- Figure 5 right
labxtt = rep("", 36)
labxtt[1] = 0; labxtt[6] = 5; labxtt[11] = 10; labxtt[36] = 35
deg_plot = ggplot(Tr_exposures_deg, aes(x = deg)) + 
  theme_bw() + 
  geom_histogram(color = "darkblue", fill = "lightblue", bins = 35) + 
  labs(x = "degree", y = "Frequency") + 
  scale_x_continuous(breaks = seq(0, 35, by = 1), labels = labxtt) + 
  ggtitle("Histogram of degrees") + 
  theme(plot.title = element_text(hjust = 0.5, size = 36), 
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(size = 18, hjust = 1, angle = 45),
        axis.text.y = element_text(size = 18),
        axis.title=element_text(size=18))
deg_plot
if (GEN_PLOT) {ggsave("degree_hist.pdf", plot = deg_plot, width = 6, height = 6)}
if (GEN_PLOT_png) { ggsave("degree_hist.png", plot = deg_plot, device = "png", width = 8, height = 8) } # prev: 6x6


######### expository plots on degree vs exposure --- Figure A10
# degree in treated and controlled units. (A10 left)
boxplot_deg_Treat = ggplot(Tr_exposures_deg %>% mutate(Tr = as.numeric(Tr)), aes(x = as.factor(Tr), y = deg)) + 
  theme_bw() + 
  geom_boxplot(fill = c("lightgreen", "firebrick4"), color = "black") +
  labs(title = "Boxplot of degree vs treatment", x = "treated", y = "degree") +
  theme(plot.title = element_text(hjust = 0.5, size = 36),  # Center and resize the title
        axis.text.x = element_text(size = 36),
        axis.text.y = element_text(size = 36),
        axis.title=element_text(size=36),
        legend.position = "none")  # Remove legend as it's not needed for this plot
boxplot_deg_Treat
if (GEN_PLOT) {ggsave("boxplot_degree_treat.pdf", plot = boxplot_deg_Treat, width = 6, height = 6)}
if (GEN_PLOT_png) {ggsave("boxplot_degree_treat.png", plot = boxplot_deg_Treat, width = 8, height = 8)}


# degree in 4 levels of exposures. (A10 right)
Tr_exposures_deg_expfactor = Tr_exposures_deg %>% 
  mutate(exposure = as.character(exposure))
Tr_exposures_deg_expfactor[Tr_exposures_deg_expfactor$exposure == "3", "exposure"] = "[≥3]"
Tr_exposures_deg_expfactor$exposure = factor(
  Tr_exposures_deg_expfactor$exposure,
  levels = c("0", "1", "2", "[≥3]")
)
boxplot_deg_expos = ggplot(Tr_exposures_deg_expfactor, aes(x = as.factor(exposure), y = deg)) + 
  theme_bw() + 
  geom_boxplot(fill = paste("darkolivegreen", 1:4, sep = ""), color = "black") +
  labs(title = "Boxplot of degree vs exposures", x = "exposures", y = "degree") +
  theme(plot.title = element_text(hjust = 0.5, size = 36),  # Center and resize the title
        axis.text.x = element_text(size = 36),
        axis.text.y = element_text(size = 36),
        axis.title=element_text(size=36),
        legend.position = "none")  # Remove legend as it's not needed for this plot
boxplot_deg_expos
if (GEN_PLOT) {ggsave("boxplot_degree_exps.pdf", plot = boxplot_deg_expos, width = 6, height = 6)}
if (GEN_PLOT_png) {ggsave("boxplot_degree_exps.png", plot = boxplot_deg_expos, width = 8, height = 8)}



######### distribution of crime and crime index --- Figure 6 (left)
library(patchwork)
outcome_lst = c("homicidio", "lesiones", "hpersonas", "hcarros", "hmotos", "crimeindex")
outcome_lst_names = c("homicides", "assault", "robbery", "car theft", "moto theft", "crime index")

outcome_hists = list()

for (i_outcome in 1:length(outcome_lst)) {
  outcome = outcome_lst[i_outcome]
  outcome_name = outcome_lst_names[i_outcome]
  outcome_hist = ggplot(medellin, aes_string(x = outcome)) + 
    theme_bw() + 
    geom_histogram(color = "darkblue", fill = "lightblue", binwidth = ifelse(i_outcome <= 5, 1, 0.5)) + 
    labs(x = outcome_name, y = "Frequency") +
    scale_y_log10() +
    ggtitle(glue::glue("Hist of {outcome_name}")) + 
    theme(plot.title = element_text(hjust = 0.5, size = 20), 
          panel.grid.minor = element_blank(),
          axis.text = element_text(size = 16),
          axis.title = element_text(size = 20))
  outcome_hists[[outcome]] = outcome_hist
}
outcome_hists_layout = (outcome_hists$homicidio + outcome_hists$lesiones + outcome_hists$hpersonas) / 
  (outcome_hists$hcarros + outcome_hists$hmotos + outcome_hists$crimeindex)
print(outcome_hists_layout)

if (GEN_PLOT) {ggsave("outcome_dist.pdf", plot = outcome_hists_layout, width = 10, height = 6)}
if (GEN_PLOT_png) {ggsave("outcome_dist.png", plot = outcome_hists_layout, width = 10, height = 6)}


######### distribution of delta crime and crime index --- Figure 6 (right)
outcome_lst = c("homicidio", "lesiones", "hpersonas", "hcarros", "hmotos", "crimeindex")
doutcome_lst_names = c("homicides", "assault", "robbery", "car theft", "moto theft", "crime index")

medellin_delta_out = medellin %>% 
  select(all_of(c(outcome_lst, paste(outcome_lst, "14", sep = "_")))) %>%
  mutate(dhomicidio = homicidio - homicidio_14,
         dlesiones = lesiones - lesiones_14,
         dhpersonas = hpersonas - hpersonas_14,
         dhcarros = hcarros - hcarros_14,
         dhmotos = hmotos - hmotos_14,
         dcrimeindex = crimeindex - crimeindex_14)

doutcome_hists = list()

for (i_outcome in 1:length(outcome_lst)) {
  outcome = paste0("d", outcome_lst[i_outcome])
  outcome_name = doutcome_lst_names[i_outcome]
  outcome_hist = ggplot(medellin_delta_out, aes_string(x = outcome)) + 
    theme_bw() + 
    geom_histogram(color = "darkblue", fill = "lightblue", binwidth = 1) + 
    labs(x = bquote(Delta * .(outcome_name) ), y = "Frequency") +
    scale_y_log10() +
    ggtitle(bquote("Hist of" ~ Delta * .(outcome_name) )) + 
    theme(plot.title = element_text(hjust = 0.5, size = 20), 
          panel.grid.minor = element_blank(),
          axis.text = element_text(size = 16),
          axis.title = element_text(size = 20))
  doutcome_hists[[outcome]] = outcome_hist
}
outcome_hists_layout = (doutcome_hists$dhomicidio + doutcome_hists$dlesiones + doutcome_hists$dhpersonas) / 
  (doutcome_hists$dhcarros + doutcome_hists$dhmotos + doutcome_hists$dcrimeindex)
print(outcome_hists_layout)

if (GEN_PLOT) {ggsave("delta_outcome_dist.pdf", plot = outcome_hists_layout, width = 10, height = 6)}
if (GEN_PLOT_png) {ggsave("delta_outcome_dist.png", plot = outcome_hists_layout, width = 10, height = 6)}





