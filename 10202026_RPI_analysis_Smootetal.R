"
Written by Emily E. Smoot at Oregon State University (contact: smoote@oregonstate.edu)
First developed: 2026-10-20
Last Modified: 
Modification:
Modified by:
Description:
The goal of this script is to index and analyze previously prepared data
for the floodplain reconnenction prioratization project in municipal watershed in Oregon and Washington.  

This script was used for data analysis of the manuscript, Prioritizing Pacific Northwest Municipal Drinking Water Source Areas for Lateral Floodplain Reconnection

Data analysis is completed in multiple steps:
Step 1. Computation of the indices
Step 2. RSI anaylsis 
Step 3. K-memoids clustering analysis
Step 4. Data visualization for variable contribution to RPI
  
The data preparation is completed in script: 10202026_RPI_dataframe_generation_Smootetal

List of data used in this script: 
1. analysisdataframe.csv output from 10202026_RPI_dataframe_generation_Smootetal - Update run data at line 44 and file location at line 48

Update output saving locations at lines:
82, 131-134, 140, 143, 223, 226, 229, 232, 236, 242, 250, 253, 256, 267, 275, 332

Note: This script takes ~30 minutes to run in the backgound.

"
#### Libraries ####
library(tidyverse)
library(terra)
library(dplyr)
library(gpkg)
library(sf)
library(stringr)
library(reshape2)
library(e1071)
library(ggplot2)
library(cluster)
library(factoextra)
library(purrr)
library(gridExtra)
library(ggnewscale)

#Run date for dataframe generation code
rundate<-"2026-09-18"

#### Step 1 - Computing Indices ####
#Analysis dataframe 
df<-read.csv(paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\analysisdf_",rundate,".csv"))[, -c(3,10)]

df<-df %>%
  distinct(HUC12, .keep_all =T)%>%
  filter(!is.na(HUC12))

#Testing skewness and completing a logarithmic transformation on variables if skewness is >1.5 following Deihl et al. (2025).
log_skew<-function(df, threshold = 1.5){
  df_tst<-df
  for (col in names(df)){
    skew_val<-skewness(df[[col]], na.rm =T)
  
    if(skew_val > threshold){
      cat(paste0("Log transforming: ", col, 
                 "(skewness = ", round(skew_val, 2), ")\n"))
      # Shift if needed to avoid log(0) or negatives
      min_val<-min(df[[col]], na.rm =T)
      
      if(min_val<=0){
        df_tst[[col]]<-log(df[[col]] - min_val + 1)
      }else{
        df_tst[[col]]<-log(df[[col]])
      }
    }
  }
  
  return(df_tst)
}

#Preparing dataframe
rownames(df)<-df[,1]
sink(paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\log_transform_RES_",Sys.Date(),".txt"))
df_log<-log_skew(df[,-1])
df_log$HUC12<-rownames(df_log)
ls_skew<-skewness(df$LS, na.rm =T)
cat(paste("LS Skewness:", ls_skew)) #Saving skew value for LS for Table 1
sink()

#Normalizing values across study region
minmaxnorm<-function(x){(x - min(x, na.rm=T))/(max(x,  na.rm =T) - min(x,  na.rm =T))}

normdf<-df_log %>%
  transmute(HUC12,
    across(c(WHP, LS, totalFA, totalPFA, Density, RUSLE_Base_Mgha, pct_PWAC, pct_PWA, inverted_IFI, inverted_TC),
      minmaxnorm)) %>%
        rename(FA = totalFA, PFA = totalPFA, leeves = Density, sedyld = RUSLE_Base_Mgha, PWAC = pct_PWAC,
          PWA = pct_PWA, IFI = inverted_IFI,TC = inverted_TC)

normdf[,1]<-as.numeric(rownames(normdf))

#Computing Indices
flx<-normdf %>%
  group_by(HUC12) %>%
  summarise(flx = (WHP)+(LS)+(sedyld))

spc<-normdf %>%
  group_by(HUC12) %>%
  summarise(spc = (PFA)+(FA)+(PWAC)+(PWA))

alt<-normdf %>%
  group_by(HUC12) %>%
  summarise(alt = (IFI)+(TC)+(leeves))

subindices<-flx %>%
  mutate(HUC12 = as.numeric(HUC12)) %>%
  left_join(spc, by ="HUC12") %>%
  left_join(alt, by ="HUC12") 

norm_indices<-subindices %>%
  transmute(HUC12, across(c(flx, alt, spc), minmaxnorm))  

all_indices<-subindices %>%
  rowwise() %>%
  mutate(RPI = sum(c_across(2:4)))

all_norm_indices<-norm_indices %>%
  rowwise() %>%
    mutate(RPI = sum(c_across(2:4)))

#Saving dataframes and new indexed shapefile
write.csv(all_indices, paste0("E:\\OSU\\0PR_MethodR\\Outputs\\all_indices_log_TC_", Sys.Date(),".csv"), row.names = F)
write.csv(all_norm_indices, paste0("E:\\OSU\\0PR_MethodR\\Outputs\\all_normalizedindices_log_TC_", Sys.Date(),".csv"), row.names = F)
write.csv(normdf, paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\normdf_log_TC_", Sys.Date(),".csv"), row.names = F)
write.csv(df_log, paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\analysisdf_log_TC_",Sys.Date(),".csv"), row.names = F)

munHUCS<-vect("E:\\OSU\\0PR_MethodR\\Inputs\\Huc\\municipalHUCS.shp")[,-c(19)]
names(munHUCS)<-c("tnmid", "metasource", "sourcedata", "sourceorig", "sourcefeat", "loaddate",   "referenceg", "areaacres",  "areasqkm", "states",    
                  "huc12", "name", "hutype", "humod", "tohuc", "noncontrib", "noncontr_1", "HUC12")
hucs<-merge(munHUCS, all_indices, by ="HUC12")
writeVector(hucs, paste0("E:\\OSU\\0PR_MethodR\\Outputs\\indexedhucs_log_munHUC_TC_", Sys.Date(),".shp"), overwrite=TRUE)

hucs_norm<-merge(munHUCS, all_norm_indices, by ="HUC12")
writeVector(hucs_norm, paste0("E:\\OSU\\0PR_MethodR\\Outputs\\normalizedindexedhucs_log_munHUC_TC_",Sys.Date(),".shp"), overwrite=TRUE)

#### Step 2 - Ranking Sensitivity index ####
#Ranking sensitivity indexing is completed following Rolland and Cugliari (2020) and . Sensitivity index to measure dependence on parameters for rankings and top- k rankings. Journal of Applied Statistics, 47(7), 1191–1207. https://doi.org/10.1080/02664763.2019.1671963
#Splitting normalized dataframe
spc_var<-normdf[,c(1,4,5,8,9)]
alt_var<-normdf[,c(1,6,10,11)]
sed_var<-normdf[,c(1,2,3,7)]

prepare_score_matrix<-function(df, huc12 = "HUC12"){
  df_complete<-df[complete.cases(df), ]
  score_matrix<-as.matrix(df_complete[, !(names(df_complete) %in% huc12)])
  list(ids = df_complete[[huc12]], score_matrix = score_matrix, n_basins = nrow(score_matrix),
       n_scores = ncol(score_matrix))
}

#Monte Carlo weight vectors
sample_weights <- function(n_weights, n_draws = 500) {
  W <- matrix(NA, nrow = n_draws, ncol = n_weights)
  for (i in 1:n_draws) {
    w <- rbeta(n_weights, shape1 = 2, shape2 = 2)
    W[i, ] <- w / sum(w)   # enforce sum = 1
  }
  return(W)
}

#Compute ranks
compute_ranks<-function(scores, weights){
  weighted_score<-scores %*% weights
  rank(-weighted_score, ties.method = "average")
}

#Compute RSI
compute_RSI<-function(rank_matrix){
  m<-nrow(rank_matrix)
  rank_variances<-apply(rank_matrix, 1, var)
  RSI<-1 -(12 * sum(rank_variances))/(m * (m^2 - 1))
  return(RSI)
}

#Compute equal-weight central ranking
compute_central_ranking_equal<-function(score_matrix){
  n_scores<-ncol(score_matrix)
  w_eq<-rep(1/n_scores, n_scores)
  central_score<-score_matrix %*% w_eq
  data.frame(basin_index  = 1:nrow(score_matrix), central_score = as.numeric(central_score),central_rank  = rank(-central_score, ties.method = "average"))
}

#Compute mean central ranking
compute_central_ranking_mc<-function(score_matrix, w){
  w_mean<-colMeans(w)
  central_score<-score_matrix %*% w_mean
  data.frame(basin_index  = 1:nrow(score_matrix), central_score = as.numeric(central_score), central_rank  = rank(-central_score, ties.method = "average"))
}

#RSI Analysis
run_RSI_analysis<-function(df, huc12 ="HUC12", n_draws =500){
  prep<-prepare_score_matrix(df, huc12)
  score_matrix<-prep$score_matrix
  basin_ids<-prep$huc12
  
  w<-sample_weights(ncol(score_matrix), n_draws)
  rank_matrix<-matrix(NA, nrow = nrow(score_matrix), ncol = nrow(w))
  
  for (i in 1:nrow(w)){
    rank_matrix[, i]<-compute_ranks(score_matrix, w[i, ])
  }
  
  RSI_value<-compute_RSI(rank_matrix)
  central_equal<-compute_central_ranking_equal(score_matrix)
  central_mc<-compute_central_ranking_mc(score_matrix, w)
  
  central_equal$basin_id<-basin_ids
  central_mc$basin_id<-basin_ids
  list(RSI = RSI_value, n_basins =nrow(score_matrix), rank_sd = apply(rank_matrix, 1, sd),
       central_equal = central_equal, central_mc = central_mc, rank_matrix = rank_matrix)
}

#Running RSI and saving results
spc_RSI<-as.data.frame(run_RSI_analysis(spc_var))
write.csv(spc_RSI, paste0("E:\\OSU\\0PR_MethodR\\Outputs\\RSI_space_", Sys.Date(),".csv"), row.names =F)

alt_RSI<-as.data.frame(run_RSI_analysis(alt_var))
write.csv(alt_RSI, paste0("E:\\OSU\\0PR_MethodR\\Outputs\\RSI_alteration_", Sys.Date(),".csv"), row.names =F)

sed_RSI<-as.data.frame(run_RSI_analysis(sed_var))
write.csv(sed_RSI, paste0("E:\\OSU\\0PR_MethodR\\Outputs\\RSI_sediment_", Sys.Date(),".csv"), row.names =F)

RPI_RSI<-as.data.frame(run_RSI_analysis(all_indices))
write.csv(RPI_RSI, paste0("E:\\OSU\\0PR_MethodR\\Outputs\\RSI_RPI_", Sys.Date(),".csv"), row.names =F)

primary_RES<-rbind(spc_RSI[1,1:2],alt_RSI[1,1:2],sed_RSI[1,1:2],RPI_RSI[1,1:2])
primary_RES$index<-c("spc","alt","sed","rpi")
write.csv(primary_RES, paste0("E:\\OSU\\0PR_MethodR\\Outputs\\RSI_primary_", Sys.Date(),".csv"), row.names =F)

#### Step 3 - K-medoids Clustering Analysis ####
#Removing HUs without priority values
df_total<-merge(df_log, all_indices, by = "HUC12", all.x = TRUE)
df_nowght<-df_total[!is.na(df_total$RPI),]
write.csv(df_nowght, paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\anadf_rpionly_TC_nowght", Sys.Date(), ".csv"), row.names = F)

#Scale data
row.names(df_nowght)<-df_nowght$HUC12
df_scaled<-scale(df_nowght[,-1])

#Checking k-values
fviz_nbclust(df_scaled, pam, method = "wss") #Elbow
ggsave(paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\WSS_plot_medoid", Sys.Date(),".png"), width = 8, height = 6, dpi = 600)

fviz_nbclust(df_scaled, pam, method='silhouette') #Silhouette 
ggsave(paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\silhouette_plot_medoid", Sys.Date(),".png"), width = 8, height = 6, dpi = 600)

fviz_gap_stat(clusGap(df_scaled, FUN = pam, K.max = 15, B = 50)) #Gap Static
ggsave(paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\gapstatic_plot_medoid", Sys.Date(),".png"), width = 8, height = 6, dpi = 600)

#Balance Check range of k values - CV close to 0 are the most balanced
k_values<-2:10
cv_results<-data.frame(k = k_values, cv = NA,sd = NA, mean_size = NA) 
for (i in seq_along(k_values)) {
  pam_fit<-pam(df_scaled, k = k_values[i])
  cluster_sizes<-table(pam_fit$clustering)
  cv_results$sd[i]<-sd(cluster_sizes)
  cv_results$mean_size[i]<-mean(cluster_sizes)
  cv_results$cv[i]<-sd(cluster_sizes) / mean(cluster_sizes)}
write.csv(cv_results,paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\cv_balance_RES_",Sys.Date(),".csv"))

#K-medoids Cluster
kmed_cluster<-pam(df_scaled, k = 4)
clst<-as.data.frame(kmed_cluster$cluster)
clst$HUC12<-rownames(df_scaled)
#After seeing plot I want to relabel the clusters so that the RPI averages are in ascending order, such that cluster four -> cluster one, and clst 1-3 get 1 added to their label.
clst$relabeled_clst<- ifelse(clst$`kmed_cluster$cluster` == 4, 1, clst$`kmed_cluster$cluster` + 1)
write.csv(clst, paste0("E:\\OSU\\0PR_MethodR\\Outputs\\clustergrps_kmeds_TC_", Sys.Date(),".csv"), row.names=F)

#### Step 4 - Data visualization for variable contribution to RPI ####
#Binding variables and RPI values 
norm_Vars<-merge(normdf, clst, by ="HUC12")
norm_Vars<-norm_Vars[!duplicated(norm_Vars$HUC12), ]
rpi_val<-df_total[,c(1,15)]
norm_Vars_RPI<-merge(norm_Vars, rpi_val, by ="HUC12")

#Restructuring data
per_Vars<- norm_Vars_RPI %>%
  select(HUC12, relabeled_clst, TC, IFI, leeves, WHP, LS, sedyld, PFA, FA, PWAC, PWA, RPI)

per_Vars<-per_Vars %>%
  group_by(HUC12) %>%
  mutate(across(c(TC, IFI, leeves, WHP, LS, sedyld, PFA, FA, PWAC, PWA), ~ . / RPI))

clust_Vars<-per_Vars[,-c(1)]

avgper_Vars<-clust_Vars%>%
  group_by(relabeled_clst) %>%
  summarise(across(where(is.numeric), mean, na.rm=T)) %>%
  mutate(across(c(TC, IFI, leeves, WHP, LS, sedyld, PFA, FA, PWAC, PWA), ~ . *100))
avgper_Vars$RPI<-round(avgper_Vars$RPI, 4)

names(avgper_Vars)<-c("cluster","Tc", "IFI", "Ld", "WHP", "LS", "S", "PR", "Fp", "WAg", "PW", "RPI")

melted_df<-reshape2::melt(avgper_Vars, id.vars = c("RPI", "cluster"))

#Plot scale factor for dual plotting of RPI values and variable percentages
scale_factor <- 75/max(norm_Vars_RPI$RPI)

#Generating mean RPI values for clusters
summary_stats<-norm_Vars_RPI %>%
  group_by(cluster = relabeled_clst) %>%
  summarise(mean_RPI = mean(RPI),n = n()) %>%
  mutate(mean_scaled = mean_RPI * scale_factor)

#Plot colors
var_colors<-c("#25166A","#3B71D2","#A1B5DA","#8F4F33","#B96948","#E6A477", "#183F2D", "#5F7A3B","#A9B975","#DDDEBE")

cluster_colors<-c("1" = "#828282", "2" = "#CC79B2","3" = "#5A2A5A","4" = "#FFAA00")

#Plot
ggplot()+
  geom_bar(data = melted_df, aes(x = cluster, y = value, fill = variable),stat = "identity", width = 0.2, alpha = 0.9)+
      scale_fill_manual(values = var_colors, name = "")+ new_scale_fill()+
  geom_violin(data = norm_Vars_RPI, aes(x = relabeled_clst, y = RPI * scale_factor, group = factor(relabeled_clst),
      fill = factor(relabeled_clst)), alpha = 0.6, width = 1, color = "black")+
  scale_fill_manual(values = cluster_colors, name = "") +
  geom_point(data = summary_stats,aes(x = cluster, y = mean_scaled),color = "black", size = 3, shape = 1, stroke = 1)+
  geom_text(data = summary_stats, aes(x = cluster, y = mean_scaled,label = paste0(round(mean_RPI, 2))), vjust = -0.8, size = 3, lineheight = 1.75, fontface = "bold")+
  scale_y_continuous(name = "Proportion of RPI (%)",sec.axis = sec_axis(~ . / scale_factor, name = "RPI distribution"))+
  theme_minimal()+ theme(legend.position = "bottom", legend.direction = "horizontal", legend.key.size = unit(0.5, "cm"),
    axis.title.x = element_blank(), axis.text.x  = element_blank(), axis.ticks.x = element_blank())

#Saving Plot
ggsave(paste0("E:\\OSU\\0PR_MethodR\\Outputs\\clusterplot_relabeled", Sys.Date(),".png"), width = 8, height = 6, dpi = 600)