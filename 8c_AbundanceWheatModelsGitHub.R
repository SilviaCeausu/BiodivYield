#############################################################################
##############################################################################
###                                                                        ###
##############      ABUNDANCE MODELS - Wheat        ################### 
###                                                                        ###
##############################################################################
##############################################################################

#This script runs the abundance models for wheat yield based on the Earthstat and MapSPAM data. 

dataDir <- "5_ModelDataframes/"

outDir <- "8_AbundanceModelOutputs/"
SuppTabsFigsDir <- "11_Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)
if(!dir.exists(SuppTabsFigsDir)) dir.create(SuppTabsFigsDir)

#Packages
library(raster)
library(sp)
library(rgdal)
library(predictsFunctions)
library(StatisticalModels)
library(ncdf4)
library(scales)
library(performance)
library(influence.ME)
library(glmmTMB)
library(car)
library(stats)
#library(plotrix)
library(unikn)
library(tidyr)
library(ggplot2)
library(stringi)
library(MuMIn)
library(stringi)
library(maps)


#run my functions
source("00a_Functions14092023.R")
source("00d_GLMERSelect_weights15062021.R")
source("00e_PlotDataGLMER_TMB11072023.R")
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))
source("00g_GlmmTMB_predict_edit.R")


############################################################
############################################################
#                                                          #
####  Upload and pre-process the data for all models    ####
#                                                          #
############################################################
############################################################


#This function prepares the data to be used in the statistical models by: 
#-downloading the data frame
#-name the columns in a standardised way
#-removing the NAs from the data
#-scaling the area fractions
#-splitting the biomes in only two groups
#-filter by Earthstat quality score, keeping only values of 0.75 (state level census data), 1 (county level census data)


WheatModelDF_EarthstatBoku_Ab <- data_prep.func(resp_variable="Log_total_abundance",
                                                crop = "wheat",
                                                variables = c("Earthstat_yield",
                                                                     "Earthstat_buffer3x3diff", 
                                                                     "BOKU_subsistence",
                                                                     "CropShannon", 
                                                                     "hum_occ_resampled", 
                                                                     "per_nat_resampled", 
                                                                     "per_nat3x3_diff",
                                                                     "annual_mean_temp_resampled", 
                                                                     "annual_precip_resampled" 
                                                ),
                                                data_location = "5_ModelDataframes/WheatModelDF_Earthstat.csv",
                                                model_type="Earthstat"
)



############################################################
############################################################
#                                                          #
####  EarthSTAT yield data - Epic-BOKU subsistence      ####
#                                                          #
############################################################
############################################################

# - check variable distributions
# - rescale
# - calculate correlations

par(mfrow = c(3,5))

hist(WheatModelDF_EarthstatBoku_Ab[,c("Earthstat_yield",
                                      "Earthstat_buffer3x3diff", 
                                      "BOKU_subsistence2000",
                                      "CropShannon", 
                                      "hum_occ_resampled", 
                                      "per_nat_resampled", 
                                      "per_nat3x3_diff",
                                      "annual_mean_temp_resampled", 
                                      "annual_precip_resampled",
                                      "MapSPAM_yield",
                                      "MapSPAM_buffer3x3diff",
                                      "MapSPAM_subsistence",
                                      "BOKU_subsistence",
                                      "MapSPAM_subsistence2000"
)
])

#and if we want to save the histograms:

# pdf(file = paste0(outDir, "wheat_ES_v_distr.pdf"))
# 
# 
# par(mfrow = c(3,5))
# 
# hist(WheatModelDF_EarthstatBoku_Ab[,c("Earthstat_yield",
#                                       "Earthstat_buffer3x3diff", 
#                                       "BOKU_subsistence2000",
#                                       "CropShannon", 
#                                       "hum_occ_resampled", 
#                                       "per_nat_resampled", 
#                                       "per_nat3x3_diff",
#                                       "annual_mean_temp_resampled", 
#                                       "annual_precip_resampled",
#                                       "MapSPAM_yield",
#                                       "MapSPAM_buffer3x3diff",
#                                       "MapSPAM_subsistence",
#                                       "BOKU_subsistence",
#                                       "MapSPAM_subsistence2000"
# )
# ])

# 
# dev.off()

#log transform those ones that need transforming - precipitation, human occupation and BOKU_subsistence in this case
#tail on the left: log(constant  - x)
#tail on the right: log(x)
#tail on the right
table(WheatModelDF_EarthstatBoku_Ab$annual_precip_resampled == 0) #no 0s so no need to add a constant to the current values
WheatModelDF_EarthstatBoku_Ab$annual_precip_resampled_log <- log(WheatModelDF_EarthstatBoku_Ab$annual_precip_resampled)

table(WheatModelDF_EarthstatBoku_Ab$BOKU_subsistence == 0) #no 0s so no need to add a constant to the current values
WheatModelDF_EarthstatBoku_Ab$BOKU_subsistence_log <- log(WheatModelDF_EarthstatBoku_Ab$BOKU_subsistence)

table(WheatModelDF_EarthstatBoku_Ab$BOKU_subsistence2000 == 0) #no 0s so no need to add a constant to the current values
WheatModelDF_EarthstatBoku_Ab$BOKU_subsistence2000_log <- log(WheatModelDF_EarthstatBoku_Ab$BOKU_subsistence2000)

table(WheatModelDF_EarthstatBoku_Ab$MapSPAM_subsistence == 0) #0s present so I need to add a constant to the current values
WheatModelDF_EarthstatBoku_Ab$MapSPAM_subsistence_log <- log(WheatModelDF_EarthstatBoku_Ab$MapSPAM_subsistence + 0.01)

table(WheatModelDF_EarthstatBoku_Ab$MapSPAM_subsistence2000 == 0) #0s present so I need to add a constant to the current values
WheatModelDF_EarthstatBoku_Ab$MapSPAM_subsistence2000_log <- log(WheatModelDF_EarthstatBoku_Ab$MapSPAM_subsistence2000 + 0.01)

table(WheatModelDF_EarthstatBoku_Ab$MapSPAM_yield == 0) #no 0s so no need to add a constant to the current values
WheatModelDF_EarthstatBoku_Ab$MapSPAM_yield_log <- log(WheatModelDF_EarthstatBoku_Ab$MapSPAM_yield)

#tail on the left. I subtract x from 1.01*max(x)
table(WheatModelDF_EarthstatBoku_Ab$hum_occ_resampled == 0) #0s present 
WheatModelDF_EarthstatBoku_Ab$hum_occ_resampled_log <- log(2005 - WheatModelDF_EarthstatBoku_Ab$hum_occ_resampled)




#centre and standardise variables

for(v in c("Earthstat_yield",
           "Earthstat_buffer3x3diff", 
           "BOKU_subsistence2000_log",
           "CropShannon", 
           "hum_occ_resampled_log", 
           "per_nat_resampled", 
           "per_nat3x3_diff",
           "annual_mean_temp_resampled", 
           "annual_precip_resampled_log",
           #variables used in robustness check models
           "MapSPAM_yield_log",
           "MapSPAM_buffer3x3diff",
           "MapSPAM_subsistence_log",
           "BOKU_subsistence_log",
           "MapSPAM_subsistence2000_log")) {
  WheatModelDF_EarthstatBoku_Ab[,paste0(v, "_rs")] <- StdCenterPredictor(WheatModelDF_EarthstatBoku_Ab[,v])
}

#check correlations between variables
WheatModelDF_EarthstatBoku_Ab_cor <-check_corr.func(data = WheatModelDF_EarthstatBoku_Ab, variables = c("Earthstat_yield_rs",
                                                                                                        "Earthstat_buffer3x3diff_rs", 
                                                                                                        "BOKU_subsistence2000_log_rs",
                                                                                                        "CropShannon_rs", 
                                                                                                        "hum_occ_resampled_log_rs", 
                                                                                                        "per_nat_resampled_rs", 
                                                                                                        "per_nat3x3_diff_rs",
                                                                                                        "annual_mean_temp_resampled_rs", 
                                                                                                        "annual_precip_resampled_log_rs",
                                                                                                        #variables used in robustness check models
                                                                                                        "MapSPAM_yield_log_rs",
                                                                                                        "MapSPAM_buffer3x3diff_rs",
                                                                                                        "MapSPAM_subsistence_log_rs",
                                                                                                        "BOKU_subsistence_log_rs",
                                                                                                        "MapSPAM_subsistence2000_log_rs"), 
                                                    viz = 5)

# variable1                   variable2 cor_value
# 41         BOKU_subsistence_log_rs BOKU_subsistence2000_log_rs 0.9508496  #not in the same model
# 168 MapSPAM_subsistence2000_log_rs  MapSPAM_subsistence_log_rs 0.9291626  #not in the same model
# 10            MapSPAM_yield_log_rs          Earthstat_yield_rs 0.7753696  #not in the same model
# 37  annual_precip_resampled_log_rs BOKU_subsistence2000_log_rs 0.5310970
# 79  annual_precip_resampled_log_rs        per_nat_resampled_rs 0.5240624

#no correlation above 0.6

############################################################
#                                                          #
####              Model selection                       ####
#                                                          #
############################################################


inter_wheat_EarthstatBoku = c("poly(Earthstat_yield_rs,1):poly(BOKU_subsistence2000_log_rs,1)",
                              "poly(Earthstat_yield_rs,1):poly(per_nat_resampled_rs,1)", 
                              "poly(Earthstat_yield_rs,1):LandUse",
                              "poly(Earthstat_yield_rs,1):biome2groups",
                              "poly(BOKU_subsistence2000_log_rs,1):LandUse", 
                              "poly(BOKU_subsistence2000_log_rs,1):biome2groups"
)

WheatEarthstatBoku_select_Ab<-GLMERSelect_weights(modelData = WheatModelDF_EarthstatBoku_Ab,responseVar = "Log_total_abundance",
                                               fitFamily = "gaussian",
                                               fixedFactors = c("LandUse", "biome2groups"),
                                               fixedTerms = list(Earthstat_yield_rs = 1, 
                                                                 Earthstat_buffer3x3diff_rs = 1, 
                                                                 BOKU_subsistence2000_log_rs = 1, 
                                                                 CropShannon_rs = 1,
                                                                 hum_occ_resampled_log_rs = 1,
                                                                 per_nat_resampled_rs = 1, 
                                                                 per_nat3x3_diff_rs = 1,  
                                                                 annual_mean_temp_resampled_rs = 1,
                                                                 annual_precip_resampled_log_rs = 1
                                               ),
                                               fixedInteractions = inter_wheat_EarthstatBoku, 
                                               randomStruct = "(1|SS)+(1|SSB)",
                                               verbose = TRUE,
                                               optimizer = "nlminbwrap", 
                                               maxIters = 2e6,
                                               wghts = "Earthstat_area_fraction_scaled")


saveRDS(WheatEarthstatBoku_select_Ab, file = paste0(outDir, "WheatEarthstatBoku_select_Ab.rds"))

#formula
WheatEarthstatBoku_Abform <- WheatEarthstatBoku_select_Ab[[4]]
WheatEarthstatMapSPAM_Abform <- gsub(pattern = "BOKU_subsistence2000_log_rs", replacement = "MapSPAM_subsistence2000_log_rs", x = WheatEarthstatBoku_Abform)
WheatMapSPAMMapSPAM_Abform <- gsub(pattern = "BOKU_subsistence2000_log_rs", replacement = "MapSPAM_subsistence_log_rs", 
                                  x = gsub(pattern = "Earthstat_yield_rs", replacement = "MapSPAM_yield_log_rs", 
                                           x = gsub(pattern = "Earthstat_buffer3x3diff_rs", replacement = "MapSPAM_buffer3x3diff_rs", x = WheatEarthstatBoku_Abform)))
WheatMapSPAMBoku_Abform <- gsub(pattern = "MapSPAM_subsistence_log_rs", replacement = "BOKU_subsistence_log_rs", x = WheatMapSPAMMapSPAM_Abform)

#datasets for robustness checks with MapSPAM yield and/or MapSPAM subsistence
covar <- c("CropShannon","hum_occ_resampled","per_nat_resampled","per_nat3x3_diff", "annual_mean_temp_resampled", "annual_precip_resampled")
WheatModelDF_EarthstatMapSPAM_Ab <- WheatModelDF_EarthstatBoku_Ab[complete.cases(WheatModelDF_EarthstatBoku_Ab[,c("Earthstat_yield", "MapSPAM_subsistence2000", covar)]),]
WheatModelDF_MapSPAMMapSPAM_Ab <- WheatModelDF_EarthstatBoku_Ab[complete.cases(WheatModelDF_EarthstatBoku_Ab[,c("MapSPAM_yield", "MapSPAM_subsistence", covar)]),]
WheatModelDF_MapSPAMBoku_Ab <- WheatModelDF_EarthstatBoku_Ab[complete.cases(WheatModelDF_EarthstatBoku_Ab[,c("MapSPAM_yield", "BOKU_subsistence", covar)]),]


############################################################
############################################################
#                                                          #
####  Map of PREDICTS sites for Earthstat and MapSPAM   ####
#                                                          #
############################################################
############################################################

# plot the raster in ggplot
world_map <- map_data("world")

dfs<-list(WheatModelDF_MapSPAMMapSPAM_Ab, 
          WheatModelDF_EarthstatBoku_Ab
)

crop.names<-c("Wheat_MapSPAM_Ab", 
              "Wheat_Earthstat_Ab"
)

# maps of sites
for (i in 1:length(dfs)){
  myDf<-dfs[[i]]
  p1 <-ggplot() +
    geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  linewidth = 0.1) + 
    geom_point(data = myDf, mapping = aes(x = Longitude_WGS84, y = Latitude_WGS84, colour = biome2groups, fill = biome2groups), shape = 21) +
    scale_color_manual(name = "biome2groups", values = c("non-tropical" = "blue","tropical" = "red"))+
    scale_fill_manual(name = "biome2groups", values = c("non-tropical" = "blue","tropical" = "red"))+
    theme(axis.title = element_blank(), 
          plot.background = element_blank(), 
          panel.background = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank()) +
    ggtitle(paste("S", i, crop.names[i]))+
    coord_cartesian(ylim = c(-50, 90))+ 
    guides(fill=guide_legend(title="Biomes"), color=guide_legend(title="Biomes"))
  # save plot
  ggsave(filename = paste0(SuppTabsFigsDir, "/PREDICTS_points_map_", crop.names[i],".pdf"), height = 4, width = 8)
}

############################################################
############################################################
#                                                          #
####      Prepare all data for visualisations           ####
#                                                          #
############################################################
############################################################

#List of continuous effects for all the models
WheatContEffects_list <- ContEffectsList_func(formulas.ls = c(WheatEarthstatBoku_Abform,
                                                              WheatEarthstatMapSPAM_Abform,
                                                              WheatMapSPAMMapSPAM_Abform,
                                                              WheatMapSPAMBoku_Abform), 
                                             main_effect = c("Earthstat_yield_rs",
                                                             "Earthstat_yield_rs", 
                                                             "MapSPAM_yield_log_rs",
                                                             "MapSPAM_yield_log_rs"
                                             ))


#Run the estimate extraction function and save the data
WheatEstimates_Ab <- EstimateExtracton_func(yield_subsist_combos = c("EarthstatBoku", "EarthstatMapSPAM", "MapSPAMMapSPAM", "MapSPAMBoku"), 
                                            OrigFormulas = list(WheatEarthstatBoku_Abform,
                                                                WheatEarthstatMapSPAM_Abform,
                                                                WheatMapSPAMMapSPAM_Abform,
                                                                WheatMapSPAMBoku_Abform),                                         
                                            OrigDat = list(WheatModelDF_EarthstatBoku_Ab, WheatModelDF_EarthstatMapSPAM_Ab, WheatModelDF_MapSPAMMapSPAM_Ab, WheatModelDF_MapSPAMBoku_Ab),
                                            crop.name = "Wheat", 
                                            contEffects_list = WheatContEffects_list,
                                            fam = "gaussian",
                                            logLink = "e",
                                            resp.var = "Log_total_abundance",
                                            interval = c(3, 4),
                                            wgts = c("Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled", "Earthstat_area_fraction_scaled")
                                            )

WheatEstimates_Ab[[7]]

# Subsistence        Biome    Primary vegetation ES           Cropland ES Primary vegetation MS           Cropland MS
# 1         Boku     Tropical  -29.827(-32.03,-27.552) -6.846(-7.632,-6.053) -6.247(-7.777,-4.691) -3.626(-4.766,-2.472)
# 2         Boku Non-tropical  -29.827(-32.03,-27.552) -6.846(-7.632,-6.053) -6.247(-7.777,-4.691) -3.626(-4.766,-2.472)
# 3         Boku R2CommonData                    0.049                 0.049                 0.027                 0.027
# 4         Boku          R2m                    0.137                 0.137                 0.136                 0.136
# 5         Boku          R2c                    0.521                 0.521                 0.505                 0.505
# 6      MapSPAM     Tropical -21.389(-23.207,-19.529) -4.232(-4.867,-3.592)   0.545(-0.372,1.471) -0.805(-1.551,-0.054)
# 7      MapSPAM Non-tropical -21.389(-23.207,-19.529) -4.232(-4.867,-3.592)   0.545(-0.372,1.471) -0.805(-1.551,-0.054)
# 8      MapSPAM R2CommonData                    0.042                 0.042                 0.032                 0.032
# 9      MapSPAM          R2m                    0.123                 0.123                 0.138                 0.138
# 10     MapSPAM          R2c                    0.504                 0.504                 0.516                 0.516

saveRDS(WheatEstimates_Ab, file = paste0(outDir, "WheatEstimates_Ab.rds"))



