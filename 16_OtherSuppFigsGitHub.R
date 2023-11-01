##########################################################
####    SPECIES RICHNESS PROJECTIONs  ################### 
##########################################################

library(raster)
library(sp)
library(rgdal)
library(predictsFunctions)
library(StatisticalModels)
library(ncdf4)
library(scales)
library(rgeos)
library(influence.ME)
library(glmmTMB)
library(car)
library(stats)
library(maps)
library(ggplot2)
library(cowplot)
library(patchwork)
library(flextable)

source("00a_Functions14092023.R")
source("00d_GLMERSelect_weights15062021.R")
source("00e_PlotDataGLMER_TMB11072023.R")
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))
source("glmmTMB_predict_edit.R")
source("PlotGLMERContinuous_edit20052021_edit30062021.R")



SRdataDir <- "7_SpeciesRichnessModelOutputs/"
AbdataDir <- "8_AbundanceModelOutputs/"
RCARdataDir <- "9_RCARModelOutputs/"

outDir <- "11_Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)

#upload data
MaizeEstimatesSR<-readRDS(paste0(SRdataDir, "MaizeEstimates_SR.rds"))
SoyEstimatesSR<-readRDS(paste0(SRdataDir, "SoyEstimates_SR.rds"))
WheatEstimatesSR<-readRDS(paste0(SRdataDir, "WheatEstimates_SR.rds"))
RiceEstimatesSR<-readRDS(paste0(SRdataDir, "RiceEstimates_SR.rds"))

MaizeEstimatesAb<-readRDS(paste0(AbdataDir, "MaizeEstimates_Ab.rds"))
SoyEstimatesAb<-readRDS(paste0(AbdataDir, "SoyEstimates_Ab.rds"))
WheatEstimatesAb<-readRDS(paste0(AbdataDir, "WheatEstimates_Ab.rds"))
RiceEstimatesAb<-readRDS(paste0(AbdataDir, "RiceEstimates_Ab.rds"))

MaizeEstimatesRCAR<-readRDS(paste0(RCARdataDir, "MaizeEstimates_RCAR.rds"))
SoyEstimatesRCAR<-readRDS(paste0(RCARdataDir, "SoyEstimates_RCAR.rds"))
WheatEstimatesRCAR<-readRDS(paste0(RCARdataDir, "WheatEstimates_RCAR.rds"))
RiceEstimatesRCAR<-readRDS(paste0(RCARdataDir, "RiceEstimates_RCAR.rds"))

#Models
MaizeModelSR <- readRDS(paste0(SRdataDir, "MaizeEarthstatBoku_select_SR.rds"))
SoyModelSR <- readRDS(paste0(SRdataDir, "SoyEarthstatBoku_select_SR.rds"))
WheatModelSR <- readRDS(paste0(SRdataDir, "WheatEarthstatBoku_select_SR.rds"))
RiceModelSR <- readRDS(paste0(SRdataDir, "RiceEarthstatBoku_select_SR.rds"))

MaizeModelAb <- readRDS(paste0(AbdataDir, "MaizeEarthstatBoku_select_Ab.rds"))
SoyModelAb <- readRDS(paste0(AbdataDir, "SoyEarthstatBoku_select_Ab.rds"))
WheatModelAb <- readRDS(paste0(AbdataDir, "WheatEarthstatBoku_select_Ab.rds"))
RiceModelAb <- readRDS(paste0(AbdataDir, "RiceEarthstatBoku_select_Ab.rds"))

MaizeModelRCAR <- readRDS(paste0(RCARdataDir, "MaizeEarthstatBoku_select_RCAR.rds"))
SoyModelRCAR <- readRDS(paste0(RCARdataDir, "SoyEarthstatBoku_select_RCAR.rds"))
WheatModelRCAR <- readRDS(paste0(RCARdataDir, "WheatEarthstatBoku_select_RCAR.rds"))
RiceModelRCAR <- readRDS(paste0(RCARdataDir, "RiceEarthstatBoku_select_RCAR.rds"))

PlotGLMERContinuous_TMB(model = RiceEarthstatBoku_select_SR[[1]],data = RiceModelDF_EarthstatBoku_SR,
                    effects = c("Earthstat_yield_log_rs","per_nat_resampled_rs"),byContEffect=NULL, #"per_nat_resampled_rs",
                    otherContEffects="BOKU_subsistence2000_rs",
                    otherFactors=list(LandUse = "Cropland"),xlab = "Log(yield)", ylab = "Per nat",#zlab = "Species richness",
                    byFactor=NULL,zlab=NULL,outDir=NULL,
                    logLink="e",plotRug=FALSE,seMultiplier=1.96,
                    params=list(),add=FALSE,xlim=NULL,ylim=NULL,
                    zlim=NULL,line.cols=NULL,line.types=NULL,
                    plotUncertainty=TRUE,nPanels=1,main="Interaction between % natural habitat and yield in the rice SR model",
                    yDiv=1,transformX=FALSE)


PlotGLMERContinuous_TMB(model = RiceEarthstatBoku_select_SR[[1]],data = RiceModelDF_EarthstatBoku_SR,
                        effects = c("Earthstat_yield_log_rs"),byContEffect="per_nat_resampled_rs",
                        otherContEffects="BOKU_subsistence2000_rs",
                        otherFactors=list(LandUse = "Cropland"),xlab = "Log(yield)", ylab = "Per nat",
                        byFactor=NULL,zlab=NULL,outDir=NULL,
                        logLink="e",plotRug=FALSE,seMultiplier=1.96,
                        params=list(),add=FALSE,xlim=NULL,ylim=NULL,
                        zlim=NULL,line.cols=NULL,line.types=NULL,
                        plotUncertainty=TRUE,nPanels=1,main=NULL,
                        yDiv=1,transformX=FALSE)

#plot the interaction between yield and percentage natural habitat
mod_list <- list(MaizeEstimatesSR[[1]][[1]], WheatEstimatesSR[[1]][[1]], RiceEstimatesSR[[1]][[1]])
  
data_list <- list(MaizeEstimatesSR[[2]][[1]], WheatEstimatesSR[[2]][[1]], RiceEstimatesSR[[2]][[1]])
  
eff_list <- list(c("Earthstat_yield_rs","per_nat_resampled_rs"), c("Earthstat_yield_rs","per_nat_resampled_rs"), c("Earthstat_yield_log_rs","per_nat_resampled_rs"))
  
ContEff_list <- list(c("Earthstat_buffer3x3diff_rs", "CropShannon_rs"), 
                     c("Earthstat_buffer3x3diff_rs", "per_nat3x3_diff_rs", "annual_mean_temp_resampled_rs", "annual_precip_resampled_log_rs", "BOKU_subsistence2000_log_rs"), 
                     c("BOKU_subsistence2000_rs"))
  
#MaizeEstimatesSR[[6]][[1]], WheatEstimatesSR[[6]][[1]], RiceEstimatesSR[[6]][[1]])
  
OtherFactor_list <- list(list(biome2groups = "tropical", LandUse = "Cropland"), list(biome2groups = "tropical", LandUse = "Cropland"), list(LandUse = "Cropland"))
  
crop_names <- c("maize", "wheat (cropland)", "rice")

xlab_list <- c("Yield", "Yield", "Log(Yield)")

letter_list <- c("A.", "B."," C.")
#byFactor_list <- list(NULL, "LandUse", NULL)

tiff(filename = paste0(outDir, "YieldPerNatSRinteraction.tiff"), width=35, height=20, units="cm", res=300)
par(mfrow = c(2,2))
#par(mai = c(1, 1, 1, 1))
#par(omi = c(1, 1, 1, 1))
for (i in 1:length(crop_names)){
  PlotGLMERContinuous_TMB(model = mod_list[[i]],data = data_list[[i]],
                          effects = eff_list[[i]],byContEffect=NULL, 
                          otherContEffects=ContEff_list[[i]],
                          otherFactors=OtherFactor_list[[i]],xlab = xlab_list[i], ylab = "Per nat",#zlab = "Species richness",
                          byFactor=NULL,zlab="Species richness",outDir=NULL,
                          logLink="e",plotRug=FALSE,seMultiplier=1.96,
                          params=list(),add=FALSE,xlim=NULL,ylim=NULL,
                          zlim=NULL,line.cols=NULL,line.types=NULL,
                          plotUncertainty=TRUE,nPanels=1,
                          yDiv=1,transformX=FALSE)

# mtext(text = paste0("Interaction between % natural habitat\n and yield in the ", 
#                     crop_names[i], " SR model"), side = 3, line = 1, outer = TRUE)
  title(main = paste0(letter_list[i], " Interaction between % natural habitat\n and yield in the ", 
                     crop_names[i], " SR model"))
}

PlotGLMERContinuous_TMB(model = mod_list[[2]],data = data_list[[2]],
                        effects = eff_list[[2]],byContEffect=NULL, 
                        otherContEffects=ContEff_list[[2]],
                        otherFactors=list(biome2groups = "tropical", LandUse = "Primary vegetation"),
                        xlab = xlab_list[2], ylab = "Per nat",
                        byFactor=NULL,zlab="Species richness",outDir=NULL,
                        logLink="e",plotRug=FALSE,seMultiplier=1.96,
                        params=list(),add=FALSE,xlim=NULL,ylim=NULL,
                        zlim=NULL,line.cols=NULL,line.types=NULL,
                        plotUncertainty=TRUE,nPanels=1,
                        yDiv=1,transformX=FALSE)

title(main = paste0("D. Interaction between % natural habitat\n and yield in the wheat (primary vegetation) SR model"))
dev.off()

##################
##################
##################
#Abundance
#plot the interaction between yield and percentage natural habitat
mod_list <- list(MaizeEstimatesAb[[1]][[1]], SoyEstimatesAb[[1]][[1]], WheatEstimatesAb[[1]][[1]], RiceEstimatesAb[[1]][[1]])

data_list <- list(MaizeEstimatesAb[[2]][[1]], SoyEstimatesAb[[2]][[1]], WheatEstimatesAb[[2]][[1]], RiceEstimatesAb[[2]][[1]])

eff_list <- list(c("Earthstat_yield_rs","per_nat_resampled_rs"), 
                 c("Earthstat_yield_rs","per_nat_resampled_rs"), 
                 c("Earthstat_yield_rs","per_nat_resampled_rs"), 
                 c("Earthstat_yield_log_rs","per_nat_resampled_rs"))

ContEff_list <- list(c("Earthstat_buffer3x3diff_rs", "CropShannon_rs", "hum_occ_resampled_log_rs", "BOKU_subsistence2000_log_rs", "per_nat3x3_diff_rs"), 
                     c("CropShannon_rs", "BOKU_subsistence2000_rs"), 
                     c("Earthstat_buffer3x3diff_rs", "annual_precip_resampled_log_rs", "BOKU_subsistence2000_log_rs"), 
                     c("BOKU_subsistence2000_rs", "hum_occ_resampled_log_rs", "annual_mean_temp_resampled_log_rs"))

#MaizeEstimatesAb[[6]][[1]], WheatEstimatesAb[[6]][[1]], RiceEstimatesAb[[6]][[1]])

OtherFactor_list <- list(list(biome2groups = "tropical", LandUse = "Cropland"), 
                         list(biome2groups = "tropical", LandUse = "Cropland"), 
                         list(biome2groups = "tropical", LandUse = "Cropland"), 
                         list(LandUse = "Cropland"))

crop_names <- c("maize", "soybean", "wheat", "rice")

xlab_list <- c("Yield", "Yield", "Yield", "Log(Yield)")

letter_list <- c("A.", "B."," C.", "D")
#byFactor_list <- list(NULL, "LandUse", NULL)

tiff(filename = paste0(outDir, "YieldPerNatAbinteraction.tiff"), width=35, height=20, units="cm", res=300)
par(mfrow = c(2,2))
#par(mai = c(1, 1, 1, 1))
#par(omi = c(1, 1, 1, 1))
for (i in 1:length(crop_names)){
  PlotGLMERContinuous_TMB(model = mod_list[[i]],data = data_list[[i]],
                          effects = eff_list[[i]],byContEffect=NULL, 
                          otherContEffects=ContEff_list[[i]],
                          otherFactors=OtherFactor_list[[i]],xlab = xlab_list[i], ylab = "Per nat",#zlab = "Species richness",
                          byFactor=NULL,zlab="Species richness",outDir=NULL,
                          logLink="e",plotRug=FALSE,seMultiplier=1.96,
                          params=list(),add=FALSE,xlim=NULL,ylim=NULL,
                          zlim=NULL,line.cols=NULL,line.types=NULL,
                          plotUncertainty=TRUE,nPanels=1,
                          yDiv=1,transformX=FALSE)
  
  # mtext(text = paste0("Interaction between % natural habitat\n and yield in the ", 
  #                     crop_names[i], " Ab model"), side = 3, line = 1, outer = TRUE)
  title(main = paste0(letter_list[i], " Interaction between % natural habitat\n and yield in the ", 
                      crop_names[i], " Ab model"))
}

dev.off()

##################
##################
##################
#RCAR
#plot the interaction between yield and percentage natural habitat
mod_list <- list(MaizeEstimatesRCAR[[1]][[1]], SoyEstimatesRCAR[[1]][[1]], RiceEstimatesRCAR[[1]][[1]])

data_list <- list(MaizeEstimatesRCAR[[2]][[1]], SoyEstimatesRCAR[[2]][[1]], RiceEstimatesRCAR[[2]][[1]])

eff_list <- list(c("Earthstat_yield_rs","per_nat_resampled_rs"), 
                 c("Earthstat_yield_rs","per_nat_resampled_rs"), 
                 c("Earthstat_yield_log_rs","per_nat_resampled_rs"))

ContEff_list <- list(c("BOKU_subsistence2000_log_rs"), 
                     c("BOKU_subsistence2000_rs"), 
                     c("BOKU_subsistence2000_rs"))

#MaizeEstimatesRCAR[[6]][[1]], WheatEstimatesRCAR[[6]][[1]], RiceEstimatesRCAR[[6]][[1]])

OtherFactor_list <- list(list(biome2groups = "tropical", LandUse = "Cropland"), 
                         list(biome2groups = "tropical", LandUse = "Cropland"), 
                         list(biome2groups = "tropical", LandUse = "Cropland"))

crop_names <- c("maize", "soybean", "rice")

xlab_list <- c("Yield", "Yield", "Log(Yield)")

letter_list <- c("A.", "B."," C.")
#byFactor_list <- list(NULL, "LandUse", NULL)

tiff(filename = paste0(outDir, "YieldPerNatRCARinteraction.tiff"), width=35, height=20, units="cm", res=300)
par(mfrow = c(2,2))
#par(mai = c(1, 1, 1, 1))
#par(omi = c(1, 1, 1, 1))
for (i in 1:length(crop_names)){
  PlotGLMERContinuous_TMB(model = mod_list[[i]],data = data_list[[i]],
                          effects = eff_list[[i]],byContEffect=NULL, 
                          otherContEffects=ContEff_list[[i]],
                          otherFactors=OtherFactor_list[[i]],xlab = xlab_list[i], ylab = "Per nat",#zlab = "Species richness",
                          byFactor=NULL,zlab="Species richness",outDir=NULL,
                          logLink="e",plotRug=FALSE,seMultiplier=1.96,
                          params=list(),add=FALSE,xlim=NULL,ylim=NULL,
                          zlim=NULL,line.cols=NULL,line.types=NULL,
                          plotUncertainty=TRUE,nPanels=1,
                          yDiv=1,transformX=FALSE)
  
  # mtext(text = paste0("Interaction between % natural habitat\n and yield in the ", 
  #                     crop_names[i], " RCAR model"), side = 3, line = 1, outer = TRUE)
  title(main = paste0(letter_list[i], " Interaction between % natural habitat\n and yield in the ", 
                      crop_names[i], " RCAR model"))
}

dev.off()

#################
#################
#################

formulas<- c(MaizeModelSR[["final.call"]], SoyModelSR[["final.call"]], WheatModelSR[["final.call"]], RiceModelSR[["final.call"]],
             MaizeModelAb[["final.call"]], SoyModelAb[["final.call"]], WheatModelAb[["final.call"]], RiceModelAb[["final.call"]],
             MaizeModelRCAR[["final.call"]], SoyModelRCAR[["final.call"]], WheatModelRCAR[["final.call"]], RiceModelRCAR[["final.call"]])

resp_var <- c(rep("Species richness", 4), rep("Total abundance", 4), rep("RCAR 55km", 4))

crops <- rep(c("Maize", "Soy", "Wheat", "Rice"), 3)

formulas_tab <- data.frame(cbind(ResponseVariable = resp_var, Crops = crops, Formula = formulas))
formulas_ft <- flextable(formulas_tab) %>%
  merge_at(i = 1:4, j = 1) %>%
  merge_at(i = 5:8, j = 1) %>%
  merge_at(i = 9:12, j = 1) %>%
  set_header_labels(values = c("Response variable", "Crop", "Formula"))

save_as_docx(formulas_ft, path = paste0(outDir, "formulas_tab.docx")) 

#################
#################
#################
SignVar <- c(MaizeEstimatesSR[[6]][[1]], SoyEstimatesSR[[6]][[1]], WheatEstimatesSR[[6]][[1]], RiceEstimatesSR[[6]][[1]], 
             MaizeEstimatesAb[[6]][[1]], SoyEstimatesAb[[6]][[1]], WheatEstimatesAb[[6]][[1]], RiceEstimatesAb[[6]][[1]], 
             MaizeEstimatesRCAR[[6]][[1]], SoyEstimatesRCAR[[6]][[1]], WheatEstimatesRCAR[[6]][[1]], RiceEstimatesRCAR[[6]][[1]])

SignVar_df <- data.frame(table(SignVar))
SignVar_df <- SignVar_df[order(SignVar_df$Freq, decreasing = TRUE),]

SignVar_ft <- flextable(SignVar_df) %>%
  set_header_labels(values = c("Variable", "Frequency"))

save_as_docx(SignVar_ft, path = paste0(outDir, "SignVar_tab.docx")) 
