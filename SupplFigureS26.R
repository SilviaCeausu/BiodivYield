###########################################################
#                                                          #
####                      FIGURE S26                    ####
#                                                          #
############################################################

SRdataDir <- "7_SpeciesRichnessModelOutputs/"
AbdataDir <- "8_AbundanceModelOutputs/"
RCARdataDir <- "9_RCARModelOutputs/"


outDir <- "Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)


MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

#Packages
library(raster)
library(sp)
library(predictsFunctions)
library(StatisticalModels)
library(ncdf4)
library(scales)
library(performance)
library(influence.ME)
library(glmmTMB)
library(car)
library(stats)
library(unikn)
library(tidyr)
library(ggplot2)
library(MuMIn)
library(stringi)
library(patchwork)
library(maps)
library(cowplot)
library(gplots)
library(plyr)

#run my functions
source("00a_Functions.R")
source("00d_PlotDataGLMER_TMB.R")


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


#Main figure of yield effects
#plotting function
plotting_fun<-function(data_to_plot, 
                       column_x, 
                       column_to_scale_by, 
                       data_plus, 
                       data_minus, 
                       cols, 
                       xlab = "", 
                       ylab, 
                       title, 
                       ylim, 
                       scale = TRUE, 
                       xlim, 
                       lty, 
                       add = FALSE,
                       lwd,
                       logY = FALSE, 
                       plot.type = "l"){
  y<-list()
  yplus<-list()
  yminus<-list()
  xlim <- range(column_x)
  for (i in 1:length(data_to_plot)){
    if (scale){
      y[[i]]<-scaleFunc(data_to_plot[[i]], column_to_scale_by[[i]], column_x[[i]])
      yplus[[i]]<-scaleFunc(data_plus[[i]], column_to_scale_by[[i]], column_x[[i]])
      yminus[[i]]<-scaleFunc(data_minus[[i]], column_to_scale_by[[i]], column_x[[i]])
    }else{
      y[[i]]<-data_to_plot[[i]]
      yplus[[i]]<-data_plus[[i]]
      yminus[[i]]<-data_minus[[i]]
    }
    if(logY){
      y[[i]] <- log10(y[[i]])
      yplus[[i]] <- log10(yplus[[i]])
      yminus[[i]] <- log10(yminus[[i]])
      if (i == 1){
        if(add){
          lines(column_x[[i]], y[[i]], #type = "l", 
                col = cols[[i]], xlab = xlab, ylab = ylab, main = title, ylim = ylim, xlim = xlim, lty = lty[i], bty = 'L', lwd = lwd[i], type = plot.type)
        } else {
          plot(column_x[[i]], y[[i]], #type = "l", 
               col = cols[[i]], xlab = xlab, ylab = ylab, main = title, ylim = ylim, xlim = xlim, lty = lty[i], bty = 'L', lwd = lwd[i], yaxt = "n", type = plot.type, xaxt = "n")
          labels.values <- c(-0.9, 0, 10, 100)
          places<-log10(labels.values + 1)
          print(places)
          #print(paste0(10^places, "%"))
          axis(2, at = places, labels = paste0(labels.values*100, "%"), las = 1, cex.lab = 1.5)
          axis(1, at = seq(xlim[1], xlim[2], length.out = 11), labels = seq(0, 1, 0.1), cex.lab = 1.5)
        }
      } else{
        lines(column_x[[i]], y[[i]],col = cols[[i]], lty = lty[i], lwd = lwd[i], type = plot.type)
      }
    } else {
      if (i == 1){
        if(add){
          lines(column_x[[i]], y[[i]], #type = "l", 
                col = cols[[i]], xlab = xlab, ylab = ylab, main = title, ylim = ylim, xlim = xlim, lty = lty[i], bty = 'L', lwd = lwd[i], type = plot.type)
        } else {
          plot(column_x[[i]], y[[i]], #type = "l", 
               col = cols[[i]], xlab = xlab, ylab = ylab, main = title, ylim = ylim, xlim = xlim, lty = lty[i], bty = 'L', lwd = lwd[i], yaxt = "n", type = plot.type, xaxt = "n")
          places<-seq(ceiling(ylim[1]), floor(ylim[2]), by = 0.5)
          axis(2, at = places, labels = paste0((places-1)*100, "%"), las = 1, cex.lab = 1.5)
          axis(1, at = seq(xlim[1], xlim[2], length.out = 11), labels = seq(0, 1, 0.1), cex.lab = 1.5)
        }
      } else{
        lines(column_x[[i]], y[[i]],col = cols[[i]], lty = lty[i], lwd = lwd[i], type = plot.type)
      }
    }
    y.temp <- data.frame(x = column_x[[i]], y = y[[i]])
    y.temp <- na.omit(y.temp)
    yplus.temp <- data.frame(x = column_x[[i]], y = yplus[[i]])
    yplus.temp <- na.omit(yplus.temp)
    yminus.temp <- data.frame(x = column_x[[i]], y = yminus[[i]])
    yminus.temp <- na.omit(yminus.temp)
    X.Vec <- c(y.temp$x, max(y.temp$x, na.rm = TRUE), rev(y.temp$x), 
               min(y.temp$x, na.rm = TRUE))
    Y.Vec <- c(yminus.temp$y, tail(yplus.temp$y, 1), rev(yplus.temp$y), yminus.temp$y[1])
    if(plot.type == "l"){
      polygon(X.Vec, Y.Vec, col = paste(cols[i], 
                                        "33", sep = ""), border = NA, lty = lty[i])
    }
  }
  return(list(y, yplus, yminus))
}




################################################
####                                        ####
######### Per nat - yield interaction ##########
####                                        ####
################################################

####  SPECIES RICHNESS  ####
#create plotting data for high percentage of natural habitat
#Maize

MaizeEstimatesSRHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = MaizeEstimatesSR[[1]][[1]], data = MaizeEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                             otherContEffects = MaizeEstimatesSR[[6]][[1]], 
                                                             LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), MaizeEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                             otherFactors = list(LandUse = "Cropland"), xlab, ylab, byFactor = "biome2groups", 
                                                             logLink = "e"), 
                                      PV = PlotDataGLMER_TMB(model = MaizeEstimatesSR[[1]][[1]], data = MaizeEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                             otherContEffects = MaizeEstimatesSR[[6]][[1]], 
                                                             LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), MaizeEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                             otherFactors = list(LandUse = "Primary vegetation"), xlab, ylab, byFactor = "biome2groups", 
                                                             logLink = "e"))

SoyEstimatesSRHighLowPerNat <- PlotDataGLMER_TMB(model = SoyEstimatesSR[[1]][[1]], data = SoyEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                           otherContEffects = SoyEstimatesSR[[6]][[1]], 
                                                           LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), SoyEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                           otherFactors = list(LandUse = "Cropland", biome2groups = "tropical"), xlab, ylab, byFactor = NULL, 
                                                           logLink = "e")

WheatEstimatesSRHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = WheatEstimatesSR[[1]][[1]], data = WheatEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                             otherContEffects = WheatEstimatesSR[[6]][[1]], 
                                                             LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), WheatEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                             otherFactors = list(LandUse = "Cropland"), xlab, ylab, byFactor = "biome2groups", 
                                                             logLink = "e"), 
                                      PV = PlotDataGLMER_TMB(model = WheatEstimatesSR[[1]][[1]], data = WheatEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                             otherContEffects = WheatEstimatesSR[[6]][[1]], 
                                                             LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), WheatEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                             otherFactors = list(LandUse = "Primary vegetation"), xlab, ylab, byFactor = "biome2groups", 
                                                             logLink = "e"))

RiceEstimatesSRHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = RiceEstimatesSR[[1]][[1]], data = RiceEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_log_rs", byContEffect = NULL,
                                                            otherContEffects = RiceEstimatesSR[[6]][[1]], 
                                                            LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), RiceEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                            otherFactors = list(LandUse = "Cropland"), 
                                                            xlab, ylab, byFactor = NULL, 
                                                            logLink = "e"), 
                                     PV = PlotDataGLMER_TMB(model = RiceEstimatesSR[[1]][[1]], data = RiceEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_log_rs", byContEffect = NULL,
                                                            otherContEffects = RiceEstimatesSR[[6]][[1]], 
                                                            LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), RiceEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                            otherFactors = list(LandUse = "Primary vegetation"), 
                                                            xlab, ylab, byFactor = NULL, 
                                                            logLink = "e"))

####  TOTAL ABUNDANCE  ####



MaizeEstimatesAbHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = MaizeEstimatesAb[[1]][[1]], data = MaizeEstimatesAb[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                             otherContEffects = MaizeEstimatesAb[[6]][[1]], 
                                                             LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), MaizeEstimatesAb[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                             otherFactors = list(LandUse = "Cropland"), xlab, ylab, byFactor = "biome2groups", 
                                                             logLink = "e"), 
                                      PV = PlotDataGLMER_TMB(model = MaizeEstimatesAb[[1]][[1]], data = MaizeEstimatesAb[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                             otherContEffects = MaizeEstimatesAb[[6]][[1]], 
                                                             LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), MaizeEstimatesAb[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                             otherFactors = list(LandUse = "Primary vegetation"), xlab, ylab, byFactor = "biome2groups", 
                                                             logLink = "e")
)

SoyEstimatesAbHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = SoyEstimatesAb[[1]][[1]], data = SoyEstimatesAb[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                           otherContEffects = SoyEstimatesAb[[6]][[1]], 
                                                           LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), SoyEstimatesAb[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                           otherFactors = list(LandUse = "Cropland"), xlab, ylab, byFactor = "biome2groups", 
                                                           logLink = "e"), 
                                    PV = PlotDataGLMER_TMB(model = SoyEstimatesAb[[1]][[1]], data = SoyEstimatesAb[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                           otherContEffects = SoyEstimatesAb[[6]][[1]], 
                                                           LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), SoyEstimatesAb[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                           otherFactors = list(LandUse = "Primary vegetation"), xlab, ylab, byFactor = "biome2groups", 
                                                           logLink = "e"))

WheatEstimatesAbHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = WheatEstimatesAb[[1]][[1]], data = WheatEstimatesAb[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                   otherContEffects = WheatEstimatesAb[[6]][[1]], 
                                                   LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), WheatEstimatesAb[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                   otherFactors = list(LandUse = "Cropland"), xlab, ylab, byFactor = "biome2groups", 
                                                   logLink = "e"), 
                                      PV = PlotDataGLMER_TMB(model = WheatEstimatesAb[[1]][[1]], data = WheatEstimatesAb[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                                  otherContEffects = WheatEstimatesAb[[6]][[1]], 
                                                                  LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), WheatEstimatesAb[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                                  otherFactors = list(LandUse = "Primary vegetation"), xlab, ylab, byFactor = "biome2groups", 
                                                                  logLink = "e"))
                                      


RiceEstimatesAbHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = RiceEstimatesAb[[1]][[1]], data = RiceEstimatesAb[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_log_rs", byContEffect = NULL,
                                                            otherContEffects = RiceEstimatesAb[[6]][[1]], 
                                                            LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), RiceEstimatesAb[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                            otherFactors = list(LandUse = "Cropland"), xlab, ylab, byFactor = "biome2groups", 
                                                            logLink = "e"), 
                                     PV = PlotDataGLMER_TMB(model = RiceEstimatesAb[[1]][[1]], data = RiceEstimatesAb[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_log_rs", byContEffect = NULL,
                                                            otherContEffects = RiceEstimatesAb[[6]][[1]], 
                                                            LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), RiceEstimatesAb[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                            otherFactors = list(LandUse = "Primary vegetation"), xlab, ylab, byFactor = "biome2groups", 
                                                            logLink = "e")
)

#### RCAR  ####



MaizeEstimatesRCARHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = MaizeEstimatesRCAR[[1]][[1]], data = MaizeEstimatesRCAR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                               otherContEffects = MaizeEstimatesRCAR[[6]][[1]], 
                                                               LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), MaizeEstimatesRCAR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                               otherFactors = list(LandUse = "Cropland"), xlab, ylab, byFactor = "biome2groups", 
                                                               logLink = "10"), 
                                        PV = PlotDataGLMER_TMB(model = MaizeEstimatesRCAR[[1]][[1]], data = MaizeEstimatesRCAR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                               otherContEffects = MaizeEstimatesRCAR[[6]][[1]], 
                                                               LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), MaizeEstimatesRCAR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                               otherFactors = list(LandUse = "Primary vegetation"), xlab, ylab, byFactor = "biome2groups", 
                                                               logLink = "10"))

SoyEstimatesRCARHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = SoyEstimatesRCAR[[1]][[1]], data = SoyEstimatesRCAR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                             otherContEffects = SoyEstimatesRCAR[[6]][[1]], 
                                                             LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), SoyEstimatesRCAR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                             otherFactors = list(LandUse = "Cropland"), xlab, ylab, byFactor = "biome2groups", 
                                                             logLink = "10"), 
                                      PV = PlotDataGLMER_TMB(model = SoyEstimatesRCAR[[1]][[1]], data = SoyEstimatesRCAR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                             otherContEffects = SoyEstimatesRCAR[[6]][[1]], 
                                                             LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), SoyEstimatesRCAR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                             otherFactors = list(LandUse = "Primary vegetation"), xlab, ylab, byFactor = "biome2groups", 
                                                             logLink = "10"))

WheatEstimatesRCARHighLowPerNat <- PlotDataGLMER_TMB(model = WheatEstimatesRCAR[[1]][[1]], data = WheatEstimatesRCAR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                     otherContEffects = WheatEstimatesRCAR[[6]][[1]], 
                                                     LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), WheatEstimatesRCAR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                     otherFactors = list(biome2groups = "non-tropical", LandUse = "Cropland"), xlab, ylab, byFactor = NULL, 
                                                     logLink = "10")

RiceEstimatesRCARHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = RiceEstimatesRCAR[[1]][[1]], data = RiceEstimatesRCAR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_log_rs", byContEffect = NULL,
                                                              otherContEffects = RiceEstimatesRCAR[[6]][[1]], 
                                                              LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), RiceEstimatesRCAR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                              otherFactors = list(LandUse = "Cropland"), xlab, ylab, byFactor = "biome2groups", 
                                                              logLink = "10"), 
                                       PV = PlotDataGLMER_TMB(model = RiceEstimatesRCAR[[1]][[1]], data = RiceEstimatesRCAR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_log_rs", byContEffect = NULL,
                                                              otherContEffects = RiceEstimatesRCAR[[6]][[1]], 
                                                              LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), RiceEstimatesRCAR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                              otherFactors = list(LandUse = "Primary vegetation"), xlab, ylab, byFactor = "biome2groups", 
                                                              logLink = "10"))

#effects to plot for species richness
MaizeEstimatesSR[[1]][["EarthstatBoku"]]$call$formula
# Species_richness ~ LandUse + biome2groups + Earthstat_yield_rs + 
#   Earthstat_buffer3x3diff_rs + CropShannon_rs + per_nat_resampled_rs + 
#   per_nat_resampled_rs:LandUse + per_nat_resampled_rs:biome2groups + 
#   (1 | SS) + (1 | SSB) + (1 | SSBS)

SoyEstimatesSR[[1]][["EarthstatBoku"]]$call$formula
# Species_richness ~ per_nat_resampled_rs + annual_precip_resampled_log_rs + 
#   per_nat_resampled_rs:LandUse + LandUse + (1 | SS) + (1 | SSB) + (1 | SSBS)

WheatEstimatesSR[[1]][["EarthstatBoku"]]$call$formula
# Species_richness ~ biome2groups + Earthstat_yield_rs + Earthstat_buffer3x3diff_rs + 
#   per_nat_resampled_rs + annual_mean_temp_resampled_rs + annual_precip_resampled_log_rs + 
#   Earthstat_yield_rs:per_nat_resampled_rs + Earthstat_yield_rs:LandUse + 
#   per_nat_resampled_rs:LandUse + per_nat_resampled_rs:biome2groups + 
#   LandUse + (1 | SS) + (1 | SSB) + (1 | SSBS)

RiceEstimatesSR[[1]][["EarthstatBoku"]]$call$formula
# Species_richness ~ LandUse + BOKU_subsistence2000_rs + Earthstat_yield_log_rs:per_nat_resampled_rs + 
#   per_nat_resampled_rs:LandUse + Earthstat_yield_log_rs + per_nat_resampled_rs + 
#   (1 | SS) + (1 | SSB) + (1 | SSBS)

#effects to plot for total abundance
MaizeEstimatesAb[[1]][["EarthstatBoku"]]$call$formula
# Log_total_abundance ~ LandUse + biome2groups + Earthstat_yield_rs + 
#   Earthstat_buffer3x3diff_rs + CropShannon_rs + hum_occ_resampled_log_rs + 
#   Earthstat_yield_rs:BOKU_subsistence2000_log_rs + Earthstat_yield_rs:per_nat_resampled_rs + 
#   Earthstat_yield_rs:LandUse + Earthstat_yield_rs:biome2groups + 
#   BOKU_subsistence2000_log_rs + per_nat_resampled_rs + (1 | 
#                                                           SS) + (1 | SSB)

SoyEstimatesAb[[1]][["EarthstatBoku"]]$call$formula
# Log_total_abundance ~ LandUse + CropShannon_rs + Earthstat_yield_rs:per_nat_resampled_rs + 
#   Earthstat_yield_rs:biome2groups + per_nat_resampled_rs:LandUse + 
#   Earthstat_yield_rs + per_nat_resampled_rs + biome2groups + 
#   (1 | SS) + (1 | SSB)

WheatEstimatesAb[[1]][["EarthstatBoku"]]$call$formula
# Log_total_abundance ~ LandUse + CropShannon_rs + Earthstat_yield_rs:per_nat_resampled_rs + 
#   Earthstat_yield_rs:biome2groups + per_nat_resampled_rs:LandUse + 
#   Earthstat_yield_rs + per_nat_resampled_rs + biome2groups + 
#   (1 | SS) + (1 | SSB)

RiceEstimatesAb[[1]][["EarthstatBoku"]]$call$formula
# Log_total_abundance ~ LandUse + Earthstat_yield_log_rs + BOKU_subsistence2000_rs + 
#   hum_occ_resampled_log_rs + annual_mean_temp_resampled_log_rs + 
#   Earthstat_yield_log_rs:per_nat_resampled_rs + Earthstat_yield_log_rs:LandUse + 
#   Earthstat_yield_log_rs:biome2groups + per_nat_resampled_rs + 
#   biome2groups + (1 | SS) + (1 | SSB)

MaizeEstimatesRCAR[[1]][[1]]$call$formula
# RCAR_55km ~ LandUse + biome2groups + Earthstat_yield_rs + per_nat_resampled_rs + 
#   Earthstat_yield_rs:BOKU_subsistence2000_log_rs + Earthstat_yield_rs:per_nat_resampled_rs + 
#   Earthstat_yield_rs:LandUse + Earthstat_yield_rs:biome2groups + 
#   per_nat_resampled_rs:LandUse + per_nat_resampled_rs:BOKU_subsistence2000_log_rs + 
#   BOKU_subsistence2000_log_rs + (1 | SS) + (1 | SSB)

SoyEstimatesRCAR[[1]][[1]]$call$formula
# RCAR_55km ~ LandUse + biome2groups + BOKU_subsistence2000_rs + 
#   hum_occ_resampled_log_rs + Earthstat_yield_rs:per_nat_resampled_rs + 
#   Earthstat_yield_rs:biome2groups + Earthstat_yield_rs + per_nat_resampled_rs + 
#   (1 | SS) + (1 | SSB)

WheatEstimatesRCAR[[1]][[1]]$call$formula
# RCAR_55km ~ biome2groups + per_nat_resampled_rs + annual_mean_temp_resampled_rs + 
#   per_nat_resampled_rs:LandUse + per_nat_resampled_rs:BOKU_subsistence2000_log_rs + 
#   LandUse + BOKU_subsistence2000_log_rs + (1 | SS) + (1 | SSB)

RiceEstimatesRCAR[[1]][[1]]$call$formula
# RCAR_55km ~ LandUse + biome2groups + per_nat_resampled_rs + Earthstat_yield_log_rs:BOKU_subsistence2000_rs + 
#   Earthstat_yield_log_rs:per_nat_resampled_rs + per_nat_resampled_rs:LandUse + 
#   Earthstat_yield_log_rs + BOKU_subsistence2000_rs + (1 | SS) + 
#   (1 | SSB)

tiff(filename = paste0(outDir, "FigureS26_AllCropAllCurves22112024.tiff"), width=40, height=35, units="cm", res=300)
par(mfcol = c(4,4),
    xpd =  NA,
    mai = c(0.2,0.2,0.4,0.2),
    omi = c(0.3, 1.1, 0.3,0.2)
)
SRplotting <- plotting_fun(list(MaizeEstimatesSRHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
                                MaizeEstimatesSRHighLowPerNat[["CL"]][["y"]][,"non-tropical_low"],
                                MaizeEstimatesSRHighLowPerNat[["CL"]][["y"]][,"tropical_high"],
                                MaizeEstimatesSRHighLowPerNat[["CL"]][["y"]][,"non-tropical_high"],
                                MaizeEstimatesSRHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                MaizeEstimatesSRHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                MaizeEstimatesSRHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                MaizeEstimatesSRHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]),
                           column_x = list(MaizeEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesSRHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesSRHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"]), 
                           column_to_scale_by = list(MaizeEstimatesSRHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                     MaizeEstimatesSRHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                     MaizeEstimatesSRHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                     MaizeEstimatesSRHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"],
                                                     MaizeEstimatesSRHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                     MaizeEstimatesSRHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                     MaizeEstimatesSRHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                     MaizeEstimatesSRHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]), 
                           data_plus = list(MaizeEstimatesSRHighLowPerNat[["CL"]][["yplus"]][,"tropical_low"],
                                            MaizeEstimatesSRHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_low"],
                                            MaizeEstimatesSRHighLowPerNat[["CL"]][["yplus"]][,"tropical_high"],
                                            MaizeEstimatesSRHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_high"],
                                            MaizeEstimatesSRHighLowPerNat[["PV"]][["yplus"]][,"tropical_low"],
                                            MaizeEstimatesSRHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_low"],
                                            MaizeEstimatesSRHighLowPerNat[["PV"]][["yplus"]][,"tropical_high"],
                                            MaizeEstimatesSRHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_high"]), 
                           data_minus = list(MaizeEstimatesSRHighLowPerNat[["CL"]][["yminus"]][,"tropical_low"],
                                             MaizeEstimatesSRHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_low"],
                                             MaizeEstimatesSRHighLowPerNat[["CL"]][["yminus"]][,"tropical_high"],
                                             MaizeEstimatesSRHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_high"],
                                             MaizeEstimatesSRHighLowPerNat[["PV"]][["yminus"]][,"tropical_low"],
                                             MaizeEstimatesSRHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_low"],
                                             MaizeEstimatesSRHighLowPerNat[["PV"]][["yminus"]][,"tropical_high"],
                                             MaizeEstimatesSRHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_high"]), 
                           cols = col2hex(c("pink", "lightblue", "darkred", "darkblue", "pink", "lightblue", "darkred", "darkblue")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Species richness", 
                           ylim = c(0, 2.3), 
                           scale = TRUE, 
                           #xlim = c(0,1),
                           lwd = rep(3, 8),
                           lty = c(1, 1, 1 ,1 ,3 , 3, 3 , 3), 
                           add = FALSE)

rug(MaizeEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[MaizeEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(MaizeEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[MaizeEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "Maize", side = 2, line = 10, outer = FALSE, adj = 0, cex = 1.5, las = 1)
mtext(text = "Species richness", side = 3, line = 1, outer = FALSE, cex = 1.5, las = 1)
mtext(text = "a", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

SRplotting <- plotting_fun(data_to_plot = list(SoyEstimatesSRHighLowPerNat[["newdat_low"]][,"y"]),
                           column_x = list(SoyEstimatesSRHighLowPerNat[["newdat_low"]][,"Earthstat_yield_rs"]), 
                           column_to_scale_by = list(SoyEstimatesSRHighLowPerNat[["newdat_low"]][,"y"]), 
                           data_plus = list(SoyEstimatesSRHighLowPerNat[["newdat_low"]][,"yplus"]), 
                           data_minus = list(SoyEstimatesSRHighLowPerNat[["newdat_low"]][,"yminus"]), 
                           cols = col2hex(c("grey30")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Species richness", 
                           ylim = c(0, 2.3), 
                           scale = TRUE, 
                           xlim = c(0,1),
                           lwd = rep(3, 5),
                           lty = c(1), 
                           add = FALSE, 
                           plot.type = "n")

rug(SoyEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[SoyEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(SoyEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[SoyEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "Soy", side = 2, line = 10, outer = FALSE, adj = 0, cex = 1.5, las = 1)
mtext(text = "b", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

# plot(rescale(SoyEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"], to = c(0,1)), 
#      SoyEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"y"],
#      type = "n")

SRplotting <- plotting_fun(data_to_plot = list(WheatEstimatesSRHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
                                               WheatEstimatesSRHighLowPerNat[["CL"]][["y"]][,"non-tropical_low"],
                                               WheatEstimatesSRHighLowPerNat[["CL"]][["y"]][,"tropical_high"],
                                               WheatEstimatesSRHighLowPerNat[["CL"]][["y"]][,"non-tropical_high"],
                                               WheatEstimatesSRHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                               WheatEstimatesSRHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                               WheatEstimatesSRHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                               WheatEstimatesSRHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]),
                                               column_x = list(WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                                               WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                                               WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                                               WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                                               WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                                               WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                                               WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                                               WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"]), 
                                               column_to_scale_by = list(WheatEstimatesSRHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                                         WheatEstimatesSRHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                                         WheatEstimatesSRHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                                         WheatEstimatesSRHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"],
                                                                         WheatEstimatesSRHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                                         WheatEstimatesSRHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                                         WheatEstimatesSRHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                                         WheatEstimatesSRHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]), 
                                               data_plus = list(WheatEstimatesSRHighLowPerNat[["CL"]][["yplus"]][,"tropical_low"],
                                                                WheatEstimatesSRHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_low"],
                                                                WheatEstimatesSRHighLowPerNat[["CL"]][["yplus"]][,"tropical_high"],
                                                                WheatEstimatesSRHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_high"],
                                                                WheatEstimatesSRHighLowPerNat[["PV"]][["yplus"]][,"tropical_low"],
                                                                WheatEstimatesSRHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_low"],
                                                                WheatEstimatesSRHighLowPerNat[["PV"]][["yplus"]][,"tropical_high"],
                                                                WheatEstimatesSRHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_high"]), 
                                               data_minus = list(WheatEstimatesSRHighLowPerNat[["CL"]][["yminus"]][,"tropical_low"],
                                                                 WheatEstimatesSRHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_low"],
                                                                 WheatEstimatesSRHighLowPerNat[["CL"]][["yminus"]][,"tropical_high"],
                                                                 WheatEstimatesSRHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_high"],
                                                                 WheatEstimatesSRHighLowPerNat[["PV"]][["yminus"]][,"tropical_low"],
                                                                 WheatEstimatesSRHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_low"],
                                                                 WheatEstimatesSRHighLowPerNat[["PV"]][["yminus"]][,"tropical_high"],
                                                                 WheatEstimatesSRHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_high"]), 
                                               cols = col2hex(c("pink", "lightblue", "darkred", "darkblue", "pink", "lightblue", "darkred", "darkblue")), 
                                               #xlab = "Yield", 
                                               ylab = "", 
                                               title = "", #"Species richness", 
                                               ylim = c(0, 3), 
                                               scale = TRUE, 
                                               #xlim = c(0,1),
                                               lwd = rep(3, 8),
                                               lty = c(1, 1, 1 ,1 ,3 , 3, 3 , 3), 
                                               add = FALSE)

rug(WheatEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[WheatEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(WheatEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[WheatEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "Wheat", side = 2, line = 10, outer = FALSE, adj = 0, cex = 1.5, las = 1)
mtext(text = "c", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

SRplotting <- plotting_fun(data_to_plot = list(RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"],
                                               RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"y"],
                                               RiceEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"y"],
                                               RiceEstimatesSRHighLowPerNat[["CL"]][["newdat_high"]][,"y"]),
                           column_x = list(RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_log_rs"],
                                           RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_log_rs"],
                                           RiceEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_log_rs"],
                                           RiceEstimatesSRHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_log_rs"]), 
                           column_to_scale_by = list(RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"],
                                                     RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"y"],
                                                     RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"],
                                                     RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"y"]), 
                           data_plus = list(RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"yplus"],
                                            RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"yplus"],
                                            RiceEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"yplus"],
                                            RiceEstimatesSRHighLowPerNat[["CL"]][["newdat_high"]][,"yplus"]), 
                           data_minus = list(RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"yminus"],
                                             RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"yminus"],
                                             RiceEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"yminus"],
                                             RiceEstimatesSRHighLowPerNat[["CL"]][["newdat_high"]][,"yminus"]), 
                           cols = col2hex(c("grey60", "grey10", "grey60", "grey10")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Species richness", 
                           ylim = c(0, 5), 
                           scale = TRUE, 
                           xlim = c(0,1),
                           lwd = rep(3, 4),
                           lty = c(3, 3, 1, 1), 
                           add = FALSE)

rug(RiceEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_log_rs[RiceEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(RiceEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_log_rs[RiceEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "Rice", side = 2, line = 10, outer = FALSE, adj = 0, cex = 1.5, las = 1)
mtext(text = "d", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

# par(mai = c(0.2,0.2,0.3,0.2)
#     , xpd = TRUE
# )


Abplotting <- plotting_fun(data_to_plot = list(MaizeEstimatesAbHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
                                               MaizeEstimatesAbHighLowPerNat[["CL"]][["y"]][,"non-tropical_low"],
                                               MaizeEstimatesAbHighLowPerNat[["CL"]][["y"]][,"tropical_high"],
                                               MaizeEstimatesAbHighLowPerNat[["CL"]][["y"]][,"non-tropical_high"],
                                               MaizeEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                               MaizeEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                               MaizeEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                               MaizeEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]),
                           column_x = list(MaizeEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           MaizeEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"]), 
                           column_to_scale_by = list(MaizeEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                     MaizeEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                     MaizeEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                     MaizeEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"],
                                                     MaizeEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                     MaizeEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                     MaizeEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                     MaizeEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]), 
                           data_plus = list(MaizeEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"tropical_low"],
                                            MaizeEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_low"],
                                            MaizeEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"tropical_high"],
                                            MaizeEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_high"],
                                            MaizeEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"tropical_low"],
                                            MaizeEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_low"],
                                            MaizeEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"tropical_high"],
                                            MaizeEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_high"]), 
                           data_minus = list(MaizeEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"tropical_low"],
                                             MaizeEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_low"],
                                             MaizeEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"tropical_high"],
                                             MaizeEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_high"],
                                             MaizeEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"tropical_low"],
                                             MaizeEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_low"],
                                             MaizeEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"tropical_high"],
                                             MaizeEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_high"]), 
                           cols = col2hex(c("pink", "lightblue", "darkred", "darkblue", "pink", "lightblue", "darkred", "darkblue")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Total abundance", 
                           ylim = c(-1.5, 2.5), 
                           scale = TRUE, 
                           xlim = c(0,1), 
                           lwd = rep(3, 8),
                           lty = c(1, 1, 1 ,1 ,3 , 3, 3 , 3), 
                           add = FALSE, 
                           logY = TRUE)


rug(MaizeEstimatesAb[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[MaizeEstimatesAb[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(MaizeEstimatesAb[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[MaizeEstimatesAb[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "Total abundance", side = 3, line = 1, outer = FALSE, cex = 1.5, las = 1)
mtext(text = "e", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

Abplotting <- plotting_fun(data_to_plot = list(SoyEstimatesAbHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
                                               SoyEstimatesAbHighLowPerNat[["CL"]][["y"]][,"non-tropical_low"],
                                               SoyEstimatesAbHighLowPerNat[["CL"]][["y"]][,"tropical_high"],
                                               SoyEstimatesAbHighLowPerNat[["CL"]][["y"]][,"non-tropical_high"],
                                               SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                               SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                               SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                               SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]),
                           column_x = list(SoyEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           SoyEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           SoyEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           SoyEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           SoyEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           SoyEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           SoyEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           SoyEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"]), 
                           column_to_scale_by = list(SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                     SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                     SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                     SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"],
                                                     SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                     SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                     SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                     SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]), 
                           data_plus = list(SoyEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"tropical_low"],
                                            SoyEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_low"],
                                            SoyEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"tropical_high"],
                                            SoyEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_high"],
                                            SoyEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"tropical_low"],
                                            SoyEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_low"],
                                            SoyEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"tropical_high"],
                                            SoyEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_high"]), 
                           data_minus = list(SoyEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"tropical_low"],
                                             SoyEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_low"],
                                             SoyEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"tropical_high"],
                                             SoyEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_high"],
                                             SoyEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"tropical_low"],
                                             SoyEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_low"],
                                             SoyEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"tropical_high"],
                                             SoyEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_high"]), 
                           cols = col2hex(c("pink", "lightblue", "darkred", "darkblue", "pink", "lightblue", "darkred", "darkblue")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Total abundance", 
                           ylim = c(-1.5, 2.5), 
                           scale = TRUE, 
                           xlim = c(0,1), 
                           lwd = rep(3, 8),
                           lty = c(1, 1, 1, 1, 3, 3, 3, 3), 
                           add = FALSE, 
                           logY = TRUE)


rug(SoyEstimatesAb[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[SoyEstimatesAb[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(SoyEstimatesAb[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[SoyEstimatesAb[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "f", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

Abplotting <- plotting_fun(data_to_plot = list(WheatEstimatesAbHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
                                               WheatEstimatesAbHighLowPerNat[["CL"]][["y"]][,"non-tropical_low"],
                                               WheatEstimatesAbHighLowPerNat[["CL"]][["y"]][,"tropical_high"],
                                               WheatEstimatesAbHighLowPerNat[["CL"]][["y"]][,"non-tropical_high"],
                                               WheatEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                               WheatEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                               WheatEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                               WheatEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]),
                           column_x = list(WheatEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"]), 
                           column_to_scale_by = list(WheatEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                     WheatEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                     WheatEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                     WheatEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"],
                                                     WheatEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                     WheatEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                     WheatEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                     WheatEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]), 
                           data_plus = list(WheatEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"tropical_low"],
                                            WheatEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_low"],
                                            WheatEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"tropical_high"],
                                            WheatEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_high"],
                                            WheatEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"tropical_low"],
                                            WheatEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_low"],
                                            WheatEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"tropical_high"],
                                            WheatEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_high"]), 
                           data_minus = list(WheatEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"tropical_low"],
                                             WheatEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_low"],
                                             WheatEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"tropical_high"],
                                             WheatEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_high"],
                                             WheatEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"tropical_low"],
                                             WheatEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_low"],
                                             WheatEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"tropical_high"],
                                             WheatEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_high"]), 
                           cols = col2hex(c("pink", "lightblue", "darkred", "darkblue", "pink", "lightblue", "darkred", "darkblue")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Total abundance", 
                           ylim = c(-2.5, 2.5), 
                           scale = TRUE, 
                           xlim = c(0,1), 
                           lwd = rep(3, 8),
                           lty = c(1, 1, 1 ,1 ,3 , 3, 3 , 3), 
                           add = FALSE, 
                           logY = TRUE)


rug(WheatEstimatesAb[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[WheatEstimatesAb[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(WheatEstimatesAb[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[WheatEstimatesAb[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "g", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

Abplotting <- plotting_fun(data_to_plot = list(RiceEstimatesAbHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
                                               RiceEstimatesAbHighLowPerNat[["CL"]][["y"]][,"non-tropical_low"],
                                               RiceEstimatesAbHighLowPerNat[["CL"]][["y"]][,"tropical_high"],
                                               RiceEstimatesAbHighLowPerNat[["CL"]][["y"]][,"non-tropical_high"],
                                               RiceEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                               RiceEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                               RiceEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                               RiceEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]),
                           column_x = list(RiceEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_log_rs"],
                                           RiceEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_log_rs"],
                                           RiceEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_log_rs"],
                                           RiceEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_log_rs"],
                                           RiceEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_log_rs"],
                                           RiceEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_log_rs"],
                                           RiceEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_log_rs"],
                                           RiceEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_log_rs"]), 
                           column_to_scale_by = list(RiceEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                     RiceEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                     RiceEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                     RiceEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"],
                                                     RiceEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                     RiceEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                     RiceEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                     RiceEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]), 
                           data_plus = list(RiceEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"tropical_low"],
                                            RiceEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_low"],
                                            RiceEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"tropical_high"],
                                            RiceEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_high"],
                                            RiceEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"tropical_low"],
                                            RiceEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_low"],
                                            RiceEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"tropical_high"],
                                            RiceEstimatesAbHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_high"]), 
                           data_minus = list(RiceEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"tropical_low"],
                                             RiceEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_low"],
                                             RiceEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"tropical_high"],
                                             RiceEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_high"],
                                             RiceEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"tropical_low"],
                                             RiceEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_low"],
                                             RiceEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"tropical_high"],
                                             RiceEstimatesAbHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_high"]), 
                           cols = col2hex(c("pink", "lightblue", "darkred", "darkblue", "pink", "lightblue", "darkred", "darkblue")), 
                           #xlab = "Yield",
                           ylab = "", 
                           title = "", #"Total abundance", 
                           ylim = c(-1.5, 2.5), 
                           scale = TRUE, 
                           xlim = c(0,1), 
                           lwd = rep(3, 8),
                           lty = c(1, 1, 1 ,1 ,3 , 3, 3 , 3), 
                           add = FALSE, 
                           logY = TRUE)



rug(RiceEstimatesAb[[2]][["EarthstatBoku"]]$Earthstat_yield_log_rs[RiceEstimatesAb[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(RiceEstimatesAb[[2]][["EarthstatBoku"]]$Earthstat_yield_log_rs[RiceEstimatesAb[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "Yield", side = 1, line = 2.5, outer = FALSE, cex = 1.2)
mtext(text = "h", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

# par(mai = c(0.2,0.2,0.3,0.2)
#     , xpd = TRUE
# )

RCARplotting <- plotting_fun(data_to_plot = list(MaizeEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
                                                 MaizeEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"non-tropical_low"],
                                                 MaizeEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"tropical_high"],
                                                 MaizeEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"non-tropical_high"],
                                                 MaizeEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                 MaizeEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                 MaizeEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                 MaizeEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]),
                             column_x = list(MaizeEstimatesRCARHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                             MaizeEstimatesRCARHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                             MaizeEstimatesRCARHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                             MaizeEstimatesRCARHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                             MaizeEstimatesRCARHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                             MaizeEstimatesRCARHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                             MaizeEstimatesRCARHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                             MaizeEstimatesRCARHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"]), 
                             column_to_scale_by = list(MaizeEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                       MaizeEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                       MaizeEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                       MaizeEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"],
                                                       MaizeEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                       MaizeEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                       MaizeEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                       MaizeEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]), 
                             data_plus = list(MaizeEstimatesRCARHighLowPerNat[["CL"]][["yplus"]][,"tropical_low"],
                                              MaizeEstimatesRCARHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_low"],
                                              MaizeEstimatesRCARHighLowPerNat[["CL"]][["yplus"]][,"tropical_high"],
                                              MaizeEstimatesRCARHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_high"],
                                              MaizeEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"tropical_low"],
                                              MaizeEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_low"],
                                              MaizeEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"tropical_high"],
                                              MaizeEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_high"]), 
                             data_minus = list(MaizeEstimatesRCARHighLowPerNat[["CL"]][["yminus"]][,"tropical_low"],
                                               MaizeEstimatesRCARHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_low"],
                                               MaizeEstimatesRCARHighLowPerNat[["CL"]][["yminus"]][,"tropical_high"],
                                               MaizeEstimatesRCARHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_high"],
                                               MaizeEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"tropical_low"],
                                               MaizeEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_low"],
                                               MaizeEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"tropical_high"],
                                               MaizeEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_high"]), 
                             cols = col2hex(c("pink", "lightblue", "darkred", "darkblue", "pink", "lightblue", "darkred", "darkblue")), 
                             #xlab = "Yield", 
                             ylab = "", 
                             title = "", #"Abundance-weighted average range size", 
                             ylim = c(-1, 2.5), 
                             scale = TRUE, 
                             xlim = c(0,1), 
                             lwd = rep(3, 8),
                             lty = c(1, 1 , 1, 1, 3 , 3, 3, 3), 
                             add = FALSE, 
                             logY = TRUE)


rug(MaizeEstimatesRCAR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[MaizeEstimatesRCAR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(MaizeEstimatesRCAR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[MaizeEstimatesRCAR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "RCAR", side = 3, line = 1, outer = FALSE, cex = 1.5, las = 1)
mtext(text = "i", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

legend(#"topright", 
  #inset = c(-1, 0),
  1.9, 2.5,
  col = c("pink", "lightblue", "grey60", "darkred", "darkblue", "grey10"), 
  c("Tropical, low percentage\nof natural vegetation\n", "Non-tropical, low percentage\nof natural vegetation\n", "Low percentage of natural vegetation\nno biome differentiation\n",
    "Tropical, high percentage\nof natural vegetation\n", "Non-tropical, high percentage\nof natural vegetation\n", "High percentage of natural vegetation\nno biome differentiation"), 
  lwd = rep(2.5, 5),
  lty = rep(1, 4), 
  cex = 1.8, bty = "n", xpd = NA)



RCARplotting <- plotting_fun(data_to_plot = list(SoyEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
                                                 SoyEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"non-tropical_low"],
                                                 SoyEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"tropical_high"],
                                                 SoyEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"non-tropical_high"],
                                                 SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                 SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                 SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                 SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]),
                             column_x = list(SoyEstimatesRCARHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                             SoyEstimatesRCARHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                             SoyEstimatesRCARHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                             SoyEstimatesRCARHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                             SoyEstimatesRCARHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                             SoyEstimatesRCARHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                             SoyEstimatesRCARHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                             SoyEstimatesRCARHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"]), 
                             column_to_scale_by = list(SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                       SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                       SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                       SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"],
                                                       SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                       SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                       SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                       SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]), 
                             data_plus = list(SoyEstimatesRCARHighLowPerNat[["CL"]][["yplus"]][,"tropical_low"],
                                              SoyEstimatesRCARHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_low"],
                                              SoyEstimatesRCARHighLowPerNat[["CL"]][["yplus"]][,"tropical_high"],
                                              SoyEstimatesRCARHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_high"],
                                              SoyEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"tropical_low"],
                                              SoyEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_low"],
                                              SoyEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"tropical_high"],
                                              SoyEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_high"]), 
                             data_minus = list(SoyEstimatesRCARHighLowPerNat[["CL"]][["yminus"]][,"tropical_low"],
                                               SoyEstimatesRCARHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_low"],
                                               SoyEstimatesRCARHighLowPerNat[["CL"]][["yminus"]][,"tropical_high"],
                                               SoyEstimatesRCARHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_high"],
                                               SoyEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"tropical_low"],
                                               SoyEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_low"],
                                               SoyEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"tropical_high"],
                                               SoyEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_high"]), 
                             cols = col2hex(c("pink", "lightblue", "darkred", "darkblue", "pink", "lightblue", "darkred", "darkblue")), 
                             #xlab = "Yield", 
                             ylab = "", 
                             title = "", #"Abundance-weighted average range size", 
                             ylim = c(-1, 3.5), 
                             scale = TRUE, 
                             xlim = c(0,1), 
                             lwd = rep(3, 8),
                             lty = c(1, 1 , 1, 1, 3 , 3, 3, 3), 
                             add = FALSE, 
                             logY = TRUE)



rug(SoyEstimatesRCAR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[SoyEstimatesRCAR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(SoyEstimatesRCAR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[SoyEstimatesRCAR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "j", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

legend(#"topright", 
  #inset = c(-1, 0),
  3.2, 1,
  #col = c("pink", "lightblue", "darkred", "darkblue"), 
  c("Cropland\n", 
    "Primary vegetation"), 
  lwd = rep(2, 2),
  lty = c(1, 3), 
  cex = 1.8, bty = "n", xpd = NA)



RCARplotting <- plotting_fun(data_to_plot = list(WheatEstimatesRCARHighLowPerNat[["newdat_low"]][,"y"]),
                             column_x = list(WheatEstimatesRCARHighLowPerNat[["newdat_low"]][,"Earthstat_yield_rs"]), 
                             column_to_scale_by = list(WheatEstimatesRCARHighLowPerNat[["newdat_low"]][,"y"]), 
                             data_plus = list(WheatEstimatesRCARHighLowPerNat[["newdat_low"]][,"yplus"]), 
                             data_minus = list(WheatEstimatesRCARHighLowPerNat[["newdat_low"]][,"yminus"]), 
                             cols = col2hex(c("grey30")), 
                             #xlab = "Yield", 
                             ylab = "", 
                             title = "", #"Abundance-weighted average range size", 
                             ylim = c(-1, 2.5), 
                             scale = TRUE, 
                             xlim = c(0,1), 
                             lwd = 3,
                             lty = c(1), 
                             add = FALSE, 
                             logY = TRUE, 
                             plot.type = "n")


rug(WheatEstimatesRCAR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[WheatEstimatesRCAR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(WheatEstimatesRCAR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[WheatEstimatesRCAR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "k", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

RCARplotting <- plotting_fun(data_to_plot = list(RiceEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
                                                 RiceEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"non-tropical_low"],
                                                 RiceEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"tropical_high"],
                                                 RiceEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"non-tropical_high"],
                                                 RiceEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                 RiceEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                 RiceEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                 RiceEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]),
                             column_x = list(RiceEstimatesRCARHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_log_rs"],
                                             RiceEstimatesRCARHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_log_rs"],
                                             RiceEstimatesRCARHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_log_rs"],
                                             RiceEstimatesRCARHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_log_rs"],
                                             RiceEstimatesRCARHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_log_rs"],
                                             RiceEstimatesRCARHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_log_rs"],
                                             RiceEstimatesRCARHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_log_rs"],
                                             RiceEstimatesRCARHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_log_rs"]), 
                             column_to_scale_by = list(RiceEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                       RiceEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                       RiceEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                       RiceEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"],
                                                       RiceEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                       RiceEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                       RiceEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                       RiceEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]), 
                             data_plus = list(RiceEstimatesRCARHighLowPerNat[["CL"]][["yplus"]][,"tropical_low"],
                                              RiceEstimatesRCARHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_low"],
                                              RiceEstimatesRCARHighLowPerNat[["CL"]][["yplus"]][,"tropical_high"],
                                              RiceEstimatesRCARHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_high"],
                                              RiceEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"tropical_low"],
                                              RiceEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_low"],
                                              RiceEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"tropical_high"],
                                              RiceEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_high"]), 
                             data_minus = list(RiceEstimatesRCARHighLowPerNat[["CL"]][["yminus"]][,"tropical_low"],
                                               RiceEstimatesRCARHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_low"],
                                               RiceEstimatesRCARHighLowPerNat[["CL"]][["yminus"]][,"tropical_high"],
                                               RiceEstimatesRCARHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_high"],
                                               RiceEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"tropical_low"],
                                               RiceEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_low"],
                                               RiceEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"tropical_high"],
                                               RiceEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_high"]), 
                             cols = col2hex(c("pink", "lightblue", "darkred", "darkblue", "pink", "lightblue", "darkred", "darkblue")), 
                             #xlab = "Yield", 
                             ylab = "", 
                             title = "", #"Abundance-weighted average range size", 
                             ylim = c(-1, 2.5), 
                             scale = TRUE, 
                             xlim = c(0,1), 
                             lwd = rep(3, 8),
                             lty = c(1, 1 , 1, 1, 3 , 3, 3, 3), 
                             add = FALSE, 
                             logY = TRUE)

rug(RiceEstimatesRCAR[[2]][["EarthstatBoku"]]$Earthstat_yield_log_rs[RiceEstimatesRCAR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(RiceEstimatesRCAR[[2]][["EarthstatBoku"]]$Earthstat_yield_log_rs[RiceEstimatesRCAR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "l", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

dev.off()
