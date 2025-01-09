###########################################################
#                                                          #
####        Negative binomial models figure             ####
#                                                          #
############################################################


SRdataDir <- "7_SpeciesRichnessModelOutputs/"


outDir <- "Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)


#Packages
library(predictsFunctions)
library(StatisticalModels)
library(ncdf4)
library(scales)
library(influence.ME)
library(glmmTMB)
library(car)
library(stats)
library(unikn)
library(tidyr)
library(MuMIn)
library(stringi)
library(gplots)


#run my functions
source("00a_Functions.R")
source("00d_PlotDataGLMER_TMB.R")
source("00e_GlmmTMB_predict_edit.R")
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))

#upload data
MaizeEstimatesSR<-readRDS(paste0(SRdataDir, "MaizeEstimates_SR_NBinom.rds"))
SoyEstimatesSR<-readRDS(paste0(SRdataDir, "SoyEstimates_SR_NBinom.rds"))
WheatEstimatesSR<-readRDS(paste0(SRdataDir, "WheatEstimates_SR_NBinom.rds"))
RiceEstimatesSR<-readRDS(paste0(SRdataDir, "RiceEstimates_SR_NBinom.rds"))

#plotting function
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
          axis(2, at = places, labels = paste0(labels.values*100, "%"), las = 1, cex.axis = 1.5)
          axis(1, at = seq(xlim[1], xlim[2], length.out = 11), labels = seq(0, 1, 0.1), cex.axis = 1.5)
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
          axis(2, at = places, labels = paste0((places-1)*100, "%"), las = 1, cex.axis = 1.5)
          axis(1, at = seq(xlim[1], xlim[2], length.out = 11), labels = seq(0, 1, 0.1), cex.axis = 1.5)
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
                                                             otherFactors = list(LandUse = "Cropland", biome2groups = "non-tropical"), xlab, ylab, byFactor = NULL, 
                                                             logLink = "e"), 
                                      PV = PlotDataGLMER_TMB(model = MaizeEstimatesSR[[1]][[1]], data = MaizeEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                             otherContEffects = MaizeEstimatesSR[[6]][[1]], 
                                                             LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), MaizeEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                             otherFactors = list(LandUse = "Primary vegetation", biome2groups = "non-tropical"), xlab, ylab, byFactor = NULL, 
                                                             logLink = "e"))


SoyEstimatesSRHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = SoyEstimatesSR[[1]][[1]], data = SoyEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                           otherContEffects = SoyEstimatesSR[[6]][[1]], 
                                                           LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), SoyEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                           otherFactors = list(LandUse = "Cropland", biome2groups = "tropical"), xlab, ylab, byFactor = NULL, 
                                                           logLink = "e"), 
                                    PV = PlotDataGLMER_TMB(model = SoyEstimatesSR[[1]][[1]], data = SoyEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                           otherContEffects = SoyEstimatesSR[[6]][[1]], 
                                                           LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), SoyEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                           otherFactors = list(LandUse = "Primary vegetation", biome2groups = "tropical"), xlab, ylab, byFactor = NULL, 
                                                           logLink = "e"))

WheatEstimatesSRHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = WheatEstimatesSR[[1]][[1]], data = WheatEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                             otherContEffects = WheatEstimatesSR[[6]][[1]], 
                                                             LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), WheatEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                             otherFactors = list(LandUse = "Cropland", biome2groups = "non-tropical"), 
                                                             xlab, ylab, 
                                                             #byFactor = "biome2groups", 
                                                             logLink = "e"), 
                                      PV = PlotDataGLMER_TMB(model = WheatEstimatesSR[[1]][[1]], data = WheatEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                             otherContEffects = WheatEstimatesSR[[6]][[1]], 
                                                             LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), WheatEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                             otherFactors = list(LandUse = "Primary vegetation", biome2groups = "non-tropical"), 
                                                             xlab, ylab, 
                                                             #byFactor = "biome2groups", 
                                                             logLink = "e")
)

RiceEstimatesSRHighLowPerNat <- list(CL = PlotDataGLMER_TMB(model = RiceEstimatesSR[[1]][[1]], data = RiceEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_log_rs", byContEffect = NULL,
                                                            otherContEffects = RiceEstimatesSR[[6]][[1]], 
                                                            LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), RiceEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                            otherFactors = list(LandUse = "Cropland", biome2groups = "tropical"), xlab, ylab, byFactor = NULL, 
                                                            logLink = "e"), 
                                     PV = PlotDataGLMER_TMB(model = RiceEstimatesSR[[1]][[1]], data = RiceEstimatesSR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_log_rs", byContEffect = NULL,
                                                            otherContEffects = RiceEstimatesSR[[6]][[1]], 
                                                            LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), RiceEstimatesSR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                            otherFactors = list(LandUse = "Primary vegetation", biome2groups = "tropical"), xlab, ylab, byFactor = NULL, 
                                                            logLink = "e"))




tiff(filename = paste0(outDir, "FigureS15_AllCropSRCurves_NegBinom.tiff"), width=35, height=25, units="cm", res=300)
par(mfcol = c(2,3),
    xpd =  NA,
    mai = c(0.2,0.45,0.4,0.2),
    omi = c(0.3, 0.2, 0.3,0.2)
)
SRplotting <- plotting_fun(data_to_plot = list(MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"]),
                           column_x = list(MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"]), 
                           column_to_scale_by = list(MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"]), 
                           data_plus = list(MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"yplus"]), 
                           data_minus = list(MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"yminus"]), 
                           cols = col2hex(c("lightblue")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Species richness", 
                           ylim = c(0, 2.3), 
                           scale = TRUE, 
                           #xlim = c(0,1),
                           lwd = rep(3),
                           lty = 3, 
                           add = FALSE)

rug(MaizeEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[MaizeEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(MaizeEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[MaizeEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

#mtext(text = "Maize", side = 2, line = 10, outer = FALSE, adj = 0, cex = 1.5, las = 1)
#mtext(text = "Species richness", side = 3, line = 1, outer = FALSE, cex = 1.5, las = 1)
mtext(text = "a", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

SRplotting <- plotting_fun(data_to_plot = list(SoyEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"y"]),
                           column_x = list(SoyEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"]), 
                           column_to_scale_by = list(SoyEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"]), 
                           data_plus = list(SoyEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"yplus"]), 
                           data_minus = list(SoyEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"yminus"]), 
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

#mtext(text = "Soy", side = 2, line = 10, outer = FALSE, adj = 0, cex = 1.5, las = 1)
mtext(text = "b", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

# plot(rescale(SoyEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"], to = c(0,1)), 
#      SoyEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"y"],
#      type = "n")

SRplotting <- plotting_fun(data_to_plot = list(WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"y"],
                                               WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_high"]][,"y"],
                                               WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"],
                                               WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"y"]),
                           column_x = list(WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"]), 
                           column_to_scale_by = list(WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"],
                                                     WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"y"],
                                                     WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"],
                                                     WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"y"]), 
                           data_plus = list(WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"yplus"],
                                            WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_high"]][,"yplus"],
                                            WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"yplus"],
                                            WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"yplus"]), 
                           data_minus = list(WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"yminus"],
                                             WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_high"]][,"yminus"],
                                             WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"yminus"],
                                             WheatEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"yminus"]), 
                           cols = col2hex(c("lightblue", "blue", "lightblue", "blue")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Species richness", 
                           ylim = c(0, 2.3), 
                           scale = TRUE, 
                           xlim = c(0,1),
                           lwd = rep(3, 4),
                           lty = c(1, 1, 3, 3), 
                           add = FALSE)

rug(WheatEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[WheatEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(WheatEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[WheatEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

legend(#"topright", 
  #inset = c(-1, 0),
  2.4, 2.5,
  col = c("pink", "grey60", "darkred", "grey10"), 
  c("Tropical, low percentage\nof natural vegetation\n", "Low percentage of natural vegetation\nno biome differentiation\n",
    "Tropical, high percentage\nof natural vegetation\n", "High percentage of natural vegetation\nno biome differentiation"), 
  lwd = rep(2.5, 5),
  lty = rep(1, 4), 
  cex = 1.8, bty = "n", xpd = NA)

#mtext(text = "Wheat", side = 2, line = 10, outer = FALSE, adj = 0, cex = 1.5, las = 1)
mtext(text = "c", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)

SRplotting <- plotting_fun(data_to_plot = list(RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"],
                                               RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"y"]),
                           column_x = list(RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_log_rs"],
                                           RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_log_rs"]), 
                           column_to_scale_by = list(RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"],
                                                     RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"y"]), 
                           data_plus = list(RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"yplus"],
                                            RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"yplus"]), 
                           data_minus = list(RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"yminus"],
                                             RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_high"]][,"yminus"]), 
                           cols = col2hex(c("grey60", "grey10")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Species richness", 
                           ylim = c(0, 4), 
                           scale = TRUE, 
                           xlim = c(0,1),
                           lwd = rep(3, 2),
                           lty = c(3, 3), 
                           add = FALSE)

rug(RiceEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_log_rs[RiceEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(RiceEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_log_rs[RiceEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

#mtext(text = "Rice", side = 2, line = 10, outer = FALSE, adj = 0, cex = 1.5, las = 1)
mtext(text = "d", side = 3, line = 0.5, outer = FALSE, cex = 1.5, las = 1, adj = 0)


dev.off()




