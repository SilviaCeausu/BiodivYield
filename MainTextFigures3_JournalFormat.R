###########################################################
#                                                          #
####                Main text figure                    ####
#                                                          #
############################################################
#This script creates the figures 1a and b, 3, 4 and 5. 
SRdataDir <- "../results/6_SpeciesRichnessModelOutputs/"
AbdataDir <- "../results/7_AbundanceModelOutputs/"
RCARdataDir <- "../results/8_RCARModelOutputs/"

outDir <- "../results/MainTextFigures/"
SupplTablesDir <- "../results/Supporting_tables/"


MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

#Packages
library(gplots)
library(common)
library(R.devices)
library(openxlsx)

#run my functions
source("00a_Functions.R")
source("00d_PlotDataGLMER_TMB.R")
source("00e_GlmmTMB_predict_edit.R")
source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))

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


#Main figure of yield effects - Figure 3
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
                       plot.type = "l"#,
                       #crop_name,
                       #metric_name,
                       #SavingDir = SupplTablesDir
                       ){
  y<-list()
  yplus<-list()
  yminus<-list()
  xlim <- range(column_x)
  output <- vector(mode = "list", length = length(data_to_plot))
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
      print(y[[i]])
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
          #print(unique(y[[i]]))
          MyPlaces <- c(log10(0.1), log10(0.5), 0)
          MyLabels <- c("-90", "-50", "0")
          if(ylim[2]<=0.3){
            MyPlaces <- c(MyPlaces, log10(2))
            #MyLabels <- paste0(10, supsc(2))
            #MyLabels <- c(MyLabels, paste0(10, supsc(2)))
            #MyLabels <- c(MyLabels, "100")
            MaxSup <- 2
          } else {
            if(ylim[2]<=1.04){
              MyPlaces <- c(MyPlaces, log10(2), log10(11))
              #MyLabels <- c(paste0(10, supsc(2)), paste0(10, supsc(3)))
              #MyLabels <- c(MyLabels, paste0(10, supsc(2)), paste0(10, supsc(3)))
              #MyLabels <- c(MyLabels, "100", "1000")
              MaxSup <- 3
            }else{
              if(ylim[2]<=2.5){
                MyPlaces <- c(MyPlaces, log10(2), log10(11), log10(101))
                #MyLabels <- c(paste0(10, supsc(2)), paste0(10, supsc(3)), paste0(10, supsc(4)))
                #MyLabels <- c(MyLabels, paste0(10, supsc(2)), paste0(10, supsc(3)), paste0(10, supsc(4)))
                #MyLabels <- c(MyLabels, "100", "1000", "10000")
                MaxSup <- 4
              } else {
                MyPlaces <- c(MyPlaces, log10(2), log10(11), log10(101), log10(1001))
                #MyLabels <- c(paste0(10, supsc(2)), paste0(10, supsc(3)), paste0(10, supsc(4)), paste0(10, supsc(5)))
                #MyLabels <- c(MyLabels, paste0(10, supsc(2)), paste0(10, supsc(3)), paste0(10, supsc(4)), paste0(10, supsc(5)))
                #MyLabels <- c(MyLabels, "100", "1000", "10000", "100000")
                MaxSup <- 5
              }
            }
          }
          axis(2, at = MyPlaces, 
               #labels = paste(c("-90", "-50", "0", MyLabels), "%"), 
               labels = c(MyLabels, sapply(2:MaxSup, function(x) as.expression(bquote(10^.(x))))), 
               #labels = MyLabels,
               las = 1, cex.lab = 1.1)
          axis(1, at = seq(xlim[1], xlim[2], length.out = 11), labels = seq(0, 1, 0.1), cex.lab = 1.1)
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
          places<-seq(ceiling(ylim[1]), floor(ylim[2]), by = 1)
          axis(2, at = places, labels = (places-1)*100, las = 1, cex.lab = 1.1)
          axis(1, at = seq(xlim[1], xlim[2], length.out = 11), labels = seq(0, 1, 0.1), cex.lab = 1.1)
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
    output[[i]] <- data.frame(Yield = column_x[[i]], BDmetric = y[[i]], BDmetricUpper = yplus[[i]], BDmetricLower = yminus[[i]])
  }
  #write.xlsx(x = output, file = paste0(SavingDir, crop_name, "_", metric_name, ".xlsx"))
  return(output)
}



################################################
####                                        ####
######### Per nat - yield interaction ##########
####                                        ####
################################################

####  SPECIES RICHNESS  ####
#create plotting data by creating lists od data frames for each crop and each biodiversity metric. 
#whether a list or data frame is created depends to whether land-use type was selected in the final model
#if land use type was selected in the final model, the list has two components: CL - cropland and PV - priamry vegetation
#these components or the entire data frame is obtained with the PlotDataGLMER_TMB function from the script 00d_PlotDataGLMER_TMB28102024.R. 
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
                                                   otherFactors = list(LandUse = "Cropland", biome2groups = "non-tropical"), xlab, ylab, #byFactor = "LandUse", 
                                                   logLink = "e"),
                                      PV = PlotDataGLMER_TMB(model = WheatEstimatesAb[[1]][[1]], data = WheatEstimatesAb[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_rs", byContEffect = NULL,
                                                             otherContEffects = WheatEstimatesAb[[6]][[1]], 
                                                             LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), WheatEstimatesAb[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                             otherFactors = list(LandUse = "Primary vegetation", biome2groups = "non-tropical"), xlab, ylab, #byFactor = "LandUse", 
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

RiceEstimatesRCARHighLowPerNat <- PlotDataGLMER_TMB(model = RiceEstimatesRCAR[[1]][[1]], data = RiceEstimatesRCAR[[2]][["EarthstatBoku"]], effects = "Earthstat_yield_log_rs", byContEffect = NULL,
                                                  otherContEffects = RiceEstimatesRCAR[[6]][[1]], 
                                                  LowHighComparison = TRUE, LowHighVar = "per_nat_resampled_rs", LowHighLevels = StdCenterNewPredictor(c(0.15, 0.85), RiceEstimatesRCAR[[2]][["EarthstatBoku"]]$per_nat_resampled),
                                                  otherFactors = list(biome2groups = "tropical"), xlab, ylab, byFactor = "LandUse", 
                                                  logLink = "10")

#Figure 3
pdf(file = paste0(outDir, "Figure3_AllCropsMetrics.pdf"), width=7.1, height=7.5)
#eps(file = paste0(outDir, "Figure3_AllCropsMetrics.eps"), width=7.1, height=8)
par(mfcol = c(4,4),
    xpd =  NA,
    mai = c(0.2, 0.3, 0.35, 0),
    omi = c(0.3, 0.45, 0.2, 0),
    #cex.lab = 1.5,
    cex.axis = 0.9
)
MaizeSRplotting <- plotting_fun(data_to_plot = list(MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"]),
                           column_x = list(MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"]), 
                           column_to_scale_by = list(MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"]), 
                           data_plus = list(MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"yplus"]), 
                           data_minus = list(MaizeEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"yminus"]), 
                           cols = col2hex(c("lightblue")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Species richness", 
                           ylim = c(0, 2), 
                           scale = TRUE, 
                           #xlim = c(0,1),
                           lwd = rep(3),
                           lty = 3, 
                           add = FALSE)

rug(MaizeEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[MaizeEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(MaizeEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[MaizeEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "Maize", side = 2, line = 5, outer = FALSE, adj = 0, cex = 0.7, las = 1)
mtext(text = "Species richness", side = 3, line = 2.5, outer = FALSE, cex = 0.7, las = 1)
mtext(text = "a", side = 3, line = 1, outer = FALSE, cex = 0.8, las = 1, adj = 0)
mtext(text = "%", side = 3, line = 0, outer = FALSE, cex = 0.7, las = 1, adj = 0)
#text(x = -1.3, y = 2.08, labels = "%", cex = 0.7, adj = 1)

SoySRplotting <- plotting_fun(data_to_plot = list(SoyEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"y"]),
                           column_x = list(SoyEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"]), 
                           column_to_scale_by = list(SoyEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"]), 
                           data_plus = list(SoyEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"yplus"]), 
                           data_minus = list(SoyEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"yminus"]), 
                           cols = col2hex(c("grey30")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Species richness", 
                           ylim = c(0, 2), 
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

mtext(text = "Soy", side = 2, line = 5, outer = FALSE, adj = 0, cex = 0.7, las = 1)
mtext(text = "b", side = 3, line = 1, outer = FALSE, cex = 0.8, las = 1, adj = 0)
mtext(text = "%", side = 3, line = 0, outer = FALSE, cex = 0.7, las = 1, adj = 0)

WheatSRplotting <- plotting_fun(data_to_plot = list(WheatEstimatesSRHighLowPerNat[["CL"]][["newdat_low"]][,"y"],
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

mtext(text = "Wheat", side = 2, line = 5, outer = FALSE, adj = 0, cex = 0.7, las = 1)
mtext(text = "c", side = 3, line = 1, outer = FALSE, cex = 0.8, las = 1, adj = 0)
mtext(text = "%", side = 3, line = 0, outer = FALSE, cex = 0.7, las = 1, adj = 0)

RiceSRplotting <- plotting_fun(data_to_plot = list(RiceEstimatesSRHighLowPerNat[["PV"]][["newdat_low"]][,"y"],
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
                           ylim = c(0, 5), 
                           scale = TRUE, 
                           xlim = c(0,1),
                           lwd = rep(3, 2),
                           lty = c(3, 3), 
                           add = FALSE)

rug(RiceEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_log_rs[RiceEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(RiceEstimatesSR[[2]][["EarthstatBoku"]]$Earthstat_yield_log_rs[RiceEstimatesSR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "Rice", side = 2, line = 5, outer = FALSE, adj = 0, cex = 0.7, las = 1)
mtext(text = "d", side = 3, line = 1, outer = FALSE, cex = 0.8, las = 1, adj = 0)
mtext(text = "%", side = 3, line = 0, outer = FALSE, cex = 0.7, las = 1, adj = 0)


MaizeAbplotting <- plotting_fun(data_to_plot = list(MaizeEstimatesAbHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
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

mtext(text = "Total abundance", side = 3, line = 2.5, outer = FALSE, cex = 0.7, las = 1)
mtext(text = "e", side = 3, line = 1, outer = FALSE, cex = 0.8, las = 1, adj = 0)
mtext(text = "%", side = 3, line = 0, outer = FALSE, cex = 0.7, las = 1, adj = 0)

SoyAbplotting <- plotting_fun(data_to_plot = list(SoyEstimatesAbHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
                                               SoyEstimatesAbHighLowPerNat[["CL"]][["y"]][,"non-tropical_low"],
						                                    SoyEstimatesAbHighLowPerNat[["CL"]][["y"]][,"tropical_high"],
                                               SoyEstimatesAbHighLowPerNat[["CL"]][["y"]][,"non-tropical_high"]),
                           column_x = list(SoyEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           SoyEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           SoyEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           SoyEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"]), 
                           column_to_scale_by = list(SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                     SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                     SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                     SoyEstimatesAbHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]), 
                           data_plus = list(SoyEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"tropical_low"],
                                               SoyEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_low"],
						                                    SoyEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"tropical_high"],
                                               SoyEstimatesAbHighLowPerNat[["CL"]][["yplus"]][,"non-tropical_high"]), 
                           data_minus = list(SoyEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"tropical_low"],
                                               SoyEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_low"],
						                                  SoyEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"tropical_high"],
                                               SoyEstimatesAbHighLowPerNat[["CL"]][["yminus"]][,"non-tropical_high"]), 
                           cols = col2hex(c("pink", "lightblue", "darkred", "darkblue")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Total abundance", 
                           ylim = c(-1.5, 2), 
                           scale = TRUE, 
                           xlim = c(0,1), 
                           lwd = rep(3, 8),
                           lty = c(1, 1, 1, 1), 
                           add = FALSE, 
                           logY = TRUE)


rug(SoyEstimatesAb[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[SoyEstimatesAb[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(SoyEstimatesAb[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[SoyEstimatesAb[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "f", side = 3, line = 1, outer = FALSE, cex = 0.8, las = 1, adj = 0)
mtext(text = "%", side = 3, line = 0, outer = FALSE, cex = 0.7, las = 1, adj = 0)

WheatAbplotting <- plotting_fun(data_to_plot = list(WheatEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"y"],
                                                    WheatEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"y"],
                                                    WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"y"],
                                                    WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"y"]),
                           column_x = list(WheatEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                           WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"]), 
                           column_to_scale_by = list(WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"y"],
                                                     WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"y"],
                                                     WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"y"],
                                                     WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"y"]), 
                           data_plus = list(WheatEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"yplus"],
                                            WheatEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"yplus"],
                                            WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"yplus"],
                                            WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"yplus"]), 
                           data_minus = list(WheatEstimatesAbHighLowPerNat[["CL"]][["newdat_low"]][,"yminus"],
                                             WheatEstimatesAbHighLowPerNat[["CL"]][["newdat_high"]][,"yminus"],
                                             WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_low"]][,"yminus"],
                                             WheatEstimatesAbHighLowPerNat[["PV"]][["newdat_high"]][,"yminus"]), 
                           cols = col2hex(c("lightblue", "lightblue", "blue", "blue")), 
                           #xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Total abundance", 
                           ylim = c(-2.3, 0.2), 
                           scale = TRUE, 
                           xlim = c(0,1), 
                           lwd = rep(3, 4),
                           lty = c(1, 3, 1 , 3), 
                           add = FALSE, 
                           logY = TRUE)


rug(WheatEstimatesAb[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[WheatEstimatesAb[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(WheatEstimatesAb[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[WheatEstimatesAb[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "g", side = 3, line = 1, outer = FALSE, cex = 0.8, las = 1, adj = 0)
mtext(text = "%", side = 3, line = 0, outer = FALSE, cex = 0.7, las = 1, adj = 0)

RiceAbplotting <- plotting_fun(data_to_plot = list(RiceEstimatesAbHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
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
                           ylim = c(-1.5, 1), 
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

mtext(text = "Yield", side = 1, line = 2.5, outer = FALSE, cex = 0.7)
mtext(text = "h", side = 3, line = 1, outer = FALSE, cex = 0.8, las = 1, adj = 0)
mtext(text = "%", side = 3, line = 0, outer = FALSE, cex = 0.7, las = 1, adj = 0)


MaizeRCARplotting <- plotting_fun(data_to_plot = list(MaizeEstimatesRCARHighLowPerNat[["CL"]][["y"]][,"tropical_low"],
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

mtext(text = "RCAR", side = 3, line = 2.5, outer = FALSE, cex = 0.7, las = 1)
mtext(text = "i", side = 3, line = 1, outer = FALSE, cex = 0.8, las = 1, adj = 0)
mtext(text = "%", side = 3, line = 0, outer = FALSE, cex = 0.7, las = 1, adj = 0)

legend(#"topright", 
       #inset = c(-1, 0),
      1.9, 3.2,
       col = c("pink", "lightblue", "grey60", "darkred", "darkblue", "grey10"), 
       c("Low percentage\nof natural vegetation,\ntropical\n", 
         "Low percentage\nof natural vegetation,\nnon-tropical\n", 
         "Low percentage\nof natural vegetation,\nno geographic\ndifferentiation\n",
         "High percentage\nof natural vegetation,\ntropical\n", 
         "High percentage\nof natural vegetation,\nnon-tropical\n", 
         "High percentage\nof natural vegetation,\nno geographic\ndifferentiation\n"), 
       lwd = rep(2.5, 5),
       lty = rep(1, 4), 
       cex = 0.9, bty = "n", xpd = NA)



SoyRCARplotting <- plotting_fun(data_to_plot = list(SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                 SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                 SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                 SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]),
                             column_x = list(SoyEstimatesRCARHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                             SoyEstimatesRCARHighLowPerNat[["PV"]][["newdat_low"]][,"Earthstat_yield_rs"],
                                             SoyEstimatesRCARHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"],
                                             SoyEstimatesRCARHighLowPerNat[["PV"]][["newdat_high"]][,"Earthstat_yield_rs"]), 
                             column_to_scale_by = list(SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_low"],
                                                       SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_low"],
                                                       SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"tropical_high"],
                                                       SoyEstimatesRCARHighLowPerNat[["PV"]][["y"]][,"non-tropical_high"]), 
                             data_plus = list(SoyEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"tropical_low"],
                                              SoyEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_low"],
                                              SoyEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"tropical_high"],
                                              SoyEstimatesRCARHighLowPerNat[["PV"]][["yplus"]][,"non-tropical_high"]), 
                             data_minus = list(SoyEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"tropical_low"],
                                               SoyEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_low"],
                                               SoyEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"tropical_high"],
                                               SoyEstimatesRCARHighLowPerNat[["PV"]][["yminus"]][,"non-tropical_high"]), 
                             cols = col2hex(c("pink", "lightblue", "darkred", "darkblue")), 
                             #xlab = "Yield", 
                             ylab = "", 
                             title = "", #"Abundance-weighted average range size", 
                             ylim = c(-1, 3.5), 
                             scale = TRUE, 
                             xlim = c(0,1), 
                             lwd = rep(3, 4),
                             lty = c(3 , 3, 3, 3), 
                             add = FALSE, 
                             logY = TRUE)



rug(SoyEstimatesRCAR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[SoyEstimatesRCAR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(SoyEstimatesRCAR[[2]][["EarthstatBoku"]]$Earthstat_yield_rs[SoyEstimatesRCAR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "j", side = 3, line = 1, outer = FALSE, cex = 0.8, las = 1, adj = 0)
mtext(text = "%", side = 3, line = 0, outer = FALSE, cex = 0.7, las = 1, adj = 0)

legend(#"topright", 
  #inset = c(-1, 0),
  3.15, -3,
  #col = c("pink", "lightblue", "darkred", "darkblue"), 
  c("Cropland\n", 
    "Primary vegetation"), 
  lwd = rep(2, 2),
  lty = c(1, 3), 
  cex = 0.9, bty = "n", xpd = NA)



WheatRCARplotting <- plotting_fun(data_to_plot = list(WheatEstimatesRCARHighLowPerNat[["newdat_low"]][,"y"]),
                             column_x = list(WheatEstimatesRCARHighLowPerNat[["newdat_low"]][,"Earthstat_yield_rs"]), 
                             column_to_scale_by = list(WheatEstimatesRCARHighLowPerNat[["newdat_low"]][,"y"]), 
                             data_plus = list(WheatEstimatesRCARHighLowPerNat[["newdat_low"]][,"yplus"]), 
                             data_minus = list(WheatEstimatesRCARHighLowPerNat[["newdat_low"]][,"yminus"]), 
                             cols = col2hex(c("grey30")), 
                             #xlab = "Yield", 
                             ylab = "", 
                             title = "", #"Abundance-weighted average range size", 
                             ylim = c(-1, 1), 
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

mtext(text = "k", side = 3, line = 1, outer = FALSE, cex = 0.8, las = 1, adj = 0)
mtext(text = "%", side = 3, line = 0, outer = FALSE, cex = 0.7, las = 1, adj = 0)

RiceRCARplotting <- plotting_fun(data_to_plot = list(RiceEstimatesRCARHighLowPerNat[["y"]][,"Primary vegetation_low"],
                                               RiceEstimatesRCARHighLowPerNat[["y"]][,"Primary vegetation_high"]),
                           column_x = list(RiceEstimatesRCARHighLowPerNat[["newdat_low"]][,"Earthstat_yield_log_rs"],
                                           RiceEstimatesRCARHighLowPerNat[["newdat_high"]][,"Earthstat_yield_log_rs"]), 
                           column_to_scale_by = list(RiceEstimatesRCARHighLowPerNat[["y"]][,"Primary vegetation_low"],
                                                     RiceEstimatesRCARHighLowPerNat[["y"]][,"Primary vegetation_high"]), 
                           data_plus = list(RiceEstimatesRCARHighLowPerNat[["yplus"]][,"Primary vegetation_low"],
                                            RiceEstimatesRCARHighLowPerNat[["yplus"]][,"Primary vegetation_high"]), 
                           data_minus = list(RiceEstimatesRCARHighLowPerNat[["yminus"]][,"Primary vegetation_low"],
                                               RiceEstimatesRCARHighLowPerNat[["yminus"]][,"Primary vegetation_high"]), 
                             cols = col2hex(c("pink", "darkred")), 
                             #xlab = "Yield", 
                             ylab = "", 
                             title = "", #"Abundance-weighted average range size", 
                             ylim = c(-1, 1), 
                             scale = TRUE, 
                             xlim = c(0,1), 
                             lwd = rep(3, 8),
                             lty = c(3, 3), 
                             add = FALSE, 
                             logY = TRUE)

rug(RiceEstimatesRCAR[[2]][["EarthstatBoku"]]$Earthstat_yield_log_rs[RiceEstimatesRCAR[[2]][["EarthstatBoku"]]$biome2groups == "tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "red")

rug(RiceEstimatesRCAR[[2]][["EarthstatBoku"]]$Earthstat_yield_log_rs[RiceEstimatesRCAR[[2]][["EarthstatBoku"]]$biome2groups == "non-tropical"], 
    ticksize = 0.03, side = 1, lwd = 0.5, col = "blue")

mtext(text = "l", side = 3, line = 1, outer = FALSE, cex = 0.8, las = 1, adj = 0)
mtext(text = "%", side = 3, line = 0, outer = FALSE, cex = 0.7, las = 1, adj = 0)

dev.off()



sheet_names = c("MaizeSR", 
                "SoySR", 
                "WheatSR_crop_low", "WheatSR_crop_high", "WheatSR_primVeg_low", "WheatSR_primVeg_high",
                "RiceSR_primVeg_low", "RiceSR_primVeg_high",
                "MaizeAb_crop_trop_low","MaizeAb_crop_nontrop_low", "MaizeAb_crop_trop_high","MaizeAb_crop_nontrop_high",
                "MaizeAb_primVeg_trop_low","MaizeAb_primVeg_nontrop_low", "MaizeAb_primVeg_trop_high","MaizeAb_primVeg_nontrop_high",
                "SoyAb_crop_trop_low","SoyAb_crop_nontrop_low", "SoyAb_crop_trop_high","SoyAb_crop_nontrop_high",
                "WheatAb_crop_low", "WheatAb_crop_high", "WheatAb_primVeg_low", "WheatAb_primVeg_high",
                "RiceAb_crop_trop_low","RiceAb_crop_nontrop_low", "RiceAb_crop_trop_high","RiceAb_crop_nontrop_high",
                "RiceAb_primVeg_trop_low","RiceAb_primVeg_nontrop_low", "RiceAb_primVeg_trop_high","RiceAb_primVeg_nontrop_high",
                "MaizeRCAR_crop_trop_low","MaizeRCAR_crop_nontrop_low", "MaizeRCAR_crop_trop_high","MaizeRCAR_crop_nontrop_high",
                "MaizeRCAR_primVeg_trop_low","MaizeRCAR_primVeg_nontrop_low", "MaizeRCAR_primVeg_trop_high","MaizeRCAR_primVeg_nontrop_high",
                "SoyRCAR_primVeg_trop_low","SoyRCAR_primVeg_nontrop_low", "SoyRCAR_primVeg_trop_high","SoyRCAR_primVeg_nontrop_high",
                "WheatRCAR_low",
                "RiceRCAR_prieg_low", "RiceRCAR_prieg_high"
                )
Figure3 <- createWorkbook()
for(i in 1:length(sheet_names)){
  addWorksheet(Figure3, sheetName = sheet_names[i])
}

writeData(Figure3, sheet_names[1], MaizeSRplotting[[1]])
writeData(Figure3, sheet_names[2], SoySRplotting[[1]])
for (i in 3:6) writeData(wb = Figure3, sheet = sheet_names[i], x = WheatSRplotting[[i-2]])
for(i in 7:8) writeData(Figure3, sheet_names[i], RiceSRplotting[[i-6]])

for(i in 9:16) writeData(Figure3, sheet_names[i], MaizeAbplotting[[i-8]])
for(i in 17:20) writeData(Figure3, sheet_names[i], SoyAbplotting[[i-16]])
for(i in 21:24) writeData(Figure3, sheet_names[i], WheatAbplotting[[i-20]])
for(i in 25:32) writeData(Figure3, sheet_names[i], RiceAbplotting[[i-24]])

for(i in 33:40) writeData(Figure3, sheet_names[i], MaizeRCARplotting[[i-32]])
for(i in 41:44) writeData(Figure3, sheet_names[i], SoyRCARplotting[[i-40]])
writeDataTable(Figure3, sheet_names[45], WheatRCARplotting[[1]])
for(i in 46:47) writeData(Figure3, sheet_names[i], RiceRCARplotting[[i-45]])


saveWorkbook(Figure3, paste0(SupplTablesDir, "Figure3.xlsx"), overwrite = TRUE)
