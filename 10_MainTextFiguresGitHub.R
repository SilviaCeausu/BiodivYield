############################################################
#                                                          #
####                Main text figure                    ####
#                                                          #
############################################################


SRdataDir <- "7_SpeciesRichnessModelOutputs/"
AbdataDir <- "8_AbundanceModelOutputs/"
RCARdataDir <- "9_RCARModelOutputs/"

outDir <- "10_MainTextFigures/"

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
library(unikn)
library(tidyr)
library(ggplot2)
library(MuMIn)
library(stringi)
library(patchwork)
#library(ggnewscale)

#run my functions
source("00a_Functions14092023.R")
source("00d_GLMERSelect_weights15062021.R")
source("00e_PlotDataGLMER_TMB11072023.R")
source("00g_GlmmTMB_predict_edit.R")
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

NonCropSRmodel <- readRDS("6_Non-cropModelOutputs/LandscapeCategM_SR.rds")
PredictsData <- read.csv("5_ModelDataframes/NonCropModelDF.csv")
nonCropData <- merge(NonCropSRmodel[["data"]], PredictsData, by = "SSBS", all = FALSE)
nonCropData$LandscapeType <- ifelse(nonCropData$PrimVegAgrCateg == "PV_nat_landscape" | nonCropData$PrimVegAgrCateg == "Cropland_nat_landscape", 
                                    "Natural_landscape", 
                                    "Human_modified_landscape")

#Map figure of location of sites and studies
allData <- merge(MaizeEstimatesSR[[4]], SoyEstimatesSR[[4]], by = c("SSBS"), all = TRUE, suffixes = c("_mz", "_sy")) |>
  merge(WheatEstimatesSR[[4]], by = c("SSBS"), all = TRUE, suffixes = c("", "_wh")) |>
  merge(RiceEstimatesSR[[4]], by = c("SSBS"), all = TRUE, suffixes = c("", "_rc"))

for(i in 1:nrow(allData)){
  if(is.na(allData$Latitude_WGS84[i])){
    allData$Latitude_WGS84[i] <- allData[i,grep("Latitude_WGS84", colnames(allData))][which(!is.na(allData[i,grep("Latitude_WGS84", colnames(allData))]))][1,1]
    allData$Longitude_WGS84[i] <- allData[i,grep("Longitude_WGS84", colnames(allData))][which(!is.na(allData[i,grep("Longitude_WGS84", colnames(allData))]))][1,1]
    allData$biome2groups[i] <- allData[i,grep("biome2groups", colnames(allData))][which(!is.na(allData[i,grep("biome2groups", colnames(allData))]))][1,1]
  }
}

mappingData <- data.frame(unique(allData[,c("Longitude_WGS84", "Latitude_WGS84", "biome2groups")]))
mappingData$NoCrops <- 0
for(j in 1:nrow(mappingData)){
  mappingData$NoSites[j] <- length(which(grepl(mappingData[j,"Longitude_WGS84"], allData[,"Longitude_WGS84"])&grepl(mappingData[j,"Latitude_WGS84"], allData[,"Latitude_WGS84"])))
  NoSt <- which(grepl(mappingData[j,"Longitude_WGS84"], allData[,"Longitude_WGS84"])&grepl(mappingData[j,"Latitude_WGS84"], allData[,"Latitude_WGS84"]))
  for(k in c("Earthstat_yield_mz", "Earthstat_yield_sy", "Earthstat_yield", "Earthstat_yield_rc"))
    if(any(!is.na(allData[NoSt, k]))){
    mappingData$NoCrops[j] <- mappingData$NoCrops[j] + 1
    }
}





# plot the raster in ggplot
world_map <- map_data("world")

# map of sites
p1 <-ggplot() +
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "lightgrey",  size = 0.1) +
  geom_point(data = nonCropData, aes(x = Longitude_WGS84, y = Latitude_WGS84, shape = LandUse, color = LandscapeType), alpha = 1/2, size = 1) +
  #scale_size(range = c(1,4), guide = "none")+
  scale_color_manual(name = "LandscapeType", values = c("Human_modified_landscape" = "#976894", "Natural_landscape" = "#308344"), labels = c("Human modified landscape", "Natural landscape"))+
  labs(fill = "", tag = "A") +
  #scale_fill_manual(name = "biome2groups", values = c("non-tropical" = "#2C5985","tropical" = "#DB5920"), labels = c("Non-tropical", "Tropical"), guide = "none")+
  theme(axis.title = element_blank(),
        plot.background = element_blank(),
        panel.background = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        legend.key = element_blank(),
        legend.position = "bottom",
        legend.direction = "horizontal", 
        legend.box = "vertical",
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 7)) +
  #  ggtitle("S1")+
  coord_cartesian(ylim = c(-50, 90)) +
  guides(shape=guide_legend(title="Land use type")) + 
  guides(color=guide_legend(title="Landscape type", override.aes = list(alpha = 1)))



p2 <-ggplot() +
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "lightgrey",  size = 0.1) + 
  geom_point(data = mappingData, aes(x = Longitude_WGS84, y = Latitude_WGS84, colour = biome2groups, fill = biome2groups, size = NoSites), shape = 21, alpha = 1/5) +
  #scale_size(range = c(3,10))+
  scale_color_manual(name = "biome2groups", values = c("non-tropical" = "#2C5985","tropical" = "#DB5920"), labels = c("Non-tropical sites", "Tropical sites"))+
  scale_fill_manual(name = "biome2groups", values = c("non-tropical" = "#2C5985","tropical" = "#DB5920"), labels = c("Non-tropical sites", "Tropical sites"))+
  labs(fill = "", tag = "B") +
  # scale_color_stepsn(name = "NoCrops", colours = c("#F8BC58", "#F3892D", "#DB5920", "#A53D25"))+
  # scale_fill_stepsn(name = "NoCrops", colours = c("#F8BC58", "#F3892D", "#DB5920", "#A53D25"))+
  # new_scale_color()+
  # new_scale_fill()+
  # geom_point(data = mappingData[mappingData$biome2groups == "non-tropical",], aes(x = Longitude_WGS84, y = Latitude_WGS84, colour = NoCrops, fill = NoCrops, size = NoStudies), shape = 21) +
  # scale_color_stepsn(name = "NoCrops", colours = c("#A1D5D2", "#63B1C1", "#3585A6", "#2C5985"))+
  # scale_fill_stepsn(name = "NoCrops", colours = c("#A1D5D2", "#63B1C1", "#3585A6", "#2C5985"))+
  theme(axis.title = element_blank(), 
        plot.background = element_blank(), 
        panel.background = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        legend.key = element_blank(),
        #plot.margin = margin(1,1,1,1, "cm"),
        legend.position = "bottom",
        legend.direction = "horizontal", 
        legend.box = "vertical",
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 7))+
  #  ggtitle("S1")+
  coord_cartesian(ylim = c(-50, 90))+ 
  guides(fill=guide_legend(title="Biomes"), color=guide_legend(title="Biomes", override.aes = list(size = 5, alpha = 1)))+
  guides(size=guide_legend(title="Number of sites"))



p1 + p2

#p1 + inset_element(p2, left = 0.6, bottom = 0, right = 1, top = 0.4, align_to = "full")

# save plot
ggsave(filename = paste0(outDir, "/PREDICTS_points_map.tiff"), height = 4, width = 8)


#Main figure of yield effects
#plotting function
plotting_fun<-function(data_to_plot, 
                       column_x, 
                       column_to_scale_by, 
                       data_plus, 
                       data_minus, 
                       cols, 
                       xlab, 
                       ylab, 
                       title, 
                       ylim, 
                       scale = TRUE, 
                       xlim = c(0,6), 
                       lty, 
                       add = FALSE,
                       lwd,
                       logY = FALSE){
  y<-list()
  yplus<-list()
  yminus<-list()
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
          lines(column_x[[i]], y[[i]], type = "l", 
                col = cols[[i]], xlab = xlab, ylab = ylab, main = title, ylim = ylim, xlim = xlim, lty = lty[i], bty = 'L', lwd = lwd[i])
        } else {
          plot(column_x[[i]], y[[i]], type = "l", 
               col = cols[[i]], xlab = xlab, ylab = ylab, main = title, ylim = ylim, xlim = xlim, lty = lty[i], bty = 'L', lwd = lwd[i], yaxt = "n")
          places<-seq(ceiling(ylim[1]), floor(ylim[2]), by = 1)
          #print(places)
          axis(2, at = places, labels = ifelse(places == 0, paste0(0, "%"), paste0(10^places*100, "%")))
        }
      } else{
        lines(column_x[[i]], y[[i]],col = cols[[i]], lty = lty[i], lwd = lwd[i])
      }
    } else {
      if (i == 1){
        if(add){
          lines(column_x[[i]], y[[i]], type = "l", 
              col = cols[[i]], xlab = xlab, ylab = ylab, main = title, ylim = ylim, xlim = xlim, lty = lty[i], bty = 'L', lwd = lwd[i])
        } else {
          plot(column_x[[i]], y[[i]], type = "l", 
             col = cols[[i]], xlab = xlab, ylab = ylab, main = title, ylim = ylim, xlim = xlim, lty = lty[i], bty = 'L', lwd = lwd[i], yaxt = "n")
          places<-seq(ceiling(ylim[1]), floor(ylim[2]), by = 0.5)
          axis(2, at = places, labels = paste0((places-1)*100, "%"))
        }
      } else{
        lines(column_x[[i]], y[[i]],col = cols[[i]], lty = lty[i], lwd = lwd[i])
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
    polygon(X.Vec, Y.Vec, col = paste(cols[i], 
                                      "33", sep = ""), border = NA, lty = lty[i])
  }
  return(list(y, yplus, yminus))
}

###############
tiff(filename = paste0(outDir, "BdYieldCurves.tiff"), width=35, height=15, units="cm", res=300)
par(mfrow = c(1,3)
   ,xpd =  TRUE
    )
par(mai = c(0.2,0.2,0.2,0.2)
   , xpd = TRUE
    )
par(omi = c(0.2,0.2, 0.2,0.2)
  , xpd = TRUE
    )
SRplotting <- plotting_fun(data_to_plot = list(MaizeEstimatesSR[[5]][["EarthstatBoku"]][,"y"],
                                               SoyEstimatesSR[[5]][["EarthstatBoku"]][,"y"],
                                               WheatEstimatesSR[[5]][["EarthstatBoku"]][["y"]][,"Cropland"],
                                               WheatEstimatesSR[[5]][["EarthstatBoku"]][["y"]][,"Primary vegetation"],
                                               RiceEstimatesSR[[5]][["EarthstatBoku"]][,"y"]),
                           column_x = list(rescale(MaizeEstimatesSR[[5]][["EarthstatBoku"]][,"YieldValues"], to = c(0,1)),
                                           rescale(SoyEstimatesSR[[5]][["EarthstatBoku"]][,"YieldValues"], to = c(0,1)),
                                           rescale(WheatEstimatesSR[[5]][["EarthstatBoku"]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(WheatEstimatesSR[[5]][["EarthstatBoku"]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(RiceEstimatesSR[[5]][["EarthstatBoku"]][,"YieldValues"], to = c(0,1))), 
                           column_to_scale_by = list(MaizeEstimatesSR[[5]][["EarthstatBoku"]][,"y"],
                                                     SoyEstimatesSR[[5]][["EarthstatBoku"]][,"y"],
                                                     WheatEstimatesSR[[5]][["EarthstatBoku"]][["y"]][,"Primary vegetation"],
                                                     WheatEstimatesSR[[5]][["EarthstatBoku"]][["y"]][,"Primary vegetation"],
                                                     RiceEstimatesSR[[5]][["EarthstatBoku"]][,"y"]), 
                           data_plus = list(MaizeEstimatesSR[[5]][["EarthstatBoku"]][,"yplus"],
                                            SoyEstimatesSR[[5]][["EarthstatBoku"]][,"yplus"],
                                            WheatEstimatesSR[[5]][["EarthstatBoku"]][["yplus"]][,"Cropland"],
                                            WheatEstimatesSR[[5]][["EarthstatBoku"]][["yplus"]][,"Primary vegetation"],
                                            RiceEstimatesSR[[5]][["EarthstatBoku"]][,"yplus"]), 
                           data_minus = list(MaizeEstimatesSR[[5]][["EarthstatBoku"]][,"yminus"],
                                             SoyEstimatesSR[[5]][["EarthstatBoku"]][,"yminus"],
                                             WheatEstimatesSR[[5]][["EarthstatBoku"]][["yminus"]][,"Cropland"],
                                             WheatEstimatesSR[[5]][["EarthstatBoku"]][["yminus"]][,"Primary vegetation"],
                                             RiceEstimatesSR[[5]][["EarthstatBoku"]][,"yminus"]), 
                           cols = c("#FFD700", "#FF0000", "#008080", "#3CB371" , "#000080"), 
                           xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Species richness", 
                           ylim = c(0, 2.3), 
                           scale = TRUE, 
                           xlim = c(0,1),
                           lwd = rep(3, 5),
                           lty = c(1, 3 ,5 ,5 , 4), 
                           add = FALSE)

legend("topleft", 
       #inset = c(0, -0.07),
       col = c("#FFD700", "#FF0000", "#008080", "#3CB371" , "#000080"), 
       c("Maize", "Soy", "Wheat - Cropland", "Wheat - Primary vegetation", "Rice"), 
       lwd = rep(2.5, 5),
       lty = c(1, 3 ,5 , 5 , 4), 
       cex = 1.5, bty = "n")

text(x = 0, y = 2.4, labels = "A.", cex = 1.5)


#mtext(text = "A.", side = 3, line = 1, outer = TRUE, adj = 0, cex = 1.5)

###############
Abplotting <- plotting_fun(data_to_plot = list(MaizeEstimatesAb[[5]][["EarthstatBoku"]][[1]][["y"]][,"Cropland"],
                                               MaizeEstimatesAb[[5]][["EarthstatBoku"]][[2]][["y"]][,"Cropland"],
                                               SoyEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"tropical"],
                                               SoyEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"non-tropical"],
                                               WheatEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"Cropland"],
                                               WheatEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"Primary vegetation"],
                                               RiceEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"Cropland"]),
                           column_x = list(rescale(MaizeEstimatesAb[[5]][["EarthstatBoku"]][[1]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(MaizeEstimatesAb[[5]][["EarthstatBoku"]][[2]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(SoyEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(SoyEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(WheatEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(WheatEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(RiceEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"YieldValues"], to = c(0,1))), 
                           column_to_scale_by = list(MaizeEstimatesAb[[5]][["EarthstatBoku"]][[1]][["y"]][,"Primary vegetation"],
                                                     MaizeEstimatesAb[[5]][["EarthstatBoku"]][[2]][["y"]][,"Primary vegetation"],
                                                     SoyEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"tropical"],
                                                     SoyEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"non-tropical"],
                                                     WheatEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"Primary vegetation"],
                                                     WheatEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"Primary vegetation"],
                                                     RiceEstimatesAb[[5]][["EarthstatBoku"]][["y"]][,"Primary vegetation"]), 
                           data_plus = list(MaizeEstimatesAb[[5]][["EarthstatBoku"]][[1]][["yplus"]][,"Cropland"],
                                            MaizeEstimatesAb[[5]][["EarthstatBoku"]][[2]][["yplus"]][,"Cropland"],
                                            SoyEstimatesAb[[5]][["EarthstatBoku"]][["yplus"]][,"tropical"],
                                            SoyEstimatesAb[[5]][["EarthstatBoku"]][["yplus"]][,"non-tropical"],
                                            WheatEstimatesAb[[5]][["EarthstatBoku"]][["yplus"]][,"Cropland"],
                                            WheatEstimatesAb[[5]][["EarthstatBoku"]][["yplus"]][,"Primary vegetation"],
                                            RiceEstimatesAb[[5]][["EarthstatBoku"]][["yplus"]][,"Cropland"]), 
                           data_minus = list(MaizeEstimatesAb[[5]][["EarthstatBoku"]][[1]][["yminus"]][,"Cropland"],
                                             MaizeEstimatesAb[[5]][["EarthstatBoku"]][[2]][["yminus"]][,"Cropland"],
                                             SoyEstimatesAb[[5]][["EarthstatBoku"]][["yminus"]][,"tropical"],
                                             SoyEstimatesAb[[5]][["EarthstatBoku"]][["yminus"]][,"non-tropical"],
                                             WheatEstimatesAb[[5]][["EarthstatBoku"]][["yminus"]][,"Cropland"],
                                             WheatEstimatesAb[[5]][["EarthstatBoku"]][["yminus"]][,"Primary vegetation"],
                                             RiceEstimatesAb[[5]][["EarthstatBoku"]][["yminus"]][,"Cropland"]), 
                           cols = c("#FFD700", "#DAA520", "#FF0000", "#8B0000", "#008080", "#3CB371" , "#000080"), 
                           xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Total abundance", 
                           ylim = c(-1.5, 2.5), 
                           scale = TRUE, 
                           xlim = c(0,1), 
                           lwd = rep(3, 6),
                           lty = c(1, 1, 3 , 3, 5 , 5 , 4), 
                           add = FALSE, 
                           logY = TRUE)

legend("topleft", 
       #inset = c(0, -0.07),
       col = c("#FFD700", "#DAA520", "#FF0000", "#8B0000", "#008080", "#3CB371" , "#000080"), 
       c("Maize - Tropical", "Maize - Non-tropical", "Soy - Tropical", "Soy - Non-tropical", "Wheat - Cropland", "Wheat - Primary vegetation", "Rice - Cropland (similar for prim. veg.)"), 
       lwd = rep(3, 6),
       lty = c(1, 1 , 3, 3 ,5 , 5 , 4), 
       cex = 1.5, bty = "n")

text(x = 0, y = 2.7, labels = "B.", cex = 1.5)

#mtext(text = "B.", side = 3, line = 1, outer = TRUE, adj = 0, cex = 1.5)


###############
RCARplotting <- plotting_fun(data_to_plot = list(MaizeEstimatesRCAR[[5]][["EarthstatBoku"]][[1]][["y"]][,"Cropland"],
                                                 MaizeEstimatesRCAR[[5]][["EarthstatBoku"]][[2]][["y"]][,"Cropland"],
                                                 SoyEstimatesRCAR[[5]][["EarthstatBoku"]][[1]][["y"]][,"Cropland"],
                                                 SoyEstimatesRCAR[[5]][["EarthstatBoku"]][[2]][["y"]][,"Cropland"],
                                               WheatEstimatesRCAR[[5]][["EarthstatBoku"]][,"y"],
                                               RiceEstimatesRCAR[[5]][["EarthstatBoku"]][["y"]][,"Cropland"],
                                               RiceEstimatesRCAR[[5]][["EarthstatBoku"]][["y"]][,"Primary vegetation"]),
                           column_x = list(rescale(MaizeEstimatesRCAR[[5]][["EarthstatBoku"]][[1]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(MaizeEstimatesRCAR[[5]][["EarthstatBoku"]][[2]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(SoyEstimatesRCAR[[5]][["EarthstatBoku"]][[1]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(SoyEstimatesRCAR[[5]][["EarthstatBoku"]][[2]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(WheatEstimatesRCAR[[5]][["EarthstatBoku"]][,"YieldValues"], to = c(0,1)),
                                           rescale(RiceEstimatesRCAR[[5]][["EarthstatBoku"]][["y"]][,"YieldValues"], to = c(0,1)),
                                           rescale(RiceEstimatesRCAR[[5]][["EarthstatBoku"]][["y"]][,"YieldValues"], to = c(0,1))), 
                           column_to_scale_by = list(MaizeEstimatesRCAR[[5]][["EarthstatBoku"]][[1]][["y"]][,"Primary vegetation"],
                                                     MaizeEstimatesRCAR[[5]][["EarthstatBoku"]][[2]][["y"]][,"Primary vegetation"],
                                                     SoyEstimatesRCAR[[5]][["EarthstatBoku"]][[1]][["y"]][,"Primary vegetation"],
                                                     SoyEstimatesRCAR[[5]][["EarthstatBoku"]][[2]][["y"]][,"Primary vegetation"],
                                                     WheatEstimatesRCAR[[5]][["EarthstatBoku"]][,"y"],
                                                     RiceEstimatesRCAR[[5]][["EarthstatBoku"]][["y"]][,"Primary vegetation"],
                                                     RiceEstimatesRCAR[[5]][["EarthstatBoku"]][["y"]][,"Primary vegetation"]), 
                           data_plus = list(MaizeEstimatesRCAR[[5]][["EarthstatBoku"]][[1]][["yplus"]][,"Cropland"],
                                            MaizeEstimatesRCAR[[5]][["EarthstatBoku"]][[2]][["yplus"]][,"Cropland"],
                                            SoyEstimatesRCAR[[5]][["EarthstatBoku"]][[1]][["yplus"]][,"Cropland"],
                                            SoyEstimatesRCAR[[5]][["EarthstatBoku"]][[2]][["yplus"]][,"Cropland"],
                                            WheatEstimatesRCAR[[5]][["EarthstatBoku"]][,"yplus"],
                                            RiceEstimatesRCAR[[5]][["EarthstatBoku"]][["yplus"]][,"Cropland"],
                                            RiceEstimatesRCAR[[5]][["EarthstatBoku"]][["yplus"]][,"Primary vegetation"]), 
                           data_minus = list(MaizeEstimatesRCAR[[5]][["EarthstatBoku"]][[1]][["yminus"]][,"Cropland"],
                                             MaizeEstimatesRCAR[[5]][["EarthstatBoku"]][[2]][["yminus"]][,"Cropland"],
                                             SoyEstimatesRCAR[[5]][["EarthstatBoku"]][[1]][["yminus"]][,"Cropland"],
                                             SoyEstimatesRCAR[[5]][["EarthstatBoku"]][[2]][["yminus"]][,"Cropland"],
                                             WheatEstimatesRCAR[[5]][["EarthstatBoku"]][,"yminus"],
                                             RiceEstimatesRCAR[[5]][["EarthstatBoku"]][["yminus"]][,"Cropland"],
                                             RiceEstimatesRCAR[[5]][["EarthstatBoku"]][["yminus"]][,"Primary vegetation"]), 
                           cols = c("#FFD700", "#DAA520", "#FF0000", "#8B0000", "#008080", "#000080", "#7B68EE"), 
                           xlab = "Yield", 
                           ylab = "", 
                           title = "", #"Abundance-weighted average range size", 
                           ylim = c(-1, 2.5), 
                           scale = TRUE, 
                           xlim = c(0,1), 
                           lwd = rep(3, 7),
                           lty = c(1, 1 , 3 , 3, 5 , 4, 4), 
                           add = FALSE, 
                           logY = TRUE)

legend("topleft", 
       #inset = c(0, -0.07),
       col = c("#FFD700", "#DAA520", "#FF0000", "#8B0000", "#008080", "#000080", "#7B68EE"), 
       c("Maize - Tropical", "Maize - Non-tropical", "Soy - Tropical", "Soy - Non-tropical","Wheat" , "Rice - Cropland", "Rice - Primary vegetation"), 
       lwd = rep(3, 7),
       lty = c(1, 1 , 3 ,3 , 5 , 4, 4), 
       cex = 1.5, bty = "n")

text(x = 0, y = 2.7, labels = "C.", cex = 1.5)
#mtext(text = "C.", side = 3, line = 1, outer = TRUE, adj = 0, cex = 1.5)
#title(sub = "C.", line = 1, outer = TRUE, adj = 0, cex = 1.5)

dev.off()

