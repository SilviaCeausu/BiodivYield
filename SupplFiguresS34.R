###################################################################
#                                                                 #
####                Supplementary figure S34                   ####
#                                                                 #
###################################################################

SRdataDir <- "11_SpeciesRichnessProjections/"
AbdataDir <- "12_AbundanceProjections/"
RCARdataDir <- "13_RCARProjections/"



outDir <- "Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)

MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

#Packages
library(raster)
library(sp)
library(scales)
library(tidyr)
library(ggplot2)
library(patchwork)
library(maps)
library(cowplot)
library(gplots)
library(plyr)
library(ggpubr)

#run my functions
source("00a_Functions.R")
#source("00c_GLMERSelect_weights.R")
#source("00d_PlotDataGLMER_TMB.R")
#source("00e_GlmmTMB_predict_edit.R")
#source(system.file("other_methods","influence_mixed.R", package="glmmTMB"))

#upload projections data
#SPECIES RICHNESS
MaizeSR <- readRDS(paste0(SRdataDir, "MaizeSRProjections.rds"))
SoySR <- readRDS(paste0(SRdataDir, "SoySRProjections.rds"))
WheatSR <- readRDS(paste0(SRdataDir, "WheatSRProjections.rds"))
RiceSR <- readRDS(paste0(SRdataDir, "RiceSRProjections.rds"))

#TOTAL ABUNDANCE
MaizeAb <- readRDS(paste0(AbdataDir, "MaizeAbProjections.rds"))
SoyAb <- readRDS(paste0(AbdataDir, "SoyAbProjections.rds"))
WheatAb <- readRDS(paste0(AbdataDir, "WheatAbProjections.rds"))
RiceAb <- readRDS(paste0(AbdataDir, "RiceAbProjections.rds"))

#RCAR
MaizeRCAR <- readRDS(paste0(RCARdataDir, "MaizeRCARProjections.rds"))
SoyRCAR <- readRDS(paste0(RCARdataDir, "SoyRCARProjections.rds"))
WheatRCAR <- readRDS(paste0(RCARdataDir, "WheatRCARProjections.rds"))
RiceRCAR <- readRDS(paste0(RCARdataDir, "RiceRCARProjections.rds"))

##########################################################################
####    Intensification vs expansion map - 10% production increase    ####
##########################################################################
#This is the script for figure 5 in the main text of the article, for the 1% production increase through either expansion or intensification
#First, I calculate how many cells have invalid land-use cover percentages and need to be removed from the analysis
data.ls <- c("MaizeSR", "SoySR", "WheatSR", "RiceSR", 
             "MaizeAb", "SoyAb", "WheatAb", "RiceAb", 
             "MaizeRCAR", "SoyRCAR", "WheatRCAR", "RiceRCAR")


key.columns <- c("SR_1perDiff_10perArea_maize", "SR_1perDiff_10perArea_soybean", "SR_1perDiff_10perArea_wheat", "SR_1perDiff_10perArea_rice",
                 "Ab_1perDiff_10perArea_maize", "Ab_1perDiff_10perArea_soybean", "Ab_1perDiff_10perArea_wheat", "Ab_1perDiff_10perArea_rice",
                 "RCAR_1perDiff_10perArea_maize", "RCAR_1perDiff_10perArea_soybean", "RCAR_1perDiff_10perArea_wheat", "RCAR_1perDiff_10perArea_rice")


output.ls <- paste0(data.ls, "_mapping")


combined.values <- c()

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  combined.values <- c(combined.values, 100*dat[,key.columns[i]])
  #print(head(dat))
  r<-rasterFromXYZ(xyz = data.frame(x = dat$x, y = dat$y, z = 100*dat[,key.columns[i]]),
                   crs = MyCRS)
  r.reproj <- projectRaster(r, crs = "+proj=longlat +datum=WGS84 +no_defs")
  assign(output.ls[i], as.data.frame(r.reproj, na.rm = TRUE, xy = TRUE))
  print(i)
}

YieldVsAreaDFexpansion <- data.frame(cbind(SR = rep(0,4), Ab = rep(0,4), RCAR = rep(0,4)), row.names = c("Maize", "Soy", "Wheat", "Rice"))
YieldVsAreaDFintensification <- data.frame(cbind(SR = rep(0,4), Ab = rep(0,4), RCAR = rep(0,4)), row.names = c("Maize", "Soy", "Wheat", "Rice"))
YieldVsAreaDFequal <- data.frame(cbind(SR = rep(0,4), Ab = rep(0,4), RCAR = rep(0,4)), row.names = c("Maize", "Soy", "Wheat", "Rice"))

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  C <- unname(which(sapply(X = colnames(YieldVsAreaDFexpansion), FUN = function(X) {grepl(X, data.ls[[i]])})))
  print(C)
  R <- unname(which(sapply(X = rownames(YieldVsAreaDFexpansion), FUN = function(X) {grepl(X, data.ls[[i]])})))
  print(R)
  YieldVsAreaDFequal[R,C] <- length(which(dat[,key.columns[i]] == 0))/nrow(dat)
  if (C == 3){
    YieldVsAreaDFintensification[R,C] <- length(which(dat[,key.columns[i]] > 0))/nrow(dat)
    YieldVsAreaDFexpansion[R,C] <- length(which(dat[,key.columns[i]] < 0))/nrow(dat)
  } else {
    YieldVsAreaDFexpansion[R,C] <- length(which(dat[,key.columns[i]] > 0))/nrow(dat)
    YieldVsAreaDFintensification[R,C] <- length(which(dat[,key.columns[i]] < 0))/nrow(dat)
  }
}



YieldVsAreaDFexpansion
#this is the ratio of raster cells in which farmland expansion had a better biodiversity outcome 
# SR        Ab      RCAR
# Maize 0.7001229 0.5840946 0.2556165
# Soy   0.1447455 0.6058063 0.2700622
# Wheat 0.3526095 0.6562346 0.2818034
# Rice  0.4288067 0.3579098 0.5150045

YieldVsAreaDFintensification
##this is the ratio of raster cells in which intensification had a better biodiversity outcome
# SR        Ab      RCAR
# Maize 0.2998771 0.4159054 0.7443835
# Soy   0.8550247 0.3941937 0.7299378
# Wheat 0.6473905 0.3437654 0.7180190
# Rice  0.5711933 0.6420902 0.4849955

YieldVsAreaDFequal
# SR Ab         RCAR
# Maize 0.0000000000  0 0.0000000000
# Soy   0.0002297836  0 0.0000000000
# Wheat 0.0000000000  0 0.0001775923
# Rice  0.0000000000  0 0.0000000000



##############################################
####                			                ####
####  	EXPANSION VS INTENSIFICATION  10%	####
####                			                ####
##############################################

#Third, create the map with a common color scale
####  SPECIES RICHNESS ####

world_map <- map_data("world")

MaizeSRChange_p <- ggplot(MaizeSR_mapping[MaizeSR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +  
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "a", title = "Species richness", y = "Maize") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 15),
        axis.title.y=element_text(angle=0, vjust = 0.5, size = 15),
        #plot.tag = element_text(hjust = 0),
        #plot.tag.location = "panel",
        plot.tag.position = c(0.15,0.95),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        plot.margin = unit(c(0.5, 0, 0, 0.5), "cm"),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  SOYBEAN ####

SoySRChange_p <- ggplot(SoySR_mapping[SoySR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "b", y = "Soybean") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        axis.title.y=element_text(angle=0, vjust = 0.5, size = 15),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        plot.tag.position = c(0.15,0.95),
        plot.margin = unit(c(0.5, 0, 0, 0.5), "cm"),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  WHEAT ####


WheatSRChange_p <- ggplot(WheatSR_mapping[WheatSR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "c", y = "Wheat") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        axis.title.y=element_text(angle=0, vjust = 0.5, size = 15),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        plot.margin = unit(c(0.5, 0, 0, 0.5), "cm"),
        plot.tag.position = c(0.15,0.95),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

# ####  RICE ####

RiceSRChange_p <- ggplot(RiceSR_mapping[RiceSR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +  
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "d", y = "Rice") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        axis.title.y=element_text(angle=0, vjust = 0.5, size = 15),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = unit(c(0.5, 0, 0, 0.5), "cm"),
        plot.tag.position = c(0.15,0.95),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))


####  ABUNDANCE ####

####  MAIZE ####

MaizeAbChange_p <- ggplot(MaizeAb_mapping[MaizeAb_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "e", title = "Total abundance") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 15),
        #plot.tag.position = "top",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  SOYBEAN ####

SoyAbChange_p <- ggplot(SoyAb_mapping[SoyAb_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "f") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  WHEAT ####

WheatAbChange_p <- ggplot(WheatAb_mapping[WheatAb_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "g") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  RICE ####

RiceAbChange_p <- ggplot(RiceAb_mapping[RiceAb_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "h") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  RCAR ####

####  MAIZE ####

MaizeRCARChange_p <- ggplot(MaizeRCAR_mapping[MaizeRCAR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "i", title = "RCAR") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        plot.title = element_text(hjust = 0.5, size = 15),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = unit(c(0, 0, 0, 0), "cm"),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

# ####  SOYBEAN ####

SoyRCARChange_p <- ggplot(SoyRCAR_mapping[SoyRCAR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +  
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "j") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  WHEAT ####

WheatRCARChange_p <- ggplot(WheatRCAR_mapping[WheatRCAR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "k") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))

####  RICE ####

RiceRCARChange_p <- ggplot(RiceRCAR_mapping[RiceRCAR_mapping$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      labels = c("Intensification better", "", "", "", "", "", "", "", "Expansion better"), 
                      values = scales::rescale(c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "l") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 8)) +
  coord_cartesian(ylim = c(-50, 90))


MyPlot <- (MaizeSRChange_p + MaizeAbChange_p + MaizeRCARChange_p) /
  (SoySRChange_p + SoyAbChange_p + SoyRCARChange_p) /
  (WheatSRChange_p + WheatAbChange_p + WheatRCARChange_p) /
  (RiceSRChange_p + RiceAbChange_p + RiceRCARChange_p) & theme(legend.position = "bottom")# & coord_cartesian(clip = "off")

MyPlot + plot_layout(guides = "collect")


ggsave2(filename = paste0(outDir, "FigureS34_AreaYieldScenrioDiff_1perDiff_10perArea.tiff"),
        width = 23,
        height = 25,
        units = "cm")

