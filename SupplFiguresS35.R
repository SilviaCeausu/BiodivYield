###################################################################
#                                                                 #
####                Supplementary figure S35                   ####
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
####    Intensification vs expansion map - 1% of yield gap production increase    ####
##########################################################################
#This is the script for figure 5 in the main text of the article, for the 1% production increase through either expansion or intensification
#First, I calculate how many cells have invalid land-use cover percentages and need to be removed from the analysis
data.ls <- c("MaizeSR", "SoySR", "WheatSR", "RiceSR", 
             "MaizeAb", "SoyAb", "WheatAb", "RiceAb", 
             "MaizeRCAR", "SoyRCAR", "WheatRCAR", "RiceRCAR")


key.columns <- c("SR_1perGapDiff_maize", "SR_1perGapDiff_soybean", "SR_1perGapDiff_wheat", "SR_1perGapDiff_rice",
                 "Ab_1perGapDiff_maize", "Ab_1perGapDiff_soybean", "Ab_1perGapDiff_wheat", "Ab_1perGapDiff_rice",
                 "RCAR_1perGapDiff_maize", "RCAR_1perGapDiff_soybean", "RCAR_1perGapDiff_wheat", "RCAR_1perGapDiff_rice")

NoCells_initial <- data.frame(Maize = rep(0,3), Soy = rep(0,3), Wheat = rep(0,3), Rice = rep(0,3))
rownames(NoCells_initial) <- c("SR", "Ab", "RCAR")

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  NoCells_initial[ifelse(i%%3 == 0, 3, i%%3), ifelse(i%%4 == 0, 4, i%%4)] <- nrow(dat[!is.na(dat[,key.columns[i]]),])
}

condition1.columns <- rep(c("PV_1perGapExpansion_primVegPer_maize", 
                            "PV_1perGapExpansion_primVegPer_soybean", 
                            "PV_1perGapExpansion_primVegPer_wheat", 
                            "PV_1perGapExpansion_primVegPer_rice"), 3)

condition2.columns <- rep(c("PV_1perGapExpansion_CroplandPer_maize", 
                            "PV_1perGapExpansion_CroplandPer_soybean", 
                            "PV_1perGapExpansion_CroplandPer_wheat", 
                            "PV_1perGapExpansion_CroplandPer_rice"), 3)

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  print(table((dat[,condition1.columns[i]]<0) | (dat[,condition2.columns[i]]>1)))
  dat[((dat[,condition1.columns[i]]<0) | (dat[,condition2.columns[i]]>1)), key.columns[i]] <- NA
  assign(data.ls[i], dat)
}

NoCells <- data.frame(Maize = rep(0,3), Soy = rep(0,3), Wheat = rep(0,3), Rice = rep(0,3))
rownames(NoCells) <- c("SR", "Ab", "RCAR")

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  NoCells[ifelse(i%%3 == 0, 3, i%%3), ifelse(i%%4 == 0, 4, i%%4)] <- nrow(dat[!is.na(dat[,key.columns[i]]),])
}

PerRemoved <- ((NoCells_initial - NoCells)/NoCells_initial)*100
PerRemoved

# Maize       Soy     Wheat      Rice
# SR   0.36569 0.2872295 0.3427531 0.0503559
# Ab   0.36569 0.2872295 0.3427531 0.0503559
# RCAR 0.36569 0.2872295 0.3427531 0.0503559

output.ls <- paste0(data.ls, "_mapping")


combined.values <- c()

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  combined.values <- c(combined.values, 100*dat[,key.columns[i]])
  #dat[(dat[,key.columns[i]]==0),key.columns[i]] <- NA
  #print(head(dat))
  r<-rasterFromXYZ(xyz = data.frame(x = dat$x, y = dat$y, z = 100*dat[,key.columns[i]]),
                   crs = MyCRS)
  r.reproj <- projectRaster(r, crs = "+proj=longlat +datum=WGS84 +no_defs", method = "ngb")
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
# Maize 0.6533530 0.5498573 0.2422379
# Soy   0.1405671 0.5908461 0.2561543
# Wheat 0.3236930 0.6068151 0.2701756
# Rice  0.4278521 0.3635644 0.5109131

YieldVsAreaDFintensification
##this is the ratio of raster cells in which intensification had a better biodiversity outcome
# SR        Ab      RCAR
# Maize 0.3188354 0.4224467 0.7078794
# Soy   0.8007051 0.3514903 0.6860854
# Wheat 0.6437632 0.3606544 0.6721335
# Rice  0.5524514 0.6168336 0.4695216

YieldVsAreaDFequal
# SR         Ab       RCAR
# Maize 0.02415471 0.02403911 0.04622581
# Soy   0.05585555 0.05479129 0.05488804
# Wheat 0.02911626 0.02910294 0.05426332
# Rice  0.01919294 0.01909852 0.01906181



##########################################################
####                			                            ####
####  	EXPANSION VS INTENSIFICATION  1% OF YIELD GAP	####
####                			                            ####
##########################################################

#Third, create the map with a common color scale
####  SPECIES RICHNESS ####

world_map <- map_data("world")

MaizeSR_mapping$z[MaizeSR_mapping$z == 0] <- NA

MaizeSRChange_p <- ggplot(MaizeSR_mapping) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      na.value = "lightgrey",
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

SoySR_mapping$z[SoySR_mapping$z == 0] <- NA

SoySRChange_p <- ggplot(SoySR_mapping) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      na.value = "lightgrey",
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

WheatSR_mapping$z[WheatSR_mapping$z == 0] <- NA

WheatSRChange_p <- ggplot(WheatSR_mapping) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      na.value = "lightgrey",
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

RiceSR_mapping$z[RiceSR_mapping$z == 0] <- NA

RiceSRChange_p <- ggplot(RiceSR_mapping) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      na.value = "lightgrey",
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

MaizeAb_mapping$z[MaizeAb_mapping$z == 0] <- NA

MaizeAbChange_p <- ggplot(MaizeAb_mapping) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      na.value = "lightgrey",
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

SoyAb_mapping$z[SoyAb_mapping$z == 0] <- NA

SoyAbChange_p <- ggplot(SoyAb_mapping) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      na.value = "lightgrey",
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

WheatAb_mapping$z[WheatAb_mapping$z == 0] <- NA

WheatAbChange_p <- ggplot(WheatAb_mapping) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      na.value = "lightgrey",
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

RiceAb_mapping$z[RiceAb_mapping$z == 0] <- NA

RiceAbChange_p <- ggplot(RiceAb_mapping) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      na.value = "lightgrey",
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

MaizeRCAR_mapping$z[MaizeRCAR_mapping$z == 0] <- NA

MaizeRCARChange_p <- ggplot(MaizeRCAR_mapping) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      na.value = "lightgrey",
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

SoyRCAR_mapping$z[SoyRCAR_mapping$z == 0] <- NA

SoyRCARChange_p <- ggplot(SoyRCAR_mapping) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      na.value = "lightgrey",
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

WheatRCAR_mapping$z[WheatRCAR_mapping$z == 0] <- NA

WheatRCARChange_p <- ggplot(WheatRCAR_mapping) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      na.value = "lightgrey",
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

RiceRCAR_mapping$z[RiceRCAR_mapping$z == 0] <- NA

RiceRCARChange_p <- ggplot(RiceRCAR_mapping) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "lightgrey", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(combined.values, na.rm = TRUE)))*-1, -3, -2, -1, 0, 1, 2, 3, max(abs(range(combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(combined.values, na.rm = TRUE)))*-1, max(abs(range(combined.values, na.rm = TRUE)))),
                      na.value = "lightgrey",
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


ggsave2(filename = paste0(outDir, "FigureS35_AreaYieldScenrioDiff_1perGapDiff.tiff"),
        width = 23,
        height = 25,
        units = "cm")

