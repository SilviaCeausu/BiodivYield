##########################################################
####      SUPPLIMENTRY FIGURES        #################### 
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

SRdataDir <- "11_SpeciesRichnessProjections/"
AbdataDir <- "12_AbundanceProjections/"
RCARdataDir <- "13_RCARProjections/"

outDir <- "Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)


MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

#run my functions

source("00a_Functions.R")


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

################################################
####    	YIELD GAP - SPECIES RICHNESS    	####
################################################


data.ls <- c("MaizeSR", "SoySR", "WheatSR", "RiceSR", 
             "MaizeAb", "SoyAb", "WheatAb", "RiceAb",
             "MaizeRCAR", "SoyRCAR", "WheatRCAR", "RiceRCAR")

NoChangeCol <- c("SR_noChange_maize", "SR_noChange_soybean", "SR_noChange_wheat", "SR_noChange_rice",
                 "Ab_noChange_maize", "Ab_noChange_soybean", "Ab_noChange_wheat", "Ab_noChange_rice",
                 "RCAR_noChange_maize", "RCAR_noChange_soybean", "RCAR_noChange_wheat", "RCAR_noChange_rice")

GapClosingCol <- c("SR_gapClosing_maize", "SR_gapClosing_soybean", "SR_gapClosing_wheat", "SR_gapClosing_rice",
                 "Ab_gapClosing_maize", "Ab_gapClosing_soybean", "Ab_gapClosing_wheat", "Ab_gapClosing_rice",
                 "RCAR_gapClosing_maize", "RCAR_gapClosing_soybean", "RCAR_gapClosing_wheat", "RCAR_gapClosing_rice")

OutputCol <- c("MaizeSRGapdiff", 
                 "SoySRGapdiff",  
                 "WheatSRGapdiff",  
                 "RiceSRGapdiff",
                 "MaizeAbGapdiff", 
                 "SoyAbGapdiff",  
                 "WheatAbGapdiff",  
                 "RiceAbGapdiff",
                 "MaizeRCARGapdiff", 
                 "SoyRCARGapdiff",  
                 "WheatRCARGapdiff",  
                 "RiceRCARGapdiff") 

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  dat[,OutputCol[i]] <- 100*(dat[,GapClosingCol[i]] - dat[,NoChangeCol[i]])/dat[,NoChangeCol[i]]
  assign(data.ls[i], dat)
  print(i)
}

output.ls <- paste0(data.ls, "_mapping")

Gap.combined.values <- c()

for(i in 1:length(data.ls)){
  dat <- get(data.ls[i])
  Gap.combined.values <- c(Gap.combined.values, dat[,OutputCol[i]])
  #print(head(dat))
  r<-rasterFromXYZ(xyz = data.frame(x = dat$x, y = dat$y, z = dat[,OutputCol[i]]), 
                   crs = MyCRS)
  r.reproj <- projectRaster(r, crs = "+proj=longlat +datum=WGS84 +no_defs")
  assign(output.ls[i], as.data.frame(r.reproj, na.rm = TRUE, xy = TRUE))
  print(i)
}

world_map <- map_data("world")

####  Species richness  ####

MaizeSRGap_p <- ggplot(MaizeSR_mapping[!is.na(MaizeSR_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "a") +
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
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

SoySRGap_p <- ggplot(SoySR_mapping[!is.na(SoySR_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "b") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.position="bottom",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

WheatSRGap_p <- ggplot(WheatSR_mapping[!is.na(WheatSR_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "c") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.position="bottom",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))


RiceSRGap_p <- ggplot(RiceSR_mapping[!is.na(RiceSR_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "d") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.position="bottom",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

MySRGapPlot <- MaizeSRGap_p + SoySRGap_p + WheatSRGap_p + RiceSRGap_p & theme(legend.position = "bottom")

MySRGapPlot + plot_layout(guides = "collect")

ggsave2(filename = paste0(outDir, "FigureS29_SRGapPerCrop.tiff"),
        width = 20,
        height = 12,
        units = "cm")



####  Total Abundance

MaizeAbGap_p <- ggplot(MaizeAb_mapping[!is.na(MaizeAb_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "a") +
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
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

SoyAbGap_p <- ggplot(SoyAb_mapping[!is.na(SoyAb_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "b") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.position="bottom",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

WheatAbGap_p <- ggplot(WheatAb_mapping[!is.na(WheatAb_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "c") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.position="bottom",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))


RiceAbGap_p <- ggplot(RiceAb_mapping[!is.na(RiceAb_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "d") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.position="bottom",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))


MyAbGapPlot <- MaizeAbGap_p + SoyAbGap_p + WheatAbGap_p + RiceAbGap_p & theme(legend.position = "bottom")

MyAbGapPlot + plot_layout(guides = "collect")

ggsave2(filename = paste0(outDir, "FigureS30_AbGapPerCrop.tiff"),
        width = 20,
        height = 12,
        units = "cm")



####  RCAR  ####

MaizeRCARGap_p <- ggplot(MaizeRCAR_mapping[!is.na(MaizeRCAR_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "a") +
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
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

SoyRCARGap_p <- ggplot(SoyRCAR_mapping[!is.na(SoyRCAR_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "b") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.position="bottom",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

WheatRCARGap_p <- ggplot(WheatRCAR_mapping[!is.na(WheatRCAR_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "c") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.position="bottom",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))


RiceRCARGap_p <- ggplot(RiceRCAR_mapping[!is.na(RiceRCAR_mapping$z),]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z*(-1)), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("firebrick4", "firebrick2", "#CA9E67FF", "lightgoldenrod1", "lightgrey", "palegreen", "#1BB6AFFF", "#088BBEFF", "#172869FF"), 
                      breaks = c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -50, -40, -30, -20, -10, -5, 0, 5, 10, 20, 30, 40, 50, max(abs(range(Gap.combined.values, na.rm = TRUE)))), 
                      limits=c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, max(abs(range(Gap.combined.values, na.rm = TRUE)))),
                      labels = c("", "-50%", "", "-30%", "", "-10%", "", "0%", "", "10%", "", "30%", "", "50%", ""), 
                      values = rescale(c(max(abs(range(Gap.combined.values, na.rm = TRUE)))*-1, -30, -20, -10, 0, 10, 20, 30, max(abs(range(Gap.combined.values, na.rm = TRUE)))), to = c(0,1))
  ) +
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "d") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        rect = element_blank(),
        plot.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        legend.position="bottom",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.2,"cm"),
        legend.key.width = unit(1.2,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))


MyRCARGapPlot <- MaizeRCARGap_p + SoyRCARGap_p + WheatRCARGap_p + RiceRCARGap_p & theme(legend.position = "bottom")

MyRCARGapPlot + plot_layout(guides = "collect")

ggsave2(filename = paste0(outDir, "FigureS31_RCARGapPerCrop.tiff"),
        width = 20,
        height = 12,
        units = "cm")




