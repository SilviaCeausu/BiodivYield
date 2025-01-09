##########################################
####      SUPPLIMENTRY FIGURES        #### 
##########################################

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

source("00a_Functions.R")

dataDir <- "10_ProjectionsDataframes/"

outDir <- "Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)

MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"




#upload projections data
#projection data frames
MaizeProjDF <- readRDS(paste0(dataDir, "maize_ProjDF.rds"))
SoyProjDF <- readRDS(paste0(dataDir, "soybean_ProjDF.rds"))
WheatProjDF <- readRDS(paste0(dataDir, "wheat_ProjDF.rds"))
RiceProjDF <- readRDS(paste0(dataDir, "rice_ProjDF.rds"))

###############################
####                       ####
####  Cultivated hectares  ####
####                       ####
###############################

MaizeHa <- rasterFromXYZ(xyz = data.frame(x = MaizeProjDF$x, y = MaizeProjDF$y, z = MaizeProjDF$maize_HarvestedAreaHectares), 
                         crs = MyCRS)
#change the gcs for plotting
MaizeHa <- projectRaster(MaizeHa, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
MaizeHaDF <- as.data.frame(MaizeHa, na.rm = TRUE, xy = TRUE)

world_map <- map_data("world")

MaizeHa_p <- ggplot(MaizeHaDF[MaizeHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  #scale_colour_gradient(low = "steelblue", high = "yellow") + 
  scale_colour_stepsn(colours = c("#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(MaizeHaDF$z[MaizeHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, 1000), labels = c("", "1", "5", "10", "20", "50", "100", "200", "500", "1000"), values = rescale(c(min(MaizeHaDF$z[MaizeHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, max(MaizeHaDF$z)), to = c(0,1))) + 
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
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Soy ####

SoyHa <- rasterFromXYZ(xyz = data.frame(x = SoyProjDF$x, y = SoyProjDF$y, z = SoyProjDF$soybean_HarvestedAreaHectares), 
                       crs = MyCRS)

#change the gcs for plotting
SoyHa <- projectRaster(SoyHa, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
SoyHaDF <- as.data.frame(SoyHa, na.rm = TRUE, xy = TRUE)

SoyHa_p <- ggplot(SoyHaDF[SoyHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(SoyHaDF$z[SoyHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, 1000), labels = c("", "1", "5", "10", "20", "50", "100", "200", "500", "1000"), values = rescale(c(min(SoyHaDF$z[SoyHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, max(SoyHaDF$z)), to = c(0,1))) + 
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
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Wheat ####

WheatHa <- rasterFromXYZ(xyz = data.frame(x = WheatProjDF$x, y = WheatProjDF$y, z = WheatProjDF$wheat_HarvestedAreaHectares), 
                         crs = MyCRS)

#change the gcs for plotting
WheatHa <- projectRaster(WheatHa, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
WheatHaDF <- as.data.frame(WheatHa, na.rm = TRUE, xy = TRUE)

WheatHa_p <- ggplot(WheatHaDF[WheatHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(WheatHaDF$z[WheatHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, 1000), labels = c("", "1", "5", "10", "20", "50", "100", "200", "500", "1000"), values = rescale(c(min(WheatHaDF$z[WheatHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, max(WheatHaDF$z)), to = c(0,1))) + 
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
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Rice ####

RiceHa <- rasterFromXYZ(xyz = data.frame(x = RiceProjDF$x, y = RiceProjDF$y, z = RiceProjDF$rice_HarvestedAreaHectares), 
                        crs = MyCRS)

#change the gcs for plotting
RiceHa <- projectRaster(RiceHa, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
RiceHaDF <- as.data.frame(RiceHa, na.rm = TRUE, xy = TRUE)

RiceHa_p <- ggplot(RiceHaDF[RiceHaDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(min(RiceHaDF$z[RiceHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, 1000), labels = c("", "1", "5", "10", "20", "50", "100", "200", "500", "1000"), values = rescale(c(min(RiceHaDF$z[RiceHaDF$z != 0]), 1, 5, 10, 20, 50, 100, 200, 500, max(RiceHaDF$z)), to = c(0,1))) + 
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
        #legend.position = "none",
        legend.title = element_blank(),
        plot.margin = margin(0, 0, 0, 0),
        legend.key.height = unit(0.5,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

MaizeHa_p + SoyHa_p + WheatHa_p + RiceHa_p

ggsave2(filename = paste0(outDir, "FigureS27_CultivatedHaAllCRops.tiff"), 
        width = 25,
        height = 15,
        units = "cm")

######################
####              ####
####  Yield gaps  ####
####              ####
######################

MaizeGap <- rasterFromXYZ(xyz = data.frame(x = MaizeProjDF$x, y = MaizeProjDF$y, z = MaizeProjDF$maize_yieldgap), 
                          crs = MyCRS)
#change the gcs for plotting
MaizeGap <- projectRaster(MaizeGap, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
MaizeGapDF <- as.data.frame(MaizeGap, na.rm = TRUE, xy = TRUE)

MaizeGap_p <- ggplot(MaizeGapDF[MaizeGapDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(1, 3, 5, 7, 9, 11), labels = c("1", "3", "5", "7", "9", "11"), values = rescale(c(min(MaizeGapDF$z), max(MaizeGapDF$z)), to = c(0,1))) + 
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
        legend.key.height = unit(0.3,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Soy ####

SoyGap <- rasterFromXYZ(xyz = data.frame(x = SoyProjDF$x, y = SoyProjDF$y, z = SoyProjDF$soybean_yieldgap), 
                        crs = MyCRS)
#change the gcs for plotting
SoyGap <- projectRaster(SoyGap, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
SoyGapDF <- as.data.frame(SoyGap, na.rm = TRUE, xy = TRUE)

SoyGap_p <- ggplot(SoyGapDF[SoyGapDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(0.5, 1, 1.5, 2), labels = c("0.5", "1", "1.5", "2"), values = rescale(c(min(SoyGapDF$z), max(SoyGapDF$z)), to = c(0,1))) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "B") +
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
        legend.key.height = unit(0.3,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Wheat ####

WheatGap <- rasterFromXYZ(xyz = data.frame(x = WheatProjDF$x, y = WheatProjDF$y, z = WheatProjDF$wheat_yieldgap), 
                          crs = MyCRS)
#change the gcs for plotting
WheatGap <- projectRaster(WheatGap, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
WheatGapDF <- as.data.frame(WheatGap, na.rm = TRUE, xy = TRUE)

WheatGap_p <- ggplot(WheatGapDF[WheatGapDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(1, 2, 3, 4, 5, 6, 7), labels = c("1", "2", "3", "4", "5", "6", "7"), values = rescale(c(min(WheatGapDF$z), max(WheatGapDF$z)), to = c(0,1))) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "C") +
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
        legend.key.height = unit(0.3,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

####  Rice ####

RiceGap <- rasterFromXYZ(xyz = data.frame(x = RiceProjDF$x, y = RiceProjDF$y, z = RiceProjDF$rice_yieldgap), 
                         crs = MyCRS)
#change the gcs for plotting
RiceGap <- projectRaster(RiceGap, crs = "+proj=longlat +datum=WGS84 +no_defs")

# convert raster to data frame again
RiceGapDF <- as.data.frame(RiceGap, na.rm = TRUE, xy = TRUE)

RiceGap_p <- ggplot(RiceGapDF[RiceGapDF$z != 0,]) + 
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) +  # this line creates your world map
  geom_tile(aes(x = x, y = y, colour = z), na.rm = TRUE) + # this line uses your dataframe of the raster data
  scale_colour_stepsn(colours = c("#ffffbf", "#c7eae5", "#80cdc1", "#35978f", "#01665e"), breaks = c(1, 2, 3, 4, 5, 6, 7), labels = c("1", "2", "3", "4", "5", "6", "7"), values = rescale(c(min(RiceGapDF$z), max(RiceGapDF$z)), to = c(0,1))) + 
  xlab("") +
  ylab("") +
  labs(fill = "", tag = "D") +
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
        legend.key.height = unit(0.3,"cm"),
        legend.text = element_text(size = 7)) +
  coord_cartesian(ylim = c(-50, 90))

MaizeGap_p + SoyGap_p + WheatGap_p + RiceGap_p

ggsave2(filename = paste0(outDir, "FigureS28_YieldGapAllCrops.tiff"), 
        width = 25,
        height = 15,
        units = "cm")




