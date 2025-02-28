############################################################
#                                                          #
####                Main text figure                    ####
#                                                          #
############################################################
#This script creates the figures 1a and b, 3, 4 and 5. 

SRdataDir <- "../results/6_SpeciesRichnessModelOutputs/"
AbdataDir <- "../results/7_AbundanceModelOutputs/"
RCARdataDir <- "../results/8_RCARModelOutputs/"

outDir <- "../results/MainTextFigures/"

if(!dir.exists(outDir)) dir.create(outDir)

MyCRS <- "+proj=cea +lon_0=0 +lat_ts=30 +x_0=0 +y_0=0 +datum=WGS84 +ellps=WGS84 +units=m +no_defs"

#Packages
library(unikn)
library(tidyr)
library(ggplot2)
library(patchwork)
library(maps)
library(cowplot)
library(gplots)
library(plyr)
library(ggpubr)

#upload data
NonCropSRmodel <- readRDS("5_Non-cropModelOutputs/LandscapeCategM_SR.rds")
PredictsData <- read.csv("4_ModelDataframes/NonCropModelDF.csv")
nonCropData <- merge(NonCropSRmodel[["data"]], PredictsData, by = "SSBS", all = FALSE)
nonCropData$LandscapeType <- ifelse(nonCropData$PrimVegAgrCateg == "PV_nat_landscape" | nonCropData$PrimVegAgrCateg == "Cropland_nat_landscape", 
                                    "Natural_landscape", 
                                    "Human_modified_landscape")

MaizeModelDF_EarthstatBoku_SR <- read.csv(paste0(SRdataDir, "MaizeModelDF_EarthstatBoku_SR.csv"))
SoyModelDF_EarthstatBoku_SR <- read.csv(paste0(SRdataDir, "SoyModelDF_EarthstatBoku_SR.csv"))
WheatModelDF_EarthstatBoku_SR <- read.csv(paste0(SRdataDir, "WheatModelDF_EarthstatBoku_SR.csv"))
RiceModelDF_EarthstatBoku_SR <- read.csv(paste0(SRdataDir, "RiceModelDF_EarthstatBoku_SR.csv"))

#Map figure of location of sites and studies - Figure 1a and b
allData <- merge(MaizeModelDF_EarthstatBoku_SR, SoyModelDF_EarthstatBoku_SR, by = c("SSBS"), all = TRUE, suffixes = c("_mz", "_sy")) |>
  merge(WheatModelDF_EarthstatBoku_SR, by = c("SSBS"), all = TRUE, suffixes = c("", "_wh")) |>
  merge(RiceModelDF_EarthstatBoku_SR, by = c("SSBS"), all = TRUE, suffixes = c("", "_rc"))

for(i in 1:nrow(allData)){
  if(is.na(allData$Latitude_WGS84[i])){
    allData$Latitude_WGS84[i] <- allData[i,grep("Latitude_WGS84", colnames(allData))][which(!is.na(allData[i,grep("Latitude_WGS84", colnames(allData))]))][1,1]
    allData$Longitude_WGS84[i] <- allData[i,grep("Longitude_WGS84", colnames(allData))][which(!is.na(allData[i,grep("Longitude_WGS84", colnames(allData))]))][1,1]
    allData$biome2groups[i] <- allData[i,grep("biome2groups", colnames(allData))][which(!is.na(allData[i,grep("biome2groups", colnames(allData))]))][1,1]
  }
}

#transform all NAs into 0s to faciliate calculations
allData$maize_HarvestedAreaHectares[is.na(allData$maize_HarvestedAreaHectares)] <- 0
allData$soybean_HarvestedAreaHectares[is.na(allData$soybean_HarvestedAreaHectares)] <- 0
allData$wheat_HarvestedAreaHectares[is.na(allData$wheat_HarvestedAreaHectares)] <- 0
allData$rice_HarvestedAreaHectares[is.na(allData$rice_HarvestedAreaHectares)] <- 0

allData$maize_YieldPerHectare[is.na(allData$maize_YieldPerHectare)] <- 0
allData$soybean_YieldPerHectare[is.na(allData$soybean_YieldPerHectare)] <- 0
allData$wheat_YieldPerHectare[is.na(allData$wheat_YieldPerHectare)] <- 0
allData$rice_YieldPerHectare[is.na(allData$rice_YieldPerHectare)] <- 0

#calculate an aggragated, relative yield size to determine the size of the symbols on the map
allData$myCropsArea <- allData$maize_HarvestedAreaHectares + 
                      allData$soybean_HarvestedAreaHectares + 
                      allData$wheat_HarvestedAreaHectares + 
                      allData$rice_HarvestedAreaHectares
allData$myCropsAggYield <- ((allData$maize_YieldPerHectare/max(allData$maize_YieldPerHectare, na.rm = TRUE))*(allData$maize_HarvestedAreaHectares/allData$myCropsArea)) + 
  ((allData$soybean_YieldPerHectare/max(allData$soybean_YieldPerHectare, na.rm = TRUE))*(allData$soybean_HarvestedAreaHectares/allData$myCropsArea)) + 
  ((allData$wheat_YieldPerHectare/max(allData$wheat_YieldPerHectare, na.rm = TRUE))*(allData$wheat_HarvestedAreaHectares/allData$myCropsArea)) + 
  ((allData$rice_YieldPerHectare/max(allData$rice_YieldPerHectare, na.rm = TRUE))*(allData$rice_HarvestedAreaHectares/allData$myCropsArea))

#create "NoSites" column for all the yield data
allDataPlotting <- ddply(allData, .(Longitude_WGS84, Latitude_WGS84, biome2groups, myCropsAggYield), nrow)
colnames(allDataPlotting)[5] <- "NoSites"

#create "NoSites" column for all the data included in the land conversion analysis
nonCropDataPlotting <- ddply(nonCropData, .(Longitude_WGS84, Latitude_WGS84, LandscapeType, LandUse), nrow)
colnames(nonCropDataPlotting)[5] <- "NoSites"



# plot the raster in ggplot
world_map <- map_data("world")

#save the transparency legend to add it to the combined map afterwards
p_for_legend <-ggplot() +
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "lightgrey",  size = 0.1) +
  geom_point(data = nonCropDataPlotting, aes(x = Longitude_WGS84, y = Latitude_WGS84, alpha = NoSites), size = 2) +
  scale_alpha_binned(name = "Number of sites", 
                     #values = c("1" = 0.6, "2"  = 0.7, "3" = 0.8, "4" = 0.9, "9" = 1, "10" = 1, "12" = 1, "20" = 1),
                     #values = c(0.6, 0.7, 0.8, 0.9, 1),
                     range = c(0.3, 1),
                     limits = c(0, 20), 
                     breaks = c(1, 2, 3, 4, 20),
                     labels = c("1", "2", "3", "4", ">5")) + 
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
        legend.title = element_text(size = 7),
        legend.margin = margin(t = 0, b = 0, unit='cm')) +
  guides(alpha=guide_legend(title="Number of sites"))

legend <- get_legend(p_for_legend)
as_ggplot(legend)

# map of sites from the land conversion analysis (Figure 1a)
p1 <-ggplot() +
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "lightgrey",  size = 0.1) +
  geom_point(data = nonCropDataPlotting, aes(x = Longitude_WGS84, y = Latitude_WGS84, shape = LandUse, color = LandscapeType, alpha = NoSites), size = 2) +
  #scale_size(range = c(1,4), guide = "none")+
  scale_color_manual(name = "LandscapeType", values = c("Human_modified_landscape" = "#976894", "Natural_landscape" = "#308344"), labels = c("Human modified landscape", "Natural landscape"))+
  scale_alpha_binned(name = "Number of sites", 
                     #values = c("1" = 0.6, "2"  = 0.7, "3" = 0.8, "4" = 0.9, "9" = 1, "10" = 1, "12" = 1, "20" = 1),
                     #values = c(0.6, 0.7, 0.8, 0.9, 1),
                     range = c(0.3, 1),
                     limits = c(0, 20), 
                     breaks = c(1, 2, 3, 4, 20),
                     labels = c("1", "2", "3", "4", ">5")) + 
  labs(fill = "", tag = "a") +
  theme(axis.title = element_blank(),
        plot.background = element_blank(),
        panel.background = element_blank(),
        plot.margin = margin(b = 0, unit='cm'),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        legend.key = element_blank(),
        legend.position = "bottom",
        legend.direction = "horizontal", 
        legend.box = "vertical",
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 7),
        legend.margin = margin(b = 0, unit = "cm")) +
  #  ggtitle("S1")+
  coord_cartesian(ylim = c(-50, 90)) +
  guides(shape=guide_legend(title="Land use type"), order = 2) + 
  guides(alpha="none") + 
  guides(color=guide_legend(title="Landscape type", override.aes = list(alpha = 1)), order = 1)

# map of sites from the yield analysis (Figure 1b)
p2 <-ggplot() +
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "lightgrey",  size = 0.1) + 
  geom_point(data = allDataPlotting, aes(x = Longitude_WGS84, y = Latitude_WGS84, color = biome2groups, size = myCropsAggYield, alpha = NoSites), shape = 19) +
  scale_size(range = c(0.3,2.5))+
  scale_color_manual(name = "biome2groups", values = c("non-tropical" = "#2C5985","tropical" = "#DB5920"), labels = c("Non-tropical sites", "Tropical sites"))+
  scale_fill_manual(name = "biome2groups", values = c("non-tropical" = "#2C5985","tropical" = "#DB5920"), labels = c("Non-tropical sites", "Tropical sites"))+
  scale_alpha_binned(name = "Number of sites", 
                     #values = c("1" = 0.6, "2"  = 0.7, "3" = 0.8, "4" = 0.9, "9" = 1, "10" = 1, "12" = 1, "20" = 1),
                     #values = c(0.6, 0.7, 0.8, 0.9, 1),
                     range = c(0.3, 1),
                     limits = c(0, 20), 
                     breaks = c(1, 2, 3, 4, 20),
                     labels = c("1", "2", "3", "4", ">5")) + 
  labs(fill = "", tag = "b") +
  theme(axis.title = element_blank(), 
        plot.background = element_blank(), 
        panel.background = element_blank(),
        plot.margin = margin(b = 0, unit='cm'),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        legend.key = element_blank(),
        #plot.margin = margin(1,1,1,1, "cm"),
        legend.position = "bottom",
        legend.direction = "horizontal", 
        legend.box = "vertical",
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 7),
        legend.margin = margin(b = 0, unit = "cm"))+
  coord_cartesian(ylim = c(-50, 90))+ 
  guides(fill=guide_legend(title="Geographic region"), color=guide_legend(title="Geographic region", override.aes = list(size = 2, alpha = 1), order = 1)) +
  guides(alpha="none") +
  guides(size=guide_legend(title="Yield size relative to maximum yield", order = 2))

MyPointPlot <- (p1 + p2)/as_ggplot(legend)# & theme(legend.position = "bottom", legend.direction = "horizontal", legend.box = "vertical")

layout <- "
  AABB
  #CC#
"

MyPointPlot

p1 + p2 + as_ggplot(legend)+ plot_layout(design = layout, heights = c(5,1))

#p1 + inset_element(p2, left = 0.6, bottom = 0, right = 1, top = 0.4, align_to = "full")

# save plot
ggsave(filename = paste0(outDir, "/Figure1a_b_PREDICTS_points_map.pdf"), height = 9, width = 18, units = "cm")


