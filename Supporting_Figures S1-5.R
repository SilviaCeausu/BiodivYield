############################################################
############################################################
#                                                          #
####  Map of PREDICTS sites for Earthstat and MapSPAM   ####
#                 Figure S1-S5                             #
############################################################
############################################################

dataDir <- "7_SpeciesRichnessModelOutputs/"

outDir <- "Supporting_figures/"

if(!dir.exists(outDir)) dir.create(outDir)

library(ggplot2)

#Data download
MaizeEstimatesSR <- readRDS(paste0(dataDir, "MaizeEstimates_SR.rds"))
SoyEstimatesSR <- readRDS(paste0(dataDir, "SoyEstimates_SR.rds"))
WheatEstimatesSR <- readRDS(paste0(dataDir, "WheatEstimates_SR.rds"))
RiceEstimatesSR <- readRDS(paste0(dataDir, "RiceEstimates_SR.rds"))

# plot the raster in ggplot
world_map <- map_data("world")

#### MAIZE ####


# maps of sites
p1 <-ggplot() +
    geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  linewidth = 0.1) + 
    geom_point(data = MaizeEstimatesSR[[2]][["EarthstatBoku"]], mapping = aes(x = Longitude_WGS84, y = Latitude_WGS84, colour = biome2groups, fill = biome2groups), shape = 21) +
    scale_color_manual(name = "biome2groups", values = c("non-tropical" = "blue","tropical" = "red"))+
    scale_fill_manual(name = "biome2groups", values = c("non-tropical" = "blue","tropical" = "red"))+
    theme(axis.title = element_blank(), 
          plot.background = element_blank(), 
          panel.background = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank()) +
    coord_cartesian(ylim = c(-50, 90))+ 
    guides(fill=guide_legend(title="Biomes"), color=guide_legend(title="Biomes"))
  # save plot
  ggsave(filename = paste0(outDir, "/FigureS1_PREDICTS_Earthstat_points_map_maize.pdf"), height = 4, width = 8)


####  SOY ####


# maps of sites
p1 <-ggplot() +
    geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  linewidth = 0.1) + 
    geom_point(data = SoyEstimatesSR[[2]][["EarthstatBoku"]], mapping = aes(x = Longitude_WGS84, y = Latitude_WGS84, colour = biome2groups, fill = biome2groups), shape = 21) +
    scale_color_manual(name = "biome2groups", values = c("non-tropical" = "blue","tropical" = "red"))+
    scale_fill_manual(name = "biome2groups", values = c("non-tropical" = "blue","tropical" = "red"))+
    theme(axis.title = element_blank(), 
          plot.background = element_blank(), 
          panel.background = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank()) +
    coord_cartesian(ylim = c(-50, 90))+ 
    guides(fill=guide_legend(title="Biomes"), color=guide_legend(title="Biomes"))
  # save plot
  ggsave(filename = paste0(outDir, "/FigureS2_PREDICTS_Earthstat_points_map_soybean.pdf"), height = 4, width = 8)


####  WHEAT ####

# maps of sites
p1 <-ggplot() +
    geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  linewidth = 0.1) + 
    geom_point(data = WheatEstimatesSR[[2]][["EarthstatBoku"]], mapping = aes(x = Longitude_WGS84, y = Latitude_WGS84, colour = biome2groups, fill = biome2groups), shape = 21) +
    scale_color_manual(name = "biome2groups", values = c("non-tropical" = "blue","tropical" = "red"))+
    scale_fill_manual(name = "biome2groups", values = c("non-tropical" = "blue","tropical" = "red"))+
    theme(axis.title = element_blank(), 
          plot.background = element_blank(), 
          panel.background = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank()) +
    coord_cartesian(ylim = c(-50, 90))+ 
    guides(fill=guide_legend(title="Biomes"), color=guide_legend(title="Biomes"))
  # save plot
  ggsave(filename = paste0(outDir, "/FigureS3_PREDICTS_Earthstat_points_map_wheat.pdf"), height = 4, width = 8)



####  RICE  ####

# maps of sites
p1 <-ggplot() +
    geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  linewidth = 0.1) + 
    geom_point(data = RiceEstimatesSR[[2]][["EarthstatBoku"]], mapping = aes(x = Longitude_WGS84, y = Latitude_WGS84, colour = biome2groups, fill = biome2groups), shape = 21) +
    scale_color_manual(name = "biome2groups", values = c("non-tropical" = "blue","tropical" = "red"))+
    scale_fill_manual(name = "biome2groups", values = c("non-tropical" = "blue","tropical" = "red"))+
    theme(axis.title = element_blank(), 
          plot.background = element_blank(), 
          panel.background = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank()) +
    coord_cartesian(ylim = c(-50, 90))+ 
    guides(fill=guide_legend(title="Biomes"), color=guide_legend(title="Biomes"))
  # save plot
  ggsave(filename = paste0(outDir, "/FigureS4_PREDICTS_Earthstat_points_map_rice.pdf"), height = 4, width = 8)

