##########################################################
####Organise   PREDICTS data for analysis  ################### 
##########################################################

#This script prepares the original PREDICTS database for analysis and then
#selects cropland and primary vegetation sites for analysis.

dataDir <- "0_data/"
outDir <- "1_PreparePREDICTS/"

if(!dir.exists(outDir)) dir.create(outDir)

sink(paste0(outDir, "log.txt"))

t.start <- Sys.time()
print(t.start)

#load packages
library(plyr)
library(dplyr)
library(predictsFunctions)
library(ggplot2)

#Create path to the local copy of predicts
predicts.path <- paste0(dataDir,"PREDICTS.rds")

#Read the PREDICTS data
predicts<-readRDS("data/PREDICTS.rds")

# Correct effort-sensitive abundance measures (assumes linear relationship between effort and recorded abundance)
predicts <- CorrectSamplingEffort(diversity = predicts)

# Merge sites that have the same coordinates (e.g. multiple traps on a single transect)
predicts <- MergeSites(diversity = predicts)

# Calculate site metrics of diversity
sites <- SiteMetrics(diversity = predicts,
                     extra.cols = c("Taxon", "Biome", "Ecoregion", "Predominant_land_use",
                                    "SSB","SSBS", "Sample_midpoint"))

# First, we will rearrange the land-use classification
sites$LandUse <- paste(sites$Predominant_land_use)
# Drop classification where land use could not be identified
sites$LandUse[(sites$LandUse=="Cannot decide")] <- NA
# Now make the variable a factor, and set the reference level to primary vegetation
sites$LandUse <- factor(sites$LandUse)
sites$LandUse <- relevel(sites$LandUse,ref="Primary vegetation")

#Eliminate sites that don't have information on geographical coordinates and LandUse
sites<-sites[!is.na(sites$Longitude) & !is.na(sites$Latitude) & !is.na(sites$LandUse),]

#Select cropland and primary vegetation sites
sites_BdYield<-sites[(sites$LandUse == "Cropland" | sites$LandUse == "Primary vegetation"), ] 
sites_BdYield <- droplevels(sites_BdYield)

#add the relative community average red size 
RCARpredicts<-readRDS(paste0(dataDir, "PREDICTS_Sites_Mean_RangeSizes.rds"))
sites_BdYieldRCAR<-merge(sites_BdYield, RCARpredicts[,!(colnames(RCARpredicts) %in% c("Source_ID", "Biome", "LandUse", "SSB", "SS", "Longitude", "Latitude", "Species_richness"))], by = "SSBS", all.x=TRUE)

#reclassify the biomes
sites_BdYieldRCAR$biome2groups <- ifelse(abs(sites_BdYieldRCAR$Latitude) <= 23.5,
                                        "tropical",
                                        "non-tropical")

sites_BdYieldRCAR$biome2groups <- as.factor(sites_BdYieldRCAR$biome2groups)

#save the new dataset
write.csv(sites_BdYieldRCAR, paste0(outDir, "sites_BdYield.csv"))

##########################################################
#### Map of PREDICTS sites  ################### 
##########################################################
#sites_BdYieldRCAR<- read.csv(paste0(outDir, "sites_BdYield.csv"))

# plot the raster in ggplot
world_map <- map_data("world")


# map of sites
p1 <-ggplot() +
  geom_polygon(data = world_map, aes(x = long, y = lat, group = group), colour = "lightgrey", fill = "white",  size = 0.1) + 
  geom_point(data = sites_BdYieldRCAR, aes(x = Longitude, y = Latitude, colour = biome2groups, fill = biome2groups), shape = 21) +
  scale_color_manual(name = "biome2groups", values = c("non-tropical" = "#80cdc1","tropical" = "#dfc27d"))+
  scale_fill_manual(name = "biome2groups", values = c("non-tropical" = "#80cdc1","tropical" = "#dfc27d"))+
  theme(axis.title = element_blank(), 
        plot.background = element_blank(), 
        panel.background = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank()) +
#  ggtitle("S1")+
  coord_cartesian(ylim = c(-50, 90))+ 
  guides(fill=guide_legend(title="Biomes"), color=guide_legend(title="Biomes"))


# save plot
ggsave(filename = paste0(outDir, "/PREDICTS_points_map.pdf"), height = 4, width = 8)



##########################################################
#### Data summary  ################### 
##########################################################
#Calculate how many species are included in the analysis data
#redo the land use selection on the full predicts data
predicts_selection <- predicts[(predicts$Predominant_land_use == "Cropland" | predicts$Predominant_land_use == "Primary vegetation"), ]
#remove data lines without geographical coordinates and land use
predicts_selection <- predicts_selection[!is.na(predicts_selection$Longitude) & !is.na(predicts_selection$Latitude) & !is.na(predicts_selection$Predominant_land_use),]
#create species names by pasting genus and species names
predicts_selection$Species_full <- paste(predicts_selection$Genus, predicts_selection$Species)
#identify how many unique species are included in the data
print(length(unique(predicts_selection$Species_full)))
#18853
#number of studies and sites
print(length(unique(predicts_selection$SS)))
#489
print(length(unique(predicts_selection$SSBS)))
#10094

#identify how many species in different taxonomic groups are included in the data
predicts_selection_grouped <- ddply(.data = predicts_selection,
                                    .(Species_full),
                                    summarise,
                                    Phylum = Phylum[1], 
                                    Kingdom = Kingdom[1])
  
sort(table(predicts_selection_grouped$Phylum))
# # 
# Platyhelminthes     Onychophora       Mycetozoa   Glomeromycota        Annelida 
# 0               0               2               3               4              12 
# Mollusca        Nematoda   Basidiomycota      Ascomycota       Bryophyta        Chordata 
# 27              84             324             566             602            3994 
# Arthropoda    Tracheophyta 
# 6568            6667

table(predicts_selection_grouped$Kingdom)
# Animalia    Fungi  Plantae Protozoa 
# 10687      894     7269        3 

t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()
