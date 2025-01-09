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
                     extra.cols = c("Taxon", "Biome", "Ecoregion", "UN_region", "UN_subregion", "Predominant_land_use",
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
#the merging operation has to avoid duplicating the Species_richness column in particular but also other columns with identical names
#the method below is more reliable than merging the two datasets based on all the common columns because the Species_richness values are not necessarily identical. 
#This is because RCAR values are calculated only for species with abundances which might not be available for all the species at a particular site. 
#There might also be other reasons for these differences due to RCAR calculation aspects that I am not aware of. 
sites_BdYieldRCAR<-merge(sites_BdYield, RCARpredicts[,!(colnames(RCARpredicts) %in% c("Source_ID", "Biome", "LandUse", "SSB", "SS", "Longitude", "Latitude", "Species_richness"))], by = "SSBS", all.x=TRUE) 

#reclassify the biomes
sites_BdYieldRCAR$biome2groups <- ifelse(abs(sites_BdYieldRCAR$Latitude) <= 23.5,
                                        "tropical",
                                        "non-tropical")

sites_BdYieldRCAR$biome2groups <- as.factor(sites_BdYieldRCAR$biome2groups)

#save the new dataset
write.csv(sites_BdYieldRCAR, paste0(outDir, "sites_BdYield.csv"))


##########################################################
#### Data summary  ################### 
##########################################################
#Calculate how many species are included in the analysis data
#redo the land use selection on the full predicts data
predicts_selection <- predicts[(predicts$Predominant_land_use == "Cropland" | predicts$Predominant_land_use == "Primary vegetation"), ]
#remove data lines without geographical coordinates and land use
predicts_selection <- predicts_selection[!is.na(predicts_selection$Longitude) & !is.na(predicts_selection$Latitude) & !is.na(predicts_selection$Predominant_land_use),]
dim(predicts_selection)
# [1] 1318867      67
table(predicts_selection$Effort_corrected_measurement == predicts_selection$Measurement)[1]/nrow(predicts_selection)
# FALSE 
# 0.01067204 
#approximately 1% of records were effort corrected

#create species names by pasting genus and species names
predicts_selection$Species_full <- paste(predicts_selection$Genus, predicts_selection$Species)
#identify how many unique species are included in the data
print(length(unique(predicts_selection$Species_full)))
#18853
#number of studies and sites
print(length(unique(predicts_selection$SS)))
#489
print(length(unique(predicts_selection$SSBS)))
#10 094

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

#Find out measurements of abundance
predictsAb <- predicts_selection[predicts_selection$Diversity_metric_type == "Abundance",]

predictsAb_grouped <- predictsAb %>% 
  summarise(AbMetric = Diversity_metric_unit[1], Kingdom = Kingdom[1], .by = SSBS)

#number of sites with abundance information
(nrow(predictsAb_grouped)/length(unique(predicts_selection$SSBS)))*100


#84.98118


AbMetricSummary <- sort(table(predictsAb_grouped$AbMetric)/nrow(predictsAb_grouped), decreasing = TRUE)

# individuals                   percentage effort-corrected individuals      individuals/unit effort              number of plots 
# 0.7969223595                 0.0716950338                 0.0345068781                 0.0198181394                 0.0160876661 
# proportion of plots               individuals/km                     signs/km               individuals/m2             number of groups 
# 0.0135229657                 0.0088598741                 0.0081604104                 0.0050128235                 0.0048962462 
# individuals/ha       groups/colonies per km          percentage of sites              individuals/km2              number of pairs 
# 0.0045465143                 0.0036138960                 0.0032641641                 0.0022149685                 0.0020983912 
# effort-corrected signs                stems/hectare                        signs               times observed            g dry weight/site 
# 0.0015155048                 0.0006994637                 0.0005828865                 0.0005828865                 0.0004663092 
# g/m2             individuals/plot                     signs/m2                species cover                           m3 
# 0.0002331546                 0.0002331546                 0.0002331546                 0.0002331546                 0.0000000000 
# mean number of plots            number of species             presence/absence                      species 
# 0.0000000000                 0.0000000000                 0.0000000000                 0.0000000000 


IndividualsPerSum <- sum(AbMetricSummary["individuals"], 
                         AbMetricSummary["effort-corrected individuals"], 
                         AbMetricSummary["individuals/unit effort"], 
                         AbMetricSummary["individuals/km"], 
                         AbMetricSummary["individuals/m2"], 
                         AbMetricSummary["individuals/ha"], 
                         AbMetricSummary["individuals/km2"], 
                         AbMetricSummary["individuals/plot"]) * 100
IndividualsPerSum
#87.21147

CoveragePerSum <- sum(AbMetricSummary["percentage"], 
                      AbMetricSummary["stems/hectare"], 
                      AbMetricSummary["species cover"]) * 100

CoveragePerSum
#7.262765

PlotCoveragePerSum <- sum(AbMetricSummary["number of plots"], 
                      AbMetricSummary["proportion of plots"], 
                      AbMetricSummary["percentage of sites"]) * 100

PlotCoveragePerSum
#3.28748

SignsPerSum <- sum(AbMetricSummary["signs/km"], 
                          AbMetricSummary["effort-corrected signs"], 
                          AbMetricSummary["signs"],
                   AbMetricSummary["signs/m2"] ) * 100

SignsPerSum
#1.049196

MassPerSum <- sum(AbMetricSummary["g dry weight/site"], 
                   AbMetricSummary["g/m2"]) * 100

MassPerSum
# 0.06994637

GroupsPerSum <- sum(AbMetricSummary["number of groups"], 
                   AbMetricSummary["number of pairs"], 
                   AbMetricSummary["groups/colonies per km"]) * 100

GroupsPerSum
#1.060853

t.end <- Sys.time()
print(round(t.end - t.start, 0))

sink()
