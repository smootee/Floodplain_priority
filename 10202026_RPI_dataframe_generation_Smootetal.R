"
Written by Emily E. Smoot at Oregon State University (contact: smoote@oregonstate.edu)
First developed: 2026-10-20
Last Modified: 
Modification:
Modified by:
Description:
The goal of this script is to pull and prepare data into a single dataframe for 
analysis for the floodplain reconnenction prioratization project in municipal watershed in Oregon and Washington.  

This script was used for data preparation of the manuscript, Prioritizing Pacific Northwest Municipal Drinking Water Source Areas for Lateral Floodplain Reconnection
Data preparation is completed in multiple steps:
Step 1. Prepare variables for indexing
Step 2. Format data for normalization and indexing
Step 3. Save final dataframe for analysis

The analysis is completed in script: 10202026_RPI_analysis_Smootetal

List of data used in this script: 
gNATSGO geopackage - read at lines 61, 64
gNATSGO CONUS MUraster - read at line 91
lookup tables read at line 103 and script generated floodplain data - read at lines 112 and 113
National Landcover Dataset (NLCD) - read at line 128
USGS digital elevation model for study area - read at line 135
Slope raster generated from USGS digital elevation model using terra::slope() - read at line 136 Note: not generated on the fly due to long run time.
Estuarine and Marine Wetlands in Oregon and Washington from the NWI 2026 - read at line 143
NHDPlus catchment raster for the region 17 (Pacific Northwest) and region 18 (California) - read at lines 153-154
Municipal HUs shapefile for study area - read at line 178 
Continuous Wildfire Hazard Potetnial for CONUS from Dillion et al. 2023 - read at line 218
Weighted linear landslide susceptibility from Bellair et al. 2024 - read at line 223
Leeve density from Morrison et al. 2023 - read at line 231
Index of floodplain integrity from Morrison et al. 2023 - read at line 232
Annual average sediment for a 2011 vegetation coverage from Woznicki et al. 2020 - read at line 234
Potential wetlands on agricultural lands from Krohmer et al. 2024 - read at line 235
Potential wetland areas from Krohmer et al. 2024 - read at line 236

Update output saving locations at lines:
71, 76, 81, 166-167, 173-174, 214, 256

Note: This script takes ~5 hours to run in the backgound. Line numbers are not fixed. 
"

#### Libraries ####
library(tidyverse)
library(dplyr)
library(gpkg)
library(tidyterra)
library(terra)
library(geodata)
library(purrr)

#### Step 1 - Prepare data and variables  ####

#States for analysis
stts<-c("Washington","Oregon") 

##### Soil Attribute data pull #####
"The following pulls data matching the queried attributes for CONUS.
The mukey can then be used to match attributes to specific cells with a selected studied region when a masked version of muraster is available."

muaggatt<-gpkg_table("E:\\OSU\\US\\US\\gNATSGO_gpkg_02_13_2026\\gNATSGO_gpkg_02_13_2026\\gNATSGO_02_13_2026.gpkg", "muaggatt") #muaggatt includes mukey and flood frequency
muaggatt<-as.data.frame(muaggatt)

component<-gpkg_table("E:\\OSU\\US\\US\\gNATSGO_gpkg_02_13_2026\\gNATSGO_gpkg_02_13_2026\\gNATSGO_02_13_2026.gpkg", "component") #component includes geomdesc and taxsubord "Fluvents"
component<-as.data.frame(component)
cdf<-base::merge(muaggatt, component, by= "mukey")
#Saving cdf as a dataframe to upload onto the cluster. 
#write.csv(cdf, "E:\\OSU\\US\\US\\gNATSGO_gpkg_02_13_2026\\gNATSGO_gpkg_02_13_2026\\gnatsgo_componentdf.csv")
cdf<-cdf[c("mukey","muname", "taxsuborder", "flodfreqdcd", "geomdesc")] #pulling columns of interest
rm(muaggatt, component)

### Sangwan and Werwade 2015 method ###
FA<-cdf %>% #Full Area = FA
  filter(taxsuborder == "Fluvents" | flodfreqdcd == c("Occasional", "Rare", "Frequent", "Very frequent") 
         | muname == "Water" | str_detect(geomdesc, "flood|floodplain"))
write.csv(FA, paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\SangwanWerwade_", Sys.Date(),"_munHUC_FA.csv"))

#Potential Reconnection Area within the floodplain 
PFA<-cdf%>% #Potential Floodplain Area = PFA
  filter(flodfreqdcd == c("Occasional", "Rare", "Frequent"))
write.csv(PFA,paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\SangwanWerwade_", Sys.Date(), "_munHUC_PFA.csv"))

#waterways
wtrwy<-cdf %>% #Full Area = FA
  filter(flodfreqdcd == c("Very frequent")| muname == "Water")
write.csv(wtrwy,paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\SangwanWerwade_", Sys.Date(), "_munHUC_wtrway.csv"))
rm(cdf)

##### Extracting Raster Cells for each condition ######
#MuKEY is value in raster
US_soil30m<-vrt("E:\\OSU\\US\\US\\gNATSGO_gpkg_02_13_2026\\gNATSGO_gpkg_02_13_2026\\MURASTER_30m_CONUS_2026.tif")
geodata_path("E:\\geodata")
states<-geodata::gadm("USA", level = 1)
AOI<-states[states$NAME_1 %in% stts, ]
AOI<-aggregate(AOI)
AOI<-project(AOI, "EPSG:5070")
crs(US_soil30m)
crs(AOI)
US_crop<-crop(US_soil30m, AOI)
rm(US_soil30m, states)

#Lookup tables and output filenames
setwd("E:\\OSU\\0PR_MethodR\\Intermediates\\")
#Takes about 1.5-6 hours per file, but only needs to be completed once.
ifel(US_crop %in% wtrwy$mukey, US_crop, NA, filename = paste0("wtrwy_",Sys.Date(),".tif"))
ifel(US_crop %in% PFA$mukey, US_crop, NA, filename = paste0("prelimPFA_",Sys.Date(),".tif"))
ifel(US_crop %in% FA$mukey, US_crop, NA, filename = paste0("prelimFA_",Sys.Date(),".tif"))

rm(US_crop)

#### Completing corrections to floodplain areas: removing developed area, removing slopes over 3 degrees, removing estuaries
FA<-rast(paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\prelimFA_", Sys.Date(),".tif"))
PFA<-rast(paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\prelimPFA_", Sys.Date(),".tif"))
FA_1<-FA/FA
PFA_1<-PFA/PFA
rm(FA, PFA)

FA_1<-project(FA_1, "EPSG:5070")
PFA_1<-project(PFA_1, "EPSG:5070")

##### In case the AOI needs to be reloaded
states<-geodata::gadm("USA", level = 1)
AOI<-states[states$NAME_1 %in% stts, ]
AOI<-aggregate(AOI)
AOI<-project(AOI, "EPSG:5070")

#### Removing Developed Landcover classes
ncld<-rast("E:\\OSU\\0PR_MethodR\\Inputs\\landcover\\Annual_NLCD_LndCov_2023_EPSG5070.tif")
ncld_crop<-crop(ncld, FA_1)
ncld_reclass<-classify(ncld_crop, matrix(c(21, 24, 0), ncol = 3, byrow = TRUE), others= NA)

FA_ncld<-cover(ncld_reclass, FA_1)
PFA_ncld<-cover(ncld_reclass, PFA_1)

dem<-rast("E:\\OSU\\0PR_MethodR\\Intermediates\\waor_dem_EPSG5070.tif")
slope<-rast("E:\\OSU\\0PR_MethodR\\Intermediates\\slope_cropped.tif")
slope_reclass<-classify(slope, matrix(c(0, 3, 1), ncol = 3, byrow = TRUE), others= 0)
slope_reclass<-resample(slope_reclass, FA_1, method = "near")
FA_slope<-FA_ncld*slope_reclass
PFA_slope<-PFA_ncld*slope_reclass

#### Removing Estuaries 
estuaries<-vect("E:\\OSU\\0PR_MethodR\\Inputs\\Wetlands\\estuarinemarine_wetlands.shp") #Estuarine and Marine Wetlands in Oregon and Washington from the NWI 2026
estuaries<-project(estuaries, "EPSG:5070")
estuaries_rst <-rasterize(estuaries, FA_1, field = 0)
FA_estuaries<-cover(estuaries_rst,FA_slope)
PFA_estuaries<-cover(estuaries_rst,PFA_slope)
FA_true <- ifel(FA_estuaries == 1, 1, NA)
PFA_true<-ifel(PFA_estuaries == 1, 1, NA)  

##### Reassigning raster values to gridcode values #####
#NHDPlus catchment raster for the region 17 (Pacific Northwest) and region 18 (California)
cat17<-vrt("E:\\OSU\\NHDPlusV21_PN_17_NHDPlusCatchment_02\\NHDPlusPN\\NHDPlus17\\NHDPlusCatchment\\cat")
cat18<-vrt("E:\\OSU\\NHDPlusV21_CA_18_NHDPlusCatchment_01\\NHDPlusCA\\NHDPlus18\\NHDPlusCatchment\\cat")
cat17<-project(cat17, "EPSG:5070")
cat18<-project(cat18, "EPSG:5070")
cat17_resample<-resample(cat17, FA_true, method = "near")
cat18_resample<-resample(cat18, FA_true, method = "near")
cat17_resample<-crop(cat17_resample, FA_true)
cat18_resample<-crop(cat18_resample, FA_true)
cat<-cover(cat17_resample,cat18_resample)

FA_coded<-mask(cat, FA_true)
PFA_coded<-mask(cat, PFA_true)

writeRaster(FA_coded,paste0("E:\\OSU\\0PR_MethodR\\Inputs\\ORWA_FA_",Sys.Date(),".tif"), overwrite=T)
writeRaster(PFA_coded,paste0("E:\\OSU\\0PR_MethodR\\Inputs\\ORWA_PFA_",Sys.Date(),".tif"), overwrite=T)

#### Removing Agricultural lands
ncld_reclass<-classify(ncld_crop,c(81, 82, 0), others=1)
FA_noag<-FA_coded*ncld_reclass
PFA_noag<-PFA_coded*ncld_reclass
writeRaster(FA_noag, paste0("E:\\OSU\\0PR_MethodR\\Inputs\\ORWA_FAnoAG_" ,Sys.Date(),".tif"), overwrite=T)
writeRaster(PFA_noag, paste0("E:\\OSU\\0PR_MethodR\\Inputs\\ORWA_PFAnoAG_",Sys.Date(),".tif"), overwrite=T)

##### Creating metrics based on HUC averages or totals #####
#Municipal Huc Data
munHUCS<-vect("E:\\OSU\\0PR_MethodR\\Inputs\\Huc\\municipalHUCS.shp")[,-c(19)]
huc_ids<-as.numeric(munHUCS$huc12)
huc_rast<-project(munHUCS, "EPSG:5070")
huc_rast<-rasterize(huc_rast, FA_1, field="huc12")

#Some HUCs are duplicated
mundf<-as.data.frame(munHUCS)
duplst<-mundf %>%
  count(HUC12_NUM) %>%
  filter(n > 1)

mundf<-mundf %>%
  distinct(HUC12_NUM, .keep_all = TRUE)
huc_ids<-mundf$HUC12_NUM

FA<-rast(paste0("E:\\OSU\\0PR_MethodR\\Inputs\\ORWA_FA_",Sys.Date(),".tif"))
PFA<-rast(paste0("E:\\OSU\\0PR_MethodR\\Inputs\\ORWA_PFA_",Sys.Date(),".tif"))
FA_1<-FA/FA
PFA_1<-PFA/PFA
rm(FA, PFA)

# Total Floodplain Area
FA_area<-cellSize(FA_1, unit = "km") * FA_1
FA_area_huc<-zonal(FA_area, huc_rast, fun = "sum", na.rm = TRUE)

# Potential Reconnection Area
PFA_area<-cellSize(PFA_1, unit = "km") * PFA_1
PFA_area_huc<-zonal(PFA_area, huc_rast, fun = "sum", na.rm = TRUE)

#### Generating topographic complexity layer 
dem_resample<-resample(dem, FA_1, method = "bilinear")
floodplain_dem<-mask(dem_resample, FA_1)
TC_huc<-zonal(floodplain_dem, huc_rast, fun ="mean", na.rm = TRUE)
TC_huc2<-zonal(floodplain_dem, huc_rast, fun ="sd", na.rm = TRUE)
TC_huc$TC<-TC_huc2[,2]/TC_huc[,2]
TC_huc$inverted <- ifelse(TC_huc$TC == 0, 0, 1/TC_huc$TC)
write.csv(TC_huc,paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\TC_", Sys.Date(), "_munHUC.csv"))
TC_huc<-TC_huc[,c(1,3,4)]

#Wildfire Hazard Potential
whp_30m<-rast("E:\\OSU\\0PR_MethodR\\Inputs\\Fire\\RDS-2020-0016-2__WHP_CONUS\\WHP_CONUS\\WHP_CONUS.tif")
whp_crop<-crop(whp_30m, huc_rast)
whp_huc<-zonal(whp_crop, huc_rast, fun = "mean", na.rm = TRUE)

#Landslide Potential 
ls<-rast("E:\\OSU\\0PR_MethodR\\Inputs\\Soil\\lw_susc\\lw_conus.tif")
ls[ls == 0]<-NA
ls<-project(ls, "EPSG:5070", method = "near")
ls_resample<-resample(ls, huc_rast, method = "near")
ls_crop<-crop(ls_resample, huc_rast)
ls_huc<-zonal(ls_crop, huc_rast, fun = "mean", na.rm = TRUE)

#Loading Remaining data files for publically available environmental data
leeves<-read.csv("E:\\OSU\\0PR_MethodR\\Inputs\\Floodplain\\Levees.csv")
IFI<-read.csv("E:\\OSU\\0PR_MethodR\\Inputs\\Floodplain\\_IFI.stats.csv")[,c(2,8)]
IFI$inverted_IFI<-ifelse(IFI$IFI == 0, 0, 1/IFI$IFI)
sedyld<-read.csv("E:\\OSU\\0PR_MethodR\\Inputs\\Soil\\RUSLE_SoilLossSedimentLoads_CONUS.csv")[,c(1,3)]
wetonag<-read.csv("E:\\OSU\\0PR_MethodR\\Inputs\\Misc\\PercentPotentialWetlandAreasOnCropland_CONUS.csv")
potwet<-read.csv("E:\\OSU\\0PR_MethodR\\Inputs\\Misc\\PercentPotentialWetlandAreas_CONUS.csv")

#### Step 2 - Format indexing data ####
names(FA_area_huc)<-c("HUC12", "totalFA")
names(PFA_area_huc)<-c("HUC12", "totalPFA")
names(TC_huc)<-c("HUC12","TC", "inverted_TC")
names(whp_huc)<-c("HUC12","WHP")
names(ls_huc)<-c("HUC12","LS")
names(sedyld)<-c("HUC12","RUSLE_Base_Mgha")
names(wetonag)<-c("HUC12","pct_PWAC")
names(potwet)<-c("HUC12","pct_PWA")

#### Step 3 - Saving dataframe ####
# Collect all data frames and ensure HUC12 is numeric
dfs<-list(leeves, IFI, FA_area_huc, PFA_area_huc, sedyld, wetonag, potwet, TC_huc, whp_huc, ls_huc) |>
  lapply(\(x) mutate(x, HUC12 = as.numeric(HUC12)))

# Join all data frames by HUC12
analysisdf_full<-reduce(dfs, full_join, by = "HUC12", relationship = "one-to-one")
analysisdf_full<-analysisdf_full %>% filter(HUC12 %in% huc_ids)
write.csv(analysisdf_full, paste0("E:\\OSU\\0PR_MethodR\\Intermediates\\analysisdf_", Sys.Date(),".csv"), row.names = F)