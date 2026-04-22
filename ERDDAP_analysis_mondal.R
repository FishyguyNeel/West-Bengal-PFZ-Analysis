############################################################
# Script Title:
# Satellite and In-situ Environmental Data Processing for
# PFZ Identification along the West Bengal Coast
#
# Purpose:
# This script was used to extract, process, and visualize
# satellite-derived and in-situ environmental variables
# (SST, chlorophyll-a, turbidity, dissolved oxygen, bathymetry)
# used in the statistical and geospatial analyses presented
# in the manuscript.
#
# Note:
# This script is provided for transparency and reproducibility.
# Analyses were conducted using quality-controlled datasets
# accessed via ERDDAP and standard R statistical packages.
############################################################
library(readr)
library(rerddap)
library(lubridate)
library(dplyr)
library(flexdashboard)
library(reshape2)
library(leaflet)
library(ggplot2)
library(vegan)
library(xts)
library(dygraphs)
library(plotly)
library(mapdata)

library(RColorBrewer)
palette(brewer.pal(8, "Set2"))

NoSpaces = function(x){
  return(gsub(" ", "", x))
}
SSTSiteName = "WEST BENGAL"
SSTcoords.lon = 88.
SSTcoords.lat = 18
SSTstartDate = "2002-06-01"
SSTclimStartDate = "2012-06-01"
SSTclimEndDate = "2019-12-31"
SSTsource = info("jplMURSST41")
SST <- griddap(SSTsource, 
               time=c(SSTstartDate, "last"),
               longitude = c(SSTcoords.lon,SSTcoords.lon),
               latitude = c(SSTcoords.lat,SSTcoords.lat),
               fields = "analysed_sst",
               fmt = "csv")

SST = SST[,c(1,4)]
names(SST) = c("time", "SST")
SST$time = as.Date(ymd_hms(SST$time))
SST.clim = SST %>% filter(time>=ymd(SSTclimStartDate), time<=SSTclimEndDate) %>% 
  group_by(yDay = yday(time)) %>% 
  summarise(SST.mean = mean(SST),
            SST.median = median(SST),
            SST.sd = sd(SST),
            SST.q5 = quantile(SST, 0.05),
            SST.q10 = quantile(SST, 0.10),
            SST.q25 = quantile(SST, 0.25),
            SST.q75 = quantile(SST, 0.75),
            SST.q90 = quantile(SST, 0.90),
            SST.q95 = quantile(SST, 0.95),
            SST.min = min(SST),
            SST.max = max(SST))

SST.xts = as.xts(SST$SST, SST$time)
dygraph(SST.xts, 
        ylab = "Sea Surface Temperature (Deg C)") %>% 
  dySeries("V1", label ="SST (Deg C)", color = "steelblue") %>%
  dyHighlight(highlightCircleSize = 5, 
              highlightSeriesBackgroundAlpha = 0.2,
              hideOnMouseOut = FALSE) %>% 
  dyOptions(fillGraph = FALSE, fillAlpha = 0.4) %>% 
  dyRangeSelector(dateWindow = c(max(SST$time) - years(5), max(SST$time)))

## subset SST for last year
SST.lastyear = SST %>% filter(year(time)==max(year(time)))

## make the plot
pp = ggplot(SST.clim, aes(yDay, SST.mean))
pp = pp + geom_line() + geom_smooth(span=0.25, se=FALSE, colour="steelblue") +  
  geom_ribbon(aes(ymin=SST.q25, ymax=SST.q75), fill="steelblue", alpha=0.5) +
  geom_line(data=SST.lastyear, aes(yday(time), SST), colour="red") + 
  ylab("Sea Surface Temperature (Deg C)") + xlab("Day of the Year") + 
  theme_bw(base_size = 9) 
ggplotly(pp) %>% plotly::config(displayModeBar = F) 


write_csv(SST, path = paste0(NoSpaces(SSTSiteName), "_SST.csv"))
write_csv(SST.clim, path = paste0(NoSpaces(SSTSiteName), "_Climatology.csv"))


sstInfo <- info('jplMURSST41')
# get latest 3-day composite sst
GHRSST <- griddap(sstInfo, latitude = c(14.,25.), longitude = c(85., 94.), time = c('last','last'), fields = 'analysed_sst')

mycolor <- colors$temperature
w <- map_data("worldHires", ylim = c(14.,25.), xlim = c(85., 94.))
ggplot(data = GHRSST$data, aes(x = lon, y = lat, fill = analysed_sst)) + 
  geom_polygon(data = w, aes(x = long, y = lat, group = group), fill = "grey80") +
  geom_raster(interpolate = FALSE) +
  scale_fill_gradientn(colours = mycolor, na.value = NA) +
  theme_bw() + ylab("latitude") + xlab("longitude") +
  coord_fixed(1.3, xlim = c(85., 94.),  ylim = c(14., 25.)) + ggtitle("Latest daily SST data")


## remove all spaces from string
NoSpaces = function(x){
  return(gsub(" ", "", x))
}

## set site coordinates and time for CHL extraction
CHLSiteName = "West Bengal"   ## for the resulting file name
CHLcoords.lon = 84
CHLcoords.lat = 16

CHLstartDate = "2012-01-01"

## set climatological date start-end
CHLclimStartDate = "2012-01-01"
CHLclimEndDate = "2019-12-31"

## set dataset source
CHLsource = info("erdMH1chla8day")

##
## Get CHL 
CHL <- griddap(CHLsource, 
               time=c(CHLstartDate, "last"),
               longitude = c(CHLcoords.lon,CHLcoords.lon),
               latitude = c(CHLcoords.lat,CHLcoords.lat),
               fields = "chlorophyll", fmt = "csv")

CHL = CHL[,c(1,4)]
names(CHL) = c("time", "CHL")
CHL = na.omit(CHL)

## convert time to a Data object
CHL$time = as.Date(ymd_hms(CHL$time))
CHL.clim = CHL %>% filter(time>=ymd(CHLclimStartDate), time<=CHLclimEndDate) %>% 
  group_by(yDay = yday(time)) %>% 
  summarise(CHL.mean = mean(CHL),
            CHL.median = median(CHL),
            CHL.sd = sd(CHL),
            CHL.q5 = quantile(CHL, 0.05),
            CHL.q10 = quantile(CHL, 0.10),
            CHL.q25 = quantile(CHL, 0.25),
            CHL.q75 = quantile(CHL, 0.75),
            CHL.q90 = quantile(CHL, 0.90),
            CHL.q95 = quantile(CHL, 0.95),
            CHL.min = min(CHL),
            CHL.max = max(CHL))
CHL.xts = as.xts(CHL$CHL, CHL$time)
dygraph(CHL.xts, 
        ylab = "Chlorophyll a (mg m-3)") %>% 
  dySeries("V1", label ="CHL", color = "steelblue") %>%
  dyHighlight(highlightCircleSize = 5, 
              highlightSeriesBackgroundAlpha = 0.2,
              hideOnMouseOut = FALSE) %>% 
  dyOptions(fillGraph = FALSE, fillAlpha = 0.4) %>% 
  dyRangeSelector(dateWindow = c(max(CHL$time) - years(5), max(CHL$time)))

### CHL Last year with smoothed Climatology {data-width=250}

## subset CHL for last year
CHL.lastyear = CHL %>% filter(year(time)==max(year(time)))

## make the plot
pp = ggplot(CHL.clim, aes(yDay, CHL.mean))
pp = pp + geom_line() + geom_smooth(span=0.25, se=FALSE, colour="steelblue") +  
  geom_ribbon(aes(ymin=CHL.q25, ymax=CHL.q75), fill="steelblue", alpha=0.5) +
  geom_line(data=CHL.lastyear, aes(yday(time), CHL), colour="red") + 
  ylab("Chlorophyll a (mg m-3)") + xlab("Day of the Year") + 
  theme_bw(base_size = 9) 
ggplotly(pp) %>% plotly::config(displayModeBar = F) 

write_csv(CHL, path = paste0(NoSpaces(CHLSiteName), "_CHL.csv"))
write_csv(CHL.clim, path = paste0(NoSpaces(CHLSiteName), "_Climatology.csv"))

require("rerddap")
require("ggplot2")
require("mapdata")

# get latest Monthly chl (VIIRS)
myURL <- 'https://coastwatch.pfeg.noaa.gov/erddap/'
#info('nesdisVHNSQchlaMonthly', url = myURL)
chlaInfo <- info('nesdisVHNSQchlaMonthly', url = myURL)
chlaInfo$alldata
#chlaInfo <- info('nesdisVHNSQchlaMonthly')
viirsCHLA <- griddap(chlaInfo, latitude = c(14., 23.), longitude = c(86., 89.), time = c('last','last'), fields = 'chlor_a')
viirsCHLA$data
# get latest 8-day chl (MODIS)
chlaInfo_8d <- info('erdMH1chla8day')
MODIS_CHLA_8d <- griddap(chlaInfo_8d, latitude = c(14., 23.), longitude = c(86., 89.), time = c('last','last'), fields = 'chlorophyll')

# Map monthly chl (VIIRS)
viirsCHLA$data
MODIS_CHLA_8d$data
mycolor <- colors$chlorophyll
w <- map_data("worldHires", ylim = c(23.,14.), xlim = c(86., 89.))
ggplot(data = viirsCHLA$data, aes(x = longitude, y = latitude, fill = log(chlor_a))) + 
  geom_polygon(data = w, aes(x = long, y = lat, group = group), fill = "grey80") +
  geom_raster(interpolate = FALSE) +
  scale_fill_gradientn(colours = mycolor, na.value = NA) +
  theme_bw() + ylab("latitude") + xlab("longitude") +
  coord_fixed(1.3, xlim = c(86., 89.),  ylim = c(18.,23.)) + ggtitle("Latest VIIRS Monthly Chla")


 # Map 8-day chl (MODIS)
mycolor <- colors$density
w <- map_data("worldHires", ylim = c(23, 14.), xlim = c(86., 89.))
#plot(w)
ggplot(data = MODIS_CHLA_8d$data, aes(x = longitude, y = latitude, fill = log(chlorophyll))) + 
  geom_polygon(data = w, aes(x = long, y = lat, group = group), fill = "grey80") +
  geom_raster(interpolate = FALSE) +
  scale_fill_gradientn(colours = mycolor, na.value = NA) +
  theme_bw() + ylab("latitude") + xlab("longitude") +
  coord_fixed(1.3, xlim = c(86., 89.),  ylim = c(18., 23.)) + ggtitle("Latest MODIS 8-day Chla")


####
require("rerddap")
require("rerddapXtracto")

xpos <- c(85, 94) 
ypos <- c(14, 25)
tpos <- c("last", "last")
tpos <- c("2014-04-15", "2017-04-15")
VIIRSInfo <- rerddap::info('erdVH3chlamday')
VIIRS <- rxtracto_3D(VIIRSInfo, parameter = 'chla', xcoord = xpos, ycoord = ypos, tcoord = tpos)

###

require("ggplot2")
require("plotdap")
myFunc <- function(x) log(x)
chlalogPlot <- plotBBox(VIIRS, plotColor = 'amp', myFunc = myFunc,maxpixels = 1000000)
chlalogPlot


###bathmetry map


library(ncdf4)
library(raster)

gebco <- raster("gebco_2019_n24.0_s16.0_w86.0_e92.0.nc")


nc_open("GEBCO_2019.nc")
# Plot GEBCO_2019 
plot(gebco)


###
colbr <- function(x, b1=50, b2=50, r1=-2, r2=-2) {
  # Min/max values of the raster (x)
  mi <- cellStats(x, stat="min")-100
  ma <- cellStats(x, stat="max")+100
  # Create sequences, but only use unique numbers
  s1 <- unique(round(seq(mi, 0, 0-mi/b1),r1))
  s2 <- unique(round(seq(0, ma, ma/b2),r2))
  # Combine sequence for our break points, removing duplicate 0
  s3 <- c(s1, s2[-1])
  # Create a list with the outputs
  # [[1]] = length of the first sequence minus 1 (water)
  # [[2]] = length of the second sequence minus 1 (land)
  # [[3]] = The break points
  x <- list(length(s1)-1, length(s2)-1, s3)}

pr.br <- colbr(gebco)
pr.br


s2 <- seq(from=0, to=2250.488, by=2250.488 / 50)
s2 <- round(s2, -2)

list_countries

# Get country shapefiles
pr <- getData("GADM", country="Ind", level=0)

esp <- getData("GADM", country="Bgd", level=0) 
plot(esp)
# Colour palette
blue.col <- colorRampPalette(c("darkblue", "lightblue"))
# Plot GEBCO_2019 coast of Portugal
plot(gebco, col=c(blue.col(pr.br[[1]]), terrain.colors(pr.br[[2]])), breaks=pr.br[[3]])
plot(pr, add=TRUE)
plot(esp, add=TRUE)


###
# Auto break points
pr.br <- colbr(gebco, b1=1000, b2=10, r1=-1, r2=-2)



plot(gebco, col=c(blue.col(pr.br[[1]]), terrain.colors(pr.br[[2]])), breaks=pr.br[[3]])
plot(pr, add=TRUE)
plot(esp, add=TRUE)


####
# Create break points
# "low res"
pr2.br1 <- colbr(gebco, b1=10, b2=10)
# "high res"
pr2.br2 <- colbr(gebco, b1=100, b2=100, r1=-1, r2=-1)
# Comparison plot
layout(matrix(1:2, ncol=2))
plot(gebco, col=c(blue.col(pr2.br1[[1]]), terrain.colors(pr2.br1[[2]])), breaks=pr2.br1[[3]], main="Low res colours")
plot(pr, add=TRUE)
plot(gebco, col=c(blue.col(pr2.br2[[1]]), terrain.colors(pr2.br2[[2]])), breaks=pr2.br2[[3]], main="High res colours")
plot(pr, add=TRUE)

##
# Colour palettes
water.col <- colorRampPalette(c("purple4", "navy", "blue", "skyblue", "lightblue", "white"))
grey.col <- colorRampPalette(c("white", "black"))
# Plot (high res)
plot(gebco, col=c(water.col(pr2.br2[[1]]), grey.col(pr2.br2[[2]])), breaks=pr2.br2[[3]])
plot(pr, add=TRUE)



###

library(marmap)
Bathy <- getNOAA.bathy(lon1 =80 , lon2 = 95,
                       lat1 = 15, lat2 = 25, resolution = 1)
ctd <- data.frame(Longitude = c(80, 85, 90,95), Latitude = c(15,21,23,25))


autoplot.bathy(Bathy, geom=c("tile","contour")) +
  scale_fill_gradient2(low="dodgerblue4", mid="gainsboro", high="darkgreen") +
 
  labs(y = "Latitude", x = "Longitude", fill = "Elevation") +
  coord_cartesian(expand = 0)+
  ggtitle("Bathymetry of Study site")
###

autoplot(Bathy, geom = c("tile", "contour"), colour = "white", size = 0.1) + 
  scale_fill_gradientn(values = scales::rescale(c(-2000, 0, 1, 200)),
                       colors = c("steelblue4", "#C7E0FF", "grey50", "grey80"))

###
# Load useful packages
library(sf)
library(marmap)
library(tidyverse)
library(rnaturalearth)

# Get bathymetric data
bat <- getNOAA.bathy(84, 95, 18, 23, res = 4, keep = TRUE)
bat
bat_xyz <- as.xyz(bat)
bat_xyz

# Import country data
country <- ne_countries(scale = "medium", returnclass = "sf")

# Plot using ggplot and sf
ggplot() + 
  geom_sf(data = country) +
  geom_tile(data = bat_xyz, aes(x = V1, y = V2, fill = bin)) +
  scale_fill_viridis_c(na.value = "white", name = "Depth (m)", option = "A",
                      trans = "reverse", direction =-1, begin = 0.2)+
  geom_contour(data = bat_xyz, 
               aes(x = V1, y = V2, z = V3),
               binwidth = 100, color = "grey85", size = 0.05) +
  geom_contour(data = bat_xyz, 
               aes(x = V1, y = V2, z = V3),
               breaks=-200, color = "grey85", size = 0.2) +
  geom_sf(data = country) +
  coord_sf(xlim = c(84, 95), 
           ylim = c(18, 23)) +
  labs(x = "Longitude", y = "Latitude", fill = "Depth (m)") +
  theme_minimal()

####
Bathy %>% 
  ggplot()+
  geom_raster(aes(x, y, fill = z))+
  scale_fill_viridis_c(na.value = "white", name = "Depth (m)", option = "A",
                       trans = "reverse", direction =-1, begin = 0.2)+
  geom_sf(data = country) +
  coord_sf(xlim = c(84, 95), 
           ylim = c(18, 23)) +
  labs(x = "Longitude", y = "Latitude", fill = "Depth (m)") +
  theme_minimal()
  theme_void()
  
  
  
  ####
  
  
  z <- max(bat_xyz$V3)
  a <- min(bat_xyz$V3)
  
  # breaks and labels for color scale
  brks <- c(a, 1000, 500, 0, -300, -500, -1000, -1500, -1800, -2000, z)
  labs <- c("> 1000", "500:1000", "0:500", "-300:0", "-500:-300", "-1000:-500",
            "-1500:-1000", "-1800:-1500", "-2000:-1800", "< -2000")
  bat_xyz$bin <- cut(bat_xyz$V3, breaks = brks, labels = labs)
  d <- d[!is.na(d$bin), ] # filter sneaky NA values
  
  library(colormap)
  gr   <- colormap(colormaps$greys, nshades = 10)[4:6]
  bl   <- colormap(colormaps$velocity_blue, nshades = 13)[3:9]
  cols <- c(bl, gr)
  
  # plot
  ggplot(bat_xyz, aes(x=V1, y=V2, fill = bin)) +
    geom_raster() +
    scale_fill_manual(values = cols, limits = labs, labels = rev(labs)) +
    theme_minimal() +
    labs(fill = "Elevation (ft)")
  
  
  
  ####pca

  data<-paired_
data<-paired_[,1:8]    
data    
res.pca <- prcomp(data, scale = TRUE)  
fviz_eig(res.pca)


fviz_pca_var(res.pca,
             col.var = "contrib", # Color by contributions to the PC
             gradient.cols = c("#00AFBB", "#E7B800", "#FC4E07"),
             repel = TRUE     # Avoid text overlapping
)
#PCA and supp analysis
require(tidyverse)
require(kableExtra)
require(factoextra)
require(ggbiplot)
    
require(GGally)
paired_
paired_ %>% 
  GGally::ggscatmat(columns = 1:9 ,color = "Season", corMethod = "spearman") +
  ggsci::scale_color_jco()+
  ggpubr::theme_pubclean()+
  theme(strip.background = element_rect(fill = "grey90"), 
        axis.text = element_text(size = 8), 
        legend.position = "right",
        legend.key = element_blank())

fviz_pca_ind(res.pca, 
             habillage=paired_$Season,
             addEllipses=TRUE)

fviz_pca_biplot(res.pca, 
                # Individuals
                geom.ind = "point",
                fill.ind = paired_$Season, col.ind = "black",
                pointshape = 21, pointsize = 2,
                palette = "jco",
                addEllipses = TRUE,
                repel = TRUE,
                # Variables
                alpha.var ="contrib", col.var = "contrib",
                gradient.cols = "RdYlBu",
                
                legend.title = list(fill = "Season", color = "Contrib",
                                    alpha = "Contrib")
)
####
viirsCHLA$data

w <- map_data("worldHires", ylim = c(18., 23.), xlim = c(86., 89.))
ggplot(data = viirsCHLA$data, aes(x = longitude, y = latitude, fill = log(chlor_a))) + 
  geom_polygon(data = w, aes(x = long, y = lat, group = group), fill = "grey80") +
  geom_raster(interpolate = FALSE) +
  scale_fill_gradientn(colours = mycolor, na.value = NA) +
  theme_bw() + ylab("latitude") + xlab("longitude") +
  coord_fixed(1.3, xlim = c(86., 89.),  ylim = c(18., 23.)) + ggtitle("Latest VIIRS Monthly Chla")



#####
library(oceanmap)
library(ncdf4)
library(raster)
library(viridis)


### Function to check if pkgs are installed, install missing pkgs, and load
pkgTest <- function(x)
{
  if (!require(x,character.only = TRUE))
  {
    install.packages(x,dep=TRUE,repos='http://cran.us.r-project.org')
    if(!require(x,character.only = TRUE)) stop(x, " :Package not found")
  }
}

# create list of required packages
list.of.packages <- c( "rerddap","plotdap","rerddapXtracto", "lubridate", "maps",
                       "mapdata", "maptools", "mapproj", "ncdf4",
                       "reshape2", "colorRamps", "sp", "plyr", "ggplot2", "gridExtra")

# create list of installed packages
pkges = installed.packages()[,"Package"]

for (pk in list.of.packages) {
  pkgTest(pk)
}

# create list of required packages not installed
#new.packages <- list.of.packages[!(list.of.packages %in% pkges)]

# install missing packages
#if(length(new.packages)) install.packages(new.packages)
xcoord<-c(85, 90)
ycoord<-c(18,23)

##Format Box Coordinates for cosmetics, to make a nice map title
ttext<-paste(paste(abs(xcoord), collapse="-"),"W, ", paste(ycoord, collapse="-"),"N")
# Use rerddap to get information about the dataset
dataInfo <- rerddap::info('erdSWchlamday')

# Display the dataset metadata
dataInfo

# Extract the parameter name from the metadata in dataInfo
parameter <- dataInfo$variable$variable_name

# Set the altitude coordinate to zero
zcoord <- 0.

# Extract the beginning and ending dates of the dataset from the metadata in dataInfo
global <- dataInfo$alldata$NC_GLOBAL
tt <- global[ global$attribute_name %in% c('time_coverage_end','time_coverage_start'), "value", ]

# Populate the time vector with the time_coverage_start from dataInfo
# Use the "last" option for the ending date
tcoord <- c(tt[2],"last")

# Extract the timeseries data using rxtracto_3D
chlSeaWiFS<-rxtracto_3D(dataInfo,parameter=parameter,
                        tcoord=tcoord,
                        xcoord=xcoord,ycoord=ycoord,zcoord=zcoord)


# Use rerddap to get information about the dataset
# if you encouter an error reading the nc file clear the rerrdap cache: 
# rerddap::cache_delete_all(force = TRUE)
dataInfo <- rerddap::info('erdMH1cflh1day_R2022NRT')
dataInfo

# Extract the parameter name from the metadata in dataInfo
parameter <- dataInfo$variable$variable_name

#Extract the start and end times of the dataset from the metadata in dataInfo
global <- dataInfo$alldata$NC_GLOBAL

# Populate the time vector with the time_coverage_start from dataInfo
# Use the "last" option for the ending date
tt <- global[ global$attribute_name %in% c('time_coverage_end','time_coverage_start'), "value", ]
tcoord <- c(tt[2],"last")

# Run rxtracto_3D
chlMODIS<-rxtracto_3D(dataInfo,parameter=parameter,
                      tcoord=tcoord,
                      xcoord=xcoord,ycoord=ycoord)

# Use rerddap to get information about the dataset
# if you encouter an error reading the nc file clear the rerrdap cache: 
# rerddap::cache_delete_all(force = TRUE)
myURL <- 'https://coastwatch.pfeg.noaa.gov/erddap/'
info('nesdisVHNSQchlaMonthly', url = myURL)
dataInfo <- rerddap::info('nesdisVHNSQchlaMonthly',url = myURL)
#dataInfo <- rerddap::info('erdVHNchlamday')  # alternate dataset to use
dataInfo
## This extracts the parameter name from the metadata in dataInfo
parameter <- dataInfo$variable$variable_name

#Extract the start and end times of the dataset from the metadata in dataInfo
global <- dataInfo$alldata$NC_GLOBAL

# Populate the time vector with the time_coverage_start from dataInfo
# Use the "last" option for the ending date
tt <- global[ global$attribute_name %in% c('time_coverage_end','time_coverage_start'), "value", ]
tcoord <- c(tt[2],"last")
#tcoord <- c(tt[1], tt[2])

# Run rxtracto_3D
chlVIIRS<-rxtracto_3D(dataInfo,parameter=parameter,
                      tcoord=tcoord,
                      xcoord=xcoord,ycoord=ycoord,zcoord=zcoord)

## Remove extraneous zcoord dimension for chlorophyll 
chlVIIRS$chlor_a <- drop(chlVIIRS$chlor_a)
#chlVIIRS$chla <- drop(chlVIIRS$chla)



## Spatially average all the data within the box for each dataset.
## The c(3) indicates the dimension to keep - in this case time 
chlSeaWiFS$avg <- apply(chlSeaWiFS$chlorophyll, c(3),function(x) mean(x,na.rm=TRUE))
chlMODIS$avg <- apply(chlMODIS$chlorophyll, c(3),function(x) mean(x,na.rm=TRUE))
chlVIIRS$avg <- apply(chlVIIRS$chlor_a, c(3),function(x) mean(x,na.rm=TRUE))
#chlVIIRS$avg <- apply(chlVIIRS$chla, c(3),function(x) mean(x,na.rm=TRUE))

## Temporally average all of the data into one map 
## The c(1,2) indicates the dimensions to keep - in this case latitude and longitude  
chlSeaWiFS$avgmap <- apply(chlSeaWiFS$chlorophyll,c(1,2),function(x) mean(x,na.rm=TRUE))
chlMODIS$avgmap <- apply(chlMODIS$chlorophyll,c(1,2),function(x) mean(x,na.rm=TRUE))
chlVIIRS$avgmap <- apply(chlVIIRS$chlor_a,c(1,2),function(x) mean(x,na.rm=TRUE))
#chlVIIRS$avgmap <- apply(chlVIIRS$chla,c(1,2),function(x) mean(x,na.rm=TRUE))

## To print out a file uncomment the png command and the dev.off command
##png(file="CHL_timeseries.png", width=10,height=7.5,units="in",res=500)
plot(as.Date(chlSeaWiFS$time), chlSeaWiFS$avg, 
     type='b', bg="blue", pch=21, xlab="", cex=.7,
     xlim=as.Date(c("1997-01-01","2019-01-01")),
     ylim=c(0,3),
     ylab="Chlorophyll", main=ttext)
#axis(2)

# Now add MODIS and VIIRS  data 
points(as.Date(chlMODIS$time), chlMODIS$avg, type='b', bg="red", pch=21,cex=.7)
points(as.Date(chlVIIRS$time), chlVIIRS$avg, type='b', bg="black", pch=21,cex=.7)

text(as.Date("1997-03-01"),2.8, "SeaWiFS",col="blue", pos=4)
text(as.Date("1997-03-01"),2.5, "MODIS",col="red", pos=4)
text(as.Date("1997-03-01"),2.2, "VIIRS",col="black", pos=4)


coast <- map_data("worldHires", ylim = ycoord, xlim = xcoord)

####
# Reading in three datasets, which  have different datset attributes (ie parameter 
# name and the presence or absence of an altitude field) is cumbersome.  ESA makes 
# a "mission-less" product, which seemlessly integrates data from all these sensors 
# into one. 


dataInfo <- rerddap::info('pmlEsaCCI31OceanColorMonthly',url = myURL)

# This identifies the parameter to choose - there are > 60 in this dataset1 
parameter <- 'chlor_a'

global <- dataInfo$alldata$NC_GLOBAL
tt <- global[ global$attribute_name %in% c('time_coverage_end','time_coverage_start'), "value", ]
tcoord <- c(tt[2],"last")
# if  encouteingr an error reading the nc file clear the rerrdap cache: 
rerddap::cache_delete_all(force = TRUE)

chlOCCCI<-rxtracto_3D(dataInfo,parameter=parameter,
                      tcoord=tcoord,
                      xcoord=xcoord,ycoord=ycoord)

#  spatially average the data into a timeseries
chlOCCCI$avg <- apply(chlOCCCI$chlor_a, c(3),function(x) mean(x,na.rm=TRUE))

#  temporally average the data into one map 
chlOCCCI$avgmap <- apply(chlOCCCI$chlor_a,c(1,2),function(x) mean(x,na.rm=TRUE))

# Put arrays into format for ggplot
melt_map <- function(lon,lat,var) {
  dimnames(var) <-list(Longitude=lon, Latitude=lat)
  ret <- melt(var,value.name="Chl")
}

# Loop for making 4 maps
datasetnames <- c("MODIS","VIIRS")

plot_list = list()

for(i in 1:2) {
  
  
  if(i == 1) chl <- chlMODIS
  if(i == 2) chl <- chlVIIRS
 
  
  chlmap <- melt_map(chl$longitude, chl$latitude, chl$avgmap)
  
  p = ggplot(
    data = chlmap, 
    aes(x = Longitude, y = Latitude, fill = log(Chl))) +
    geom_raster(interpolate = FALSE, na.rm=T) +
    geom_polygon(data = coast, aes(x=long, y = lat, group = group), fill = "grey80") +
    theme_bw(base_size = 12) + ylab("Latitude") + xlab("Longitude") +
    coord_fixed(1.3, xlim = c(86,89), ylim = ycoord) +
    scale_fill_gradientn(colours = rev(rainbow(12)), na.value = NA, limits=c(-2,3)) +
    ggtitle(paste("Average", datasetnames[i])
    ) 
  
  plot_list[[i]] = p
}

# print out a png file

#png(file="CHL_averagemaps.png")
library(grid)
grid.arrange(plot_list[[1]],plot_list[[2]],plot_list[[3]],plot_list[[4]], nrow = 2)
library(rerddap)
plotdap()
plotdap("base")
library(sf)
library(mapdata)
w <- st_as_sf(maps::map("world", plot = FALSE, fill = TRUE))
us <- st_transform(subset(w, ID == "USA"))
plotdap(mapData = us)
####
sstInfo <- rerddap::info('erdMH1cflhmday_Lon0360',url = myURL)
sstInfo$alldata
# get latest 3-day composite sst
viirsSST <- rerddap::griddap(sstInfo, 
                             latitude = c(41., 31.), 
                             longitude = c(128., 115), 
                             time = c('last','last'), 
                             fields = 'cflh')
w <- map("worldHires", xlim = c(114.,140.), ylim = c(3., 42.), 
         fill = TRUE, plot = FALSE)
# map using that outline,  temperature color from cmocean
add_griddap(plotdap(mapData = w), viirsSST, ~sst, fill = "thermal" )

