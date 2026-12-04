### Make a map for the 2026 quantitative eDNA Metabarcoding CSRF proposal

#load libraries
library(tidyverse)
library(sf)
library(rnaturalearth)
library(MarConsNetData)
library(marmap)
library(terra)
library(tidyterra)
library(ggspatial)
library(patchwork)

#map projections
latlong <- "+init=epsg:4326 +proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs +towgs84=0,0,0"
CanProj <- "+proj=lcc +lat_1=49 +lat_2=77 +lat_0=63.390675 +lon_0=-91.86666666666666 +x_0=6200000 +y_0=3000000 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs"

#download basemap
basemap <- ne_states(country = "Canada",returnclass = "sf")%>%
  dplyr::select(name_en,geometry)%>%
  st_as_sf()%>%
  st_union()%>%
  st_transform(latlong)%>%
  st_as_sf()%>%
  mutate(country="Canada")%>%
  rbind(.,ne_states(country = "United States of America",returnclass = "sf")%>%
          dplyr::select(name_en,geometry)%>%
          st_as_sf()%>%
          st_union()%>%
          st_transform(latlong)%>%
          st_as_sf()%>%
          mutate(country="US"),
        ne_states(country = "Greenland",returnclass = "sf")%>%
          dplyr::select(name_en,geometry)%>%
          st_as_sf()%>%
          st_union()%>%
          st_transform(latlong)%>%
          st_as_sf()%>%
          mutate(country="Greenland"),
        ne_states(country = "Iceland",returnclass = "sf")%>%
          dplyr::select(name_en,geometry)%>%
          st_as_sf()%>%
          st_union()%>%
          st_transform(latlong)%>%
          st_as_sf()%>%
          mutate(country="Iceland"))%>%
  st_transform(CanProj)

#bioregion  --- 
bioregion <- data_planning_areas()%>%
              st_transform(CanProj)

bioregion_lims <- bioregion%>%st_bbox()

#download the bathmetry
bioregion_latlong <- st_transform(bioregion, latlong)
bbox <- st_bbox(bioregion_latlong)
buffer <- 1 # degrees of padding to avoid edge artifacts during reprojection

lon1 <- bbox["xmin"] - buffer
lon2 <- bbox["xmax"] + buffer
lat1 <- bbox["ymin"] - buffer
lat2 <- bbox["ymax"] + buffer

# 2. Download NOAA bathymetry using marmap
if(!dir.exists("data/bathy/")){dir.create("data/bathy/")}

bathy_bathy <- getNOAA.bathy(lon1 = lon1, lon2 = lon2, lat1 = lat1, lat2 = lat2, 
                             resolution = 1,keep = TRUE,path="data/bathy/")

# 3. Convert marmap bathy object to a terra SpatRaster
bathy_rast <- terra::rast(marmap::as.raster(bathy_bathy))
terra::crs(bathy_rast) <- latlong

# 4. Reproject to CanProj, crop, and mask to the bioregion polygon
bioregion_vect <- terra::vect(bioregion) # Convert sf to terra SpatVector

bathy_projected <- terra::project(bathy_rast, CanProj)
bathy_masked <- terra::mask(terra::crop(bathy_projected, bioregion_vect), bioregion_vect)

contour_300_sf <- bathy_projected %>%
  terra::as.contour(levels = -300) %>% 
  sf::st_as_sf()

#Maritimes Draft Conservation network
mar_network <- data_draft_areas()%>%
  filter(SiteName_E != "Northeast Channel Coral Marine Refuge")%>% #this is just overlapped by the Fundian
  st_transform(CanProj)%>%
  mutate(type=case_when(grepl("refuge",tolower(SiteName_E)) ~ "Marine Refuge",
                        grepl("marine protected",tolower(SiteName_E)) ~ "MPA",
                        TRUE ~ "Draft"),
         type=ifelse(type == "Draft" & Classification_E == "Existing site", "OECM",type),
         type=ifelse(SiteName_E %in% c("Fundian Channel-Browns Bank","Eastern Shore Islands"),"AOI",type),
         type=factor(type,levels=c("MPA","Marine Refuge","OECM","AOI","Draft")))

#load the offshore wind areas 
osw_areas <-data_wind_energy_areas()%>%
            st_transform(CanProj)

#load cold seep locations
cold_seeps <- read.csv("data/NS_Seep_Sites.csv")%>%
              st_as_sf(coords=c("Longitude","Latitude"),crs=latlong)%>%
              st_transform(CanProj)%>%
              mutate(type="Cold Seeps")

#compile RV survey 
rv_pairs <- read.csv("data/rv_survey_paired_samples_combined.csv")%>%
           st_as_sf(coords=c("lon","lat"),crs=latlong)%>%
           st_transform(CanProj)%>%
           mutate(type="RV Survey")

#All other data
eDNA_samples <- read.csv("data/All_eDNA_coordiantes_2019-2026.csv")

#camera stations - these are not in 100% alignment but close enough as each camera drop as an eDNA sample
cam_stations <- read_xlsx("data/camera comp/SAB_transectsLocations.xlsx")%>%
                rename(lon ='Start longitude (DD)',lat='Start latitude (DD)',date='Date (DD-MM-YYYY)')%>%
                mutate(year=year(as.POSIXct(date)),
                       type="Drift Camera")%>%
                st_as_sf(coords=c("lon","lat"),crs=latlong)%>%
                st_transform(CanProj)

#beach seines 
seining_data_2019 <- read.csv("data/2019Seining/seining_2019_stations.csv")%>%
                     rename(lon="Longitude",lat="Latitude")%>%
                     mutate(year=2019)

seining_data_2023 <- read.csv("data/2023Seining/GOTeDNA_Seining2023_SampleMetadata.csv")%>%
                     filter(!is.na(decimalLatitude))%>%
                     distinct(eventDate,.keep_all=TRUE)%>%
                     mutate(year=2023)%>%
                     rename(lon=decimalLongitude,lat=decimalLatitude)

seining_data_2024 <- read.csv("data/2024Seining/GOTeDNA_2024ESI_coastal_metadata.csv")%>%
                    filter(!is.na(decimalLatitude))%>%
                    distinct(eventDate,.keep_all=TRUE)%>%
                    mutate(year=2024)%>%
                    rename(lon=decimalLongitude,lat=decimalLatitude)

seining_data_2025 <- read_xlsx("data/2025Seining/SeiningMasterData2025.xlsx")%>%
                    filter(!is.na(Lat),
                           !grepl("blank",tolower(Replicate)))%>%
                    distinct(dateSampled,.keep_all=TRUE)%>%
                    mutate(year=2025)%>%
                    rename(lon=Long,lat=Lat)

seining_df <- rbind(seining_data_2019%>%dplyr::select(year,lon,lat),
                    seining_data_2023%>%dplyr::select(year,lon,lat),
                    seining_data_2024%>%dplyr::select(year,lon,lat),
                    seining_data_2025%>%dplyr::select(year,lon,lat))%>%
              st_as_sf(coords=c("lon","lat"),crs=latlong)%>%
              mutate(type="Beach Seining")%>%
              st_transform(CanProj)

#Make the plot -----

map_polys <- mar_network%>%
             rename(geometry=geoms)%>%
             dplyr::select(type)%>%
             rbind(.,osw_areas%>%
                     mutate(type="WEA")%>%
                     dplyr::select(type))%>%
            mutate(type=factor(type,levels=c("MPA","Marine Refuge","AOI","WEA","Draft","OECM")))

map_points <- rbind(seining_df%>%
                    dplyr::select(type),
                    cam_stations%>%
                      dplyr::select(type),
                    rv_pairs%>%
                      dplyr::select(type),
                    cold_seeps%>%
                      dplyr::select(type))%>%
              mutate(type=factor(type,levels=c("RV Survey","Beach Seining","Drift Camera","Cold Seeps")))
                    
poly_fills <- c(
  "MPA"           = "#F4A261", # warm sandy orange
  "Marine Refuge" = "#8AB17D", # soft sage green
  "AOI"           = "#8ECAE6", # light sky blue
  "WEA"           = "#CDB4DB"  # soft lilac
)

# Punchy, high-saturation point fills (maximally distinct from polygons)
point_cols <- c(
  "RV Survey"     = "#023047", # deep navy (high contrast on light blue AOI & white ocean)
  "Beach Seining" = "#E63946", # vivid scarlet red
  "Drift Camera"  = "#FFD166", # bright yellow-gold
  "Cold Seeps"    = "#9B5DE5"  # electric purple (or "#FF006E" hot magenta for even sharper pop)
)

sab <- read_sf("~/GitHub/stannsbank_mpa/data/Shapefiles/SAB_boundary_zones_2017.shp")%>%
  st_transform(CanProj)

sab_lim <- sab%>%st_bbox()

p1 <- ggplot() +
  geom_sf(data = bioregion, fill = NA, color = "grey20", linewidth = 0.6) +
  geom_sf(data = basemap, fill = "#E5E5E5", color = "grey45", linewidth = 0.3) +
  geom_sf(data = contour_300_sf, color = "#457B9D", linewidth = 0.45, linetype = "dashed") +
  geom_sf(data = map_polys %>% filter(type %in% c("Draft", "OECM")), fill = NA, color = "grey30", linewidth = 0.4) +
  geom_sf(data = map_polys %>% filter(!type %in% c("Draft", "OECM")), aes(fill = type), alpha = 0.75, color = "grey25", linewidth = 0.35) +
  geom_sf(
    data = mar_network %>% filter(SiteName_E %in% c("Central Scotian Slope, Rise and Abyss",
                                                    "Fundian Channel-Browns Bank",
                                                    "Corsair and Georges Canyons Marine Refuge")),
    linewidth = 1.8, fill = NA, color = "#111111"
  ) +
  geom_sf(data=sab_lim%>%st_as_sfc(),fill=NA,linewidth=0.3)+
  geom_sf(data = map_points, aes(fill = type), shape = 21, color = "#111111", stroke = 0.45, size = 2.4) +
  
  scale_fill_manual(
    values = c(poly_fills, point_cols),
    breaks = c(names(poly_fills), names(point_cols))
  ) +
  theme_bw() +
  labs(fill = "") +
  coord_sf(xlim = bioregion_lims[c(1, 3)], ylim = bioregion_lims[c(2, 4)], expand = 0) +
  annotation_scale(location = "br")
  
ggsave("figures/2026_csrf_map.png",p1,height=6,width=7,units="in",dpi=300)

### St. Anns Bank Zoom in 

sab_banks <- read_sf("~/GitHub/stannsbank_mpa/data/Shapefiles/sab_banks_40m.shp")%>%
            st_transform(CanProj)


 p_sab <- ggplot() +
          geom_sf(data = bioregion, fill = NA, color = "grey20", linewidth = 0.6) +
          geom_sf(data = basemap, fill = "#E5E5E5", color = "grey45", linewidth = 0.3) +
          geom_sf(data = contour_300_sf, color = "#457B9D", linewidth = 0.45, linetype = "dashed") +
          geom_sf(data = sab,fill="#F4A261",alpha=0.5) +
          geom_sf(data=sab_banks,fill="grey50")+
          geom_sf(data = map_points%>%filter(type%in%c("Drift Camera","RV Survey")), aes(fill = type), shape = 21, color = "#111111", stroke = 0.45, size = 2.4) +
          scale_fill_manual(
            values = c(poly_fills, point_cols),
            breaks = c(names(poly_fills), names(point_cols))
          ) +
          theme_bw() +
          theme(legend.position = "none")+
          labs(fill = "") +
          coord_sf(xlim = sab_lim[c(1, 3)], ylim = sab_lim[c(2, 4)], expand = 0) +
          annotation_scale(location = "br")
 
 ggsave("figures/sab_paried_edna_csrf.png",p_sab,height=5,width=5,units="in",dpi=300)
 
 
 #count bar
 
 point_bar <- map_points %>%
   filter(type != "Cold Seeps")%>%
   count(type) %>%
   mutate(type = reorder(type, n)) %>%
   ggplot(aes(x = n, y = type, fill = type)) +
   geom_col(width = 0.7, color = "grey20", linewidth = 0.3) +
   geom_text(aes(label = n), hjust = -0.3, size = 5.25) +
   scale_fill_manual(values = point_cols) +
   scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
   labs(x = "Number of sampling locations", y = NULL) +
   theme_bw() +
   theme(
     legend.position = "none",
     panel.grid.major.y = element_blank(),
     panel.grid.minor = element_blank(),
     axis.text = element_blank(),
     axis.title.x = element_text(
       margin = margin(t = 8),
       size = rel(1.5)
     ))
   

 ggsave("figures/paired_eDNA_counts.png",point_bar,height = 5, width=3.85, units="in",dpi=300)
  
 
 #Pemsik sites 
 
 map_points%>%
   st_intersection(
 mar_network%>%
   filter(SiteName_E == "Pemsɨk"))%>%length()
