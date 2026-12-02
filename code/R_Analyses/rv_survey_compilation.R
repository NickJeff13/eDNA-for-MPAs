#Assemble all RV survey datasets

#load libraries
library(tidyverse)
library(sf)
library(readxl)

#map projections
latlong <- "+init=epsg:4326 +proj=longlat +ellps=WGS84 +datum=WGS84 +no_defs +towgs84=0,0,0"
CanProj <- "+proj=lcc +lat_1=49 +lat_2=77 +lat_0=63.390675 +lon_0=-91.86666666666666 +x_0=6200000 +y_0=3000000 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs"

#load the RV survey data (cleaned up to 2025)
rv_data <- read.csv("c:/Users/stanleyr/Documents/GitHub/mar_atlas/data/rvdata_compiled.csv")%>%
           filter(YEAR %in% c(2020,2023,2024,2025))%>%
           mutate(id=paste(YEAR,SETNO,sep="-"))%>%
           distinct(id,.keep_all=TRUE)%>%
           rename(lat=MLAT,lon=MLONG)

#Load the 2020 He et al. samples. 
samples_2020 <- read.csv("data/2020RVsurvey/merged_edna_samples.csv")%>%
                rename(lon=longitude,lat=latitude)

#load 2023 paired sampling
  data_2023_meta <- read_xlsx("data/2023RVSurvey/Cartier/eDNA report CAR-2023-011 (2023-08-21).xlsx",skip=3)%>%
                    mutate(id=paste(Station,Set,sep="-"),
                           year=2023)%>%
                    filter(!grepl("blank",tolower(Sample_name)))%>%
                    distinct(id,.keep_all=TRUE)%>%
                    dplyr::select(id,year,Station,Set)
  
  samples_2023 <- read.csv("data/2023RVSurvey/Cartier/CAR-2023-011 event table (2023-08-21).csv")%>%
                  mutate(id=paste(Station,Set_Number,sep="-"),
                         year=2023)%>%
                  filter(INSTRUMENT != "RingNet",
                          id %in% data_2023_meta$id)%>%
                  rename(lon=MAX_LON,lat=MAX_LAT)
  
#load 2024 paired sampling
  data_2024_meta <- read_xlsx("data/2024CartierTrawlComparison/BIO bottle report CAR-2024-010 (2024-08-06).xlsx")%>%
                    filter(eDNA == "y")
  
  samples_2024 <- read.csv("data/2024CartierTrawlComparison/CAR-2024-010 event table (2024-08-06).csv")%>%
                  filter(grepl("CTD",INSTRUMENT),
                         Sample_Number %in% data_2024_meta$Set)%>%
                  mutate(year=2024)%>%
                  rename(lon=MAX_LON,lat=MAX_LAT)
              
#load the 2025 paired sampling
  samples_2025 <- read.csv("data/2025RVsurvey/2025RVsurvey_metadata_forGOTeDNA.csv")%>%
                  filter(grepl("CAR",SampleID))%>%
                  rename(lon=longitude,lat=latitude)
  
#load the 2026 paired sampling
  samples_2026 <- read.csv("data/2026RVsurvey/eDNA report CAR-2026-010 (2026-08-12).csv")%>%
                  filter(!grepl("blank",tolower(Sample_name)))%>%
                  distinct(Set,.keep_all=TRUE)%>%
                  rename(lon=Longitude,lat=Latitude,year=Year)%>%
                  filter(!is.na(lat)) #fix this once the RV data is loaded using Mar.datawrangling
          
  

  # 
  #bind it all together 
  rv_paired_samples <- rbind(samples_2020%>%dplyr::select(year,lon,lat),
                             samples_2023%>%dplyr::select(year,lon,lat),
                             samples_2024%>%dplyr::select(year,lon,lat),
                             samples_2025%>%dplyr::select(year,lon,lat),
                             samples_2026%>%dplyr::select(year,lon,lat))  
  
  write.csv(rv_paired_samples,"data/rv_survey_paired_samples_combined.csv",row.names=FALSE)
  
  #quick view of the plot
  rv_paired_samples_sf <- rv_paired_samples%>%
                          st_as_sf(coords=c("lon","lat"),crs=latlong)
  
  ggplot()+
    geom_sf(data=mar_network)+
    geom_sf(data=rv_paired_samples_sf,aes(fill=factor(year)),shape=21,size=1.5)+
    theme_bw()+labs(fill="year")+
    facet_wrap(~year)+
    theme(legend.position="none",strip.background = element_rect(fill="white"))
  
  
  
  #extra code 
  
  #one sample (set 100) missing coordinates - manualy enter the password instead of saving. 
  
  # cxn <- ROracle::dbConnect(DBI::dbDriver("Oracle"), "stanleyr", "homerun7", "PTRAN")
  # 
  # # 2. Extract data (first time will prompt for extraction)
  # get_data(db = 'rv', cxn = cxn)
  # 
  # # 3. filter the data
  # GSMISSIONS <- GSMISSIONS[GSMISSIONS$YEAR == 2026,]  # Recent years
  # self_filter()  # Apply filters to all related tables
  # 
  # # 4. Create analysis-ready dataset
  # my_data <- summarize_catches()
  