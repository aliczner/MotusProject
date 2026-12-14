# code for investigating spring migration phenology

library(dplyr)
library(lubridate)
library(ggplot2)
library(ggridges)
library(sf)
library(sfheaders)
library(spatstat.geom)
library(spatstat.explore)
library(terra)


fullData <- read.csv ("StationPairsFiltered.csv")

springData <- fullData %>% 
  filter(
    season == "Spring Migration",
  )
nrow(springData)

springTable <- springData %>%  
  mutate(
    tsEnd_dt = as_datetime(tsEnd_dt, tz = "GMT"),
    # merging georgian bay with lake huron so they are not separate. 
    subbasin = if_else(subbasin == "geo_bay", "lk_huron", subbasin)
  )
#=========================================================
# creating flight paths
#=========================================================

library(sfheaders)

flight_steps <- springTable %>%
  filter(flight_type != "incidence") %>%
  group_by(tagDeployID, flight_ID) %>%
  arrange(tsEnd_dt, .by_group = TRUE) %>%
  ungroup()

geoms <- lapply(seq_len(nrow(flight_steps)), function(i) {
  st_linestring(matrix(
    c(flight_steps$lon_previous[i], flight_steps$lon[i],
      flight_steps$lat_previous[i], flight_steps$lat[i]),
    ncol = 2
  ))
})
flight_lines <- st_sf(flight_steps, 
                      geometry = st_sfc(geoms, 
                                        crs = 4326))

flight_lines.pj <- st_transform(flight_lines, crs = 3978)

# Save the master file so it lives permanently in your project directory
st_write(flight_lines.pj, "flight_lines_projected.gpkg", delete_layer = TRUE)

#===========================================================
# creating a figure of search effort
# ======================================================
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(sf)
library(terra)
library(tidyterra)
library(cowplot)

# Defining the study area extent
bbox_wgs84 <- sf::st_bbox(c(xmin = -92.7, 
                            xmax = -72.9, 
                            ymin = 37, 
                            ymax = 49), 
                          crs = 4326)

# Getting the ESRI basemap for plotting
tiles <- maptiles::get_tiles(x = bbox_wgs84, 
                             provider = "Esri.WorldGrayCanvas", 
                             zoom = 8, 
                             crop = TRUE)
b <- sf::st_bbox(tiles)

# 1. Map (Panel A) 
spring_bubble_map <- ggplot() +
  tidyterra::geom_spatraster_rgb(data = tiles) +
  geom_sf(data = spring_station_coords, 
          aes(size = total_detections), 
          color = "#0F0E0E", 
          fill = "#5B1865", 
          alpha = 0.6, 
          shape = 21) +
  scale_size_continuous(
    range = c(1.2, 6),
    breaks = c(50, 150, 250),
    name = "Station detections"
  ) +
  coord_sf(
    crs = 4326, 
    xlim = c(b["xmin"], b["xmax"]), 
    ylim = c(b["ymin"], b["ymax"]), 
    expand = FALSE
  ) +
  annotate("text", x = b["xmin"] + 0.35, y = b["ymax"] - 0.35, 
           label = "A", fontface = "bold", size = 5, hjust = 0, vjust = 1) +
  labs(x = NULL, y = NULL) +
  theme_minimal() +
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.28, 0.99),
    legend.justification = c(0, 1),
    legend.direction = "horizontal",
    legend.title.position = "top",
    legend.background = element_rect(fill = alpha("white", 0.85), colour = "grey80", linewidth = 0.3),
    legend.margin = margin(3, 6, 3, 6),
    legend.title = element_text(size = 8, face = "bold"),
    legend.text  = element_text(size = 7.5),
    plot.margin  = margin(2, 2, 2, 2)
  )

# 2. Bottom panel: Tagging effort by Longitude (Panel B)
spring_tagging_lon <- ggplot(spring_tagging_plot_df, 
                             aes(x = x, y = num_tagged)) +
  geom_segment(aes(xend = x, y = 0, yend = num_tagged),
               color = "black", linewidth = 1.8) +
  scale_y_continuous(breaks = c(0, 200, 400), expand = expansion(mult = c(0, 0.08))) +
  coord_cartesian(xlim = unname(c(b["xmin"], b["xmax"])), expand = FALSE) +
  annotate("text", x = b["xmin"] + 0.35, y = Inf, 
           label = "B", fontface = "bold", size = 5, hjust = 0, vjust = 1.3) +
  labs(x = "Longitude", y = "Individuals\nTagged") +
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    plot.margin = margin(2, 2, 2, 2)
  )

# 3. Right panel: Tagging effort by Latitude (Panel C)
spring_tagging_lat <- ggplot(spring_tagging_plot_df, 
                             aes(x = num_tagged, y = y)) +
  geom_segment(aes(x = 0, xend = num_tagged, yend = y),
               color = "black", linewidth = 1.8) +
  scale_x_continuous(breaks = c(0, 200, 400), expand = expansion(mult = c(0, 0.08))) +
  coord_cartesian(ylim = unname(c(b["ymin"], b["ymax"])), expand = FALSE) +
  annotate("text", x = Inf, y = b["ymax"] - 0.35, 
           label = "C", fontface = "bold", size = 5, hjust = 1.3, vjust = 1) +
  labs(x = "Individuals\nTagged", y = NULL) +
  theme_minimal() +
  theme(
    panel.grid.minor = element_blank(),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank(),
    plot.margin  = margin(2, 2, 2, 2)
  )

# Align the left/right edges of A and B, and top/bottom edges of A and C
aligned_vert <- cowplot::align_plots(spring_bubble_map, spring_tagging_lon, align = "v", axis = "lr")
aligned_horz <- cowplot::align_plots(aligned_vert[[1]], spring_tagging_lat, align = "h", axis = "tb")

pA <- aligned_horz[[1]]
pB <- aligned_vert[[2]]
pC <- aligned_horz[[2]]

# 2. Measure exact map panel aspect ratio after axes/labels are accounted for
xlims <- c(b["xmin"], b["xmax"])
ylims <- c(b["ymin"], b["ymax"])
asp_map <- diff(ylims) / (diff(xlims) * cos(mean(ylims) * pi / 180))

# 3. Set canvas dimensions where the map panel fills 100% of its box
# Total width = 9.0 in; Panel C gets 1.5 in, map + y-axis gets 7.5 in
w <- 9.0
right_w <- 1.5
map_box_w <- w - right_w
# Map raster width is ~map_box_w minus ~0.55 in for latitude labels ("48°N")
map_raster_w <- map_box_w - 0.55
map_raster_h <- map_raster_w * asp_map
# Add ~0.35 in for longitude labels ("90°W") + 1.35 in for Panel B
bottom_h <- 1.35
h <- map_raster_h + 0.35 + bottom_h

# 4. Place aligned grobs with zero gap
spring_composite_figure <- ggdraw() +
  draw_grob(pA, x = 0, y = bottom_h / h, width = map_box_w / w, height = (h - bottom_h) / h) +
  draw_grob(pC, x = map_box_w / w, y = bottom_h / h, width = right_w / w, height = (h - bottom_h) / h) +
  draw_grob(pB, x = 0, y = 0, width = map_box_w / w, height = bottom_h / h)

ggsave("spring_composite.png", spring_composite_figure, width = w, height = h, dpi = 300, bg = "white")
ggsave("spring_composite.pdf", spring_composite_figure, width = w, height = h, dpi = 300, bg = "white")

# just search effort
flight_lines %>%
  select(lon, lon_previous, lon_tagSite) %>%
  pivot_longer(
    cols = c(lon, lon_previous, lon_tagSite),
    names_to = "longitude_type",
    values_to = "longitude"
  ) %>%
  mutate(
    longitude_type = case_match(
      longitude_type,
      "lon" ~ "Current Station",
      "lon_previous" ~ "Previous Station",
      "lon_tagSite" ~ "Tag Site"
    )
  ) %>%
  filter(!is.na(longitude) & longitude < 0) %>%
  ggplot(aes(x = longitude, 
             color = longitude_type, 
             fill = longitude_type)) +
  geom_density(alpha = 0.3, 
               linewidth = 0.9) +
  facet_wrap(~ longitude_type, 
             ncol = 1, 
             scales = "free_y") +
  scale_color_manual(values = c(
    "Current Station" = "#2b5c8f", 
    "Previous Station" = "#2d6a4f", 
    "Tag Site" = "#d95f02"
  )) +
  scale_fill_manual(values = c(
    "Current Station" = "#2b5c8f", 
    "Previous Station" = "#2d6a4f", 
    "Tag Site" = "#d95f02"
  )) +
  labs(
    title = "Longitude Distributions",
    x = "Longitude (°W)",
    y = "Density of Flights"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none", 
    strip.text = element_text(size = 11)
  )

#===============================================
# flight timing plot with actual flight time included
#==============================================

library(dplyr)
library(ggplot2)
library(lubridate)
library(sf)

# 1. Convert UTC timestamps to local Eastern clock time (America/Toronto) and centre on midnight
flight_timing_local <- flight_lines %>%
  st_drop_geometry() %>%
  filter(!is.na(MigrateTime), MigrateTime %in% c("diurnal", "mixed", "nocturnal")) %>%
  mutate(
    start_local   = with_tz(ymd_hms(tsStart_utc, tz = "UTC"), tzone = "America/Toronto"),
    sunset_local  = with_tz(ymd_hms(sunset_utc_current, tz = "UTC"), tzone = "America/Toronto"),
    sunrise_local = with_tz(ymd_hms(sunrise_utc_current, tz = "UTC"), tzone = "America/Toronto"),
    
    start_hr       = hour(start_local) + minute(start_local) / 60 + second(start_local) / 3600,
    clock_centered = ifelse(start_hr >= 12, start_hr - 24, start_hr),
    
    sunset_hr_raw  = hour(sunset_local) + minute(sunset_local) / 60 + second(sunset_local) / 3600,
    sunset_hr      = ifelse(sunset_hr_raw >= 12, sunset_hr_raw - 24, sunset_hr_raw),
    
    sunrise_hr_raw = hour(sunrise_local) + minute(sunrise_local) / 60 + second(sunrise_local) / 3600,
    sunrise_hr     = ifelse(sunrise_hr_raw >= 12, sunrise_hr_raw - 24, sunrise_hr_raw),
    
    MigrateTime = factor(MigrateTime,
                         levels = c("diurnal", "mixed", "nocturnal"),
                         labels = c("Diurnal", "Mixed", "Nocturnal")),
    season = factor(season, levels = c("Spring Migration", "Fall Migration"))
  ) %>%
  filter(!is.na(clock_centered), !is.na(season))

# 2. Build the plot object and store its recommended height (without saving yet)
make_timing_subset <- function(df, season_name, timing_group) {
  
  season_all <- df %>% filter(season == season_name)
  ss_early  <- quantile(season_all$sunset_hr, 0.05, na.rm = TRUE)
  ss_median <- median(season_all$sunset_hr, na.rm = TRUE)
  ss_late   <- quantile(season_all$sunset_hr, 0.95, na.rm = TRUE)
  
  sr_early  <- quantile(season_all$sunrise_hr, 0.05, na.rm = TRUE)
  sr_median <- median(season_all$sunrise_hr, na.rm = TRUE)
  sr_late   <- quantile(season_all$sunrise_hr, 0.95, na.rm = TRUE)
  
  sub_df <- season_all %>%
    filter(MigrateTime == timing_group) %>%
    group_by(species) %>%
    mutate(
      total_flights = n(),
      species_label = paste0(species, " (", total_flights, ")")
    ) %>%
    ungroup()
  
  n_species <- n_distinct(sub_df$species)
  if (n_species == 0) return(NULL)
  
  p <- ggplot(sub_df, aes(x = clock_centered, y = reorder(species_label, clock_centered, median))) +
    # Seasonal sunset-to-sunrise shift window (light) + core night (darker)
    annotate("rect", xmin = ss_early, xmax = sr_late, ymin = -Inf, ymax = Inf,
             fill = "#31263E", alpha = 0.07) +
    annotate("rect", xmin = ss_late, xmax = sr_early, ymin = -Inf, ymax = Inf,
             fill = "#31263E", alpha = 0.14) +
    geom_vline(xintercept = c(ss_median, sr_median),
               linetype = "dashed", color = "#ECA72C", linewidth = 0.8) +
    # Raw points only (with slight vertical jitter so overlapping flights separate)
    geom_jitter(aes(color = diel_period), height = 0.2, width = 0, alpha = 0.7, size = 1.8) +
    scale_color_manual(
      values = c("daylight" = "#ECA72C", "night" = "#31263E"),
      labels = c("daylight" = "Daylight", "night" = "Night"),
      name = "Diel Period"
    ) +
    scale_x_continuous(
      limits = c(-12, 12),
      breaks = seq(-12, 12, by = 3),
      labels = c("12:00", "15:00", "18:00", "21:00", "00:00", "03:00", "06:00", "09:00", "12:00"),
      expand = c(0.01, 0.01)
    ) +
    labs(
      title = paste0(season_name, " - ", timing_group),
      x = "Local Time (Eastern Time)",
      y = NULL
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", size = 12),
      legend.position = "bottom",
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(size = 9)
    )
  
  attr(p, "rec_height") <- max(3.2, n_species * 0.28 + 1.4)
  return(p)
}
  

# 3. Generate all 6 plots in memory
spring_diurnal   <- make_timing_subset(flight_timing_local, "Spring Migration", "Diurnal")
spring_mixed     <- make_timing_subset(flight_timing_local, "Spring Migration", "Mixed")
spring_nocturnal <- make_timing_subset(flight_timing_local, "Spring Migration", "Nocturnal")

fall_diurnal     <- make_timing_subset(flight_timing_local, "Fall Migration",   "Diurnal")
fall_mixed       <- make_timing_subset(flight_timing_local, "Fall Migration",   "Mixed")
fall_nocturnal   <- make_timing_subset(flight_timing_local, "Fall Migration",   "Nocturnal")

# 4. Preview each plot in RStudio (use the blue arrows in the Plots pane to flip between them)
spring_diurnal
spring_mixed
spring_nocturnal
fall_diurnal
fall_mixed
fall_nocturnal

# 5. Save plots once 
plots_to_save <- list(
  spring_timing_diurnal   = spring_diurnal,
  spring_timing_mixed     = spring_mixed,
  spring_timing_nocturnal = spring_nocturnal
)

for (fname in names(plots_to_save)) {
  p <- plots_to_save[[fname]]
  if (!is.null(p)) {
    h <- attr(p, "rec_height")
    ggsave(paste0(fname, ".png"), p, width = 8, height = h, dpi = 300, bg = "white")
    ggsave(paste0(fname, ".pdf"), p, width = 8, height = h, dpi = 300, bg = "white")
  }
}

#================================================
# checking flight timing
#================================================

flight_time_summary <- flight_lines %>%
  group_by(MigrateTime, species, diel_period) %>%
  summarise(n = n(), .groups = "drop") %>%
  group_by(MigrateTime, species) %>%
  mutate(
    total_flights = sum(n),
    percentage = (n / total_flights) * 100,
    species_label = paste0(species, " (", total_flights, ")")
  ) %>%
  ungroup()

library(ggplot2)

# diurnal barplot
plot_diurnal <- flight_time_summary %>%
  filter(MigrateTime == "diurnal") %>%
  ggplot(aes(x = reorder(species_label, percentage), 
             y = percentage, 
             fill = diel_period)) +
  geom_col(position = "stack") +
  coord_flip() +
  scale_fill_manual (
    values = c (
      "daylight" = "#ECA72C",
      "night" = "#31263E"
    )) +
  labs(
    title = "Diurnal",
    x = "",
    y = "Percentage of Flights (%)",
    fill = "Diel Period"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom"
  )

# Mixed  Plot
plot_mixed <- flight_time_summary %>%
  filter(MigrateTime == "mixed") %>%
  ggplot(aes(x = reorder(species_label, percentage), 
             y = percentage, 
             fill = diel_period)) +
  geom_col(position = "stack") +
  coord_flip() +
  scale_fill_manual (
    values = c (
      "daylight" = "#ECA72C",
      "night" = "#31263E"
    )) +
  labs(
    title = "Mixed",
    x = "",
    y = "Percentage of Flights (%)",
    fill = "Diel Period"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom"
  )

# nocturnal
plot_nocturnal <- flight_time_summary %>%
  filter(MigrateTime == "nocturnal") %>%
  ggplot(aes(x = reorder(species_label, percentage), 
             y = percentage, 
             fill = diel_period)) +
  geom_col(position = "stack") +
  coord_flip() +
  scale_fill_manual (
    values = c (
      "daylight" = "#ECA72C",
      "night" = "#31263E"
    )) +
  labs(
    title = "Nocturnal",
    x = "",
    y = "Percentage of Flights (%)",
    fill = "Diel Period"
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom"
  )

#==============================================================
# partitioning night flights for nocturnal migrants
#==============================================================
# If the flight starts in the morning  its true starting sunset 
# was actually on the previous calendar day (- 1 day).
# Otherwise, it belongs to the sunset of the current calendar day.

spring.noc.birds <- flight_lines %>%  
  filter(MigrateTime == "nocturnal",
         Animal == "Bird")

spring_noc_bird.pj <- st_transform(spring.noc.birds, crs = 3978)

# Save it
st_write(spring_noc_bird.pj, 
         "flight_noc_bird_projected.gpkg", 
         delete_layer = TRUE)


### nocturnal take off
noc.takeoff <- flight_lines %>%  
  filter(MigrateTime == "nocturnal",
         Animal == "Bird") %>%  
  mutate(
    start_time = ymd_hms(tsStart_dt),
    sunset_time_dt = ymd_hms(sunset_utc_previous),
    true_sunset = if_else(
      hour(start_time) < 12, 
      sunset_time_dt - days(1), 
      sunset_time_dt
    ),
    
    # Calculate continuous positive hours
    hours_since_sunset = as.numeric(difftime(start_time, 
                                             true_sunset, 
                                             units = "hours"))
  ) %>%
  # Filter for flights starting between 0 and 2 hours after sunset
  filter(
    between(hours_since_sunset, -0.5, 2)
  )

### nocturnal landing

noc.landing <- flight_lines %>%  
  filter(
    MigrateTime == "nocturnal",
    Animal == "Bird") %>%  
  mutate(
    end_time = ymd_hms(tsEnd_dt),
    sunrise_time_dt = ymd_hms(sunrise_utc_previous),
    
    sunrise_raw_diff = as.numeric(difftime(end_time, 
                                           sunrise_time_dt, 
                                           units = "hours")),
    true_sunrise = case_when(
      sunrise_raw_diff > 12  ~ sunrise_time_dt + days(1),
      sunrise_raw_diff < -12 ~ sunrise_time_dt - days(1),
      TRUE                   ~ sunrise_time_dt
    ),
  
  # Calculate hours relative to sunrise (negative means before sunrise) 
  hours_relative_to_sunrise = as.numeric(difftime(end_time, 
                                                  true_sunrise, 
                                                  units = "hours"))
) %>%

  filter(
    between(hours_relative_to_sunrise, -4, 0.5)
  )



#==================================================================
# Multispecies Line Kernel Density Estimation Overlay All Birds
#===================================================================
library(terra)
library(sf)
library(dplyr)
library(purrr)
library(mapview)
library(stringr)
library(spatstat.geom)
library(spatstat.explore)

# create a blank template of 2.5 km for the region
regionTemplate <- rast(ext(flight_lines.pj), 
                       resolution = 2500, 
                       crs = st_crs(flight_lines.pj)$wkt)


#creating flight lines density
flight_lines.pj <- st_transform(flight_lines, crs = 3978)

Bird_lines.pj <- flight_lines.pj %>%
  filter (
    Animal == "Bird"
  )

st_write(Bird_lines.pj, 
         "Bird_lines.pj.gpkg", 
         delete_layer = TRUE)

# get the list of species to loop through
species_list <- unique(Bird_lines.pj$species)

# loop through the species to create the rasters
species_rasters <- lapply(species_list, 
                          function(sp_name) {
  
  df_sp <- Bird_lines.pj %>% 
    filter(species == sp_name)
  
  flightsRast <- rasterize(vect(df_sp), 
                           regionTemplate, 
                           field = 1, 
                           fun = "sum", 
                           background = 0)
  
  #this is for the smoothing window
  weightMatrix <- focalMat(flightsRast, 
                           d = 5000, 
                           type = "Gauss") 
  kdeSurface <- focal(flightsRast, 
                      w = weightMatrix, 
                      fun = sum, 
                      na.rm = TRUE)
  
  return(kdeSurface)
})

names(species_rasters) <- species_list

# stack each sp raster and sum for the final mapping
stack_bird <- rast(species_rasters)
bird_cooccurrence <- app(stack_bird, 
                            fun = sum, 
                            na.rm = TRUE)

# adding log transformation for mapping
bird_cooccurrence_log <- app(bird_cooccurrence, 
                                fun = function(x) { log1p(x) })

writeRaster(stack_bird,
            "LKDEBirdRasterStack.tif",
            overwrite = TRUE)

mapview(bird_cooccurrence_log,
        col.regions = viridis::inferno(256),
        na.color = "transparent",
        layer.name = "Core migratory areas")

#==================================================================
# Multispecies Line Kernel Density Estimation Overlay Nocturnal Migrant Birds
#===================================================================
library(terra)
library(sf)
library(dplyr)
library(purrr)
library(mapview)
library(stringr)
library(spatstat.geom)
library(spatstat.explore)

#creating flight lines density
flight_noc_bird.pj <- st_transform(flight_lines, crs = 3978) %>% 
  filter (
    MigrateTime == "nocturnal",
    Animal == "Bird"
  )


# create a blank template of 2.5 km for the region
regionTemplate <- rast(ext(flight_noc_bird.pj), 
                       resolution = 2500, 
                       crs = st_crs(flight_noc_bird.pj)$wkt)

st_write(flight_noc_bird.pj, 
         "flight_noc_bird.pj.gpkg", 
         delete_layer = TRUE)

# get the list of species to loop through
species_list <- unique(flight_noc_bird.pj$species)

# loop through the species to create the rasters
species_rasters <- lapply(species_list, 
                          function(sp_name) {
                            
                            df_sp <- flight_noc_bird.pj %>% 
                              filter(species == sp_name)
                            
                            flightsRast <- rasterize(vect(df_sp), 
                                                     regionTemplate, 
                                                     field = 1, 
                                                     fun = "sum", 
                                                     background = 0)
                            
                            #this is for the smoothing window
                            weightMatrix <- focalMat(flightsRast, 
                                                     d = 5000, 
                                                     type = "Gauss") 
                            kdeSurface <- focal(flightsRast, 
                                                w = weightMatrix, 
                                                fun = sum, 
                                                na.rm = TRUE)
                            
                            return(kdeSurface)
                          })

names(species_rasters) <- species_list

# stack each sp raster and sum for the final mapping
stack_noc_bird <- rast(species_rasters)
bird_noc_cooccurrence <- app(stack_noc_bird, 
                         fun = sum, 
                         na.rm = TRUE)

# adding log transformation for mapping
bird_noc_cooccurrence_log <- app(bird_noc_cooccurrence, 
                             fun = function(x) { log1p(x) })

writeRaster(stack_noc_bird,
            "LKDEBirdNocRasterStack.tif",
            overwrite = TRUE)

mapview(bird_noc_cooccurrence_log,
        col.regions = viridis::inferno(256),
        na.color = "transparent",
        layer.name = "Core migratory areas")

#==================================================================
# Multispecies Line Kernel Density Estimation Overlay Nocturnal Takeoff
#===================================================================
library(terra)
library(sf)
library(dplyr)
library(purrr)
library(mapview)
library(stringr)
library(spatstat.geom)
library(spatstat.explore)

#creating flight lines density
flight_noc_takeoff.pj <- st_transform(noc.takeoff, 
                                      crs = 3978) 


# create a blank template of 2.5 km for the region
regionTemplate <- rast(ext(flight_noc_takeoff.pj), 
                       resolution = 2500, 
                       crs = st_crs(flight_noc_takeoff.pj)$wkt)

st_write(flight_noc_takeoff.pj, 
         "flight_noc_takeoff.pj.gpkg", 
         delete_layer = TRUE)

# get the list of species to loop through
species_list <- unique(flight_noc_takeoff.pj$species)

# loop through the species to create the rasters
species_rasters <- lapply(species_list, 
                          function(sp_name) {
                            
                            df_sp <- flight_noc_takeoff.pj %>% 
                              filter(species == sp_name)
                            
                            flightsRast <- rasterize(vect(df_sp), 
                                                     regionTemplate, 
                                                     field = 1, 
                                                     fun = "sum", 
                                                     background = 0)
                            
                            #this is for the smoothing window
                            weightMatrix <- focalMat(flightsRast, 
                                                     d = 5000, 
                                                     type = "Gauss") 
                            kdeSurface <- focal(flightsRast, 
                                                w = weightMatrix, 
                                                fun = sum, 
                                                na.rm = TRUE)
                            
                            return(kdeSurface)
                          })

names(species_rasters) <- species_list

# stack each sp raster and sum for the final mapping
stack_noc_bird_takeoff <- rast(species_rasters)
bird_noc_takeoff_cooccurrence <- app(stack_noc_bird_takeoff, 
                             fun = sum, 
                             na.rm = TRUE)

# adding log transformation for mapping
bird_noc_takeoff_cooccurrence_log <- app(bird_noc_takeoff_cooccurrence, 
                                 fun = function(x) { log1p(x) })

writeRaster(stack_noc_bird_takeoff,
            "LKDEBirdNocTakeoffRasterStack.tif",
            overwrite = TRUE)

mapview(bird_noc_takeoff_cooccurrence_log,
        col.regions = viridis::inferno(256),
        na.color = "transparent",
        layer.name = "Core migratory areas")



#==================================================================
# Multispecies Line Kernel Density Estimation Overlay Nocturnal Landing
#===================================================================
library(terra)
library(sf)
library(dplyr)
library(purrr)
library(mapview)
library(stringr)
library(spatstat.geom)
library(spatstat.explore)

#creating flight lines density
flight_noc_land.pj <- st_transform(noc.landing, 
                                      crs = 3978) 


# create a blank template of 2.5 km for the region
regionTemplate <- rast(ext(flight_noc_land.pj), 
                       resolution = 2500, 
                       crs = st_crs(flight_noc_land.pj)$wkt)

st_write(flight_noc_land.pj, 
         "flight_noc_land.pj.gpkg", 
         delete_layer = TRUE)

# get the list of species to loop through
species_list <- unique(flight_noc_land.pj$species)

# loop through the species to create the rasters
species_rasters <- lapply(species_list, 
                          function(sp_name) {
                            
                            df_sp <- flight_noc_land.pj %>% 
                              filter(species == sp_name)
                            
                            flightsRast <- rasterize(vect(df_sp), 
                                                     regionTemplate, 
                                                     field = 1, 
                                                     fun = "sum", 
                                                     background = 0)
                            
                            #this is for the smoothing window
                            weightMatrix <- focalMat(flightsRast, 
                                                     d = 5000, 
                                                     type = "Gauss") 
                            kdeSurface <- focal(flightsRast, 
                                                w = weightMatrix, 
                                                fun = sum, 
                                                na.rm = TRUE)
                            
                            return(kdeSurface)
                          })

names(species_rasters) <- species_list

# stack each sp raster and sum for the final mapping
stack_noc_bird_land <- rast(species_rasters)
bird_noc_land_cooccurrence <- app(stack_noc_bird_land, 
                                     fun = sum, 
                                     na.rm = TRUE)

# adding log transformation for mapping
bird_noc_land_cooccurrence_log <- app(bird_noc_land_cooccurrence, 
                                         fun = function(x) { log1p(x) })

writeRaster(stack_noc_bird_land,
            "LKDEBirdNocLandRasterStack.tif",
            overwrite = TRUE)

mapview(bird_noc_land_cooccurrence_log,
        col.regions = viridis::inferno(256),
        na.color = "transparent",
        layer.name = "Core migratory areas")

#==================================================================
# Multispecies Line Kernel Density Estimation Overlay diurnal birds
#===================================================================
library(terra)
library(sf)
library(dplyr)
library(purrr)
library(mapview)
library(stringr)
library(spatstat.geom)
library(spatstat.explore)

day_birds.pj <- flight_lines.pj %>%
  filter (
    Animal == "Bird",
    MigrateTime == "diurnal"
    
  )

# create a blank template of 2.5 km for the region
regionTemplate <- rast(ext(day_birds.pj), 
                       resolution = 2500, 
                       crs = st_crs(day_birds.pj)$wkt)

st_write(day_birds.pj, 
         "day_birds.pj.gpkg", 
         delete_layer = TRUE)

# get the list of species to loop through
species_list <- unique(day_birds.pj$species)

# loop through the species to create the rasters
species_rasters <- lapply(species_list, 
                          function(sp_name) {
                            
                            df_sp <- day_birds.pj %>% 
                              filter(species == sp_name)
                            
                            flightsRast <- rasterize(vect(df_sp), 
                                                     regionTemplate, 
                                                     field = 1, 
                                                     fun = "sum", 
                                                     background = 0)
                            
                            #this is for the smoothing window
                            weightMatrix <- focalMat(flightsRast, 
                                                     d = 5000, 
                                                     type = "Gauss") 
                            kdeSurface <- focal(flightsRast, 
                                                w = weightMatrix, 
                                                fun = sum, 
                                                na.rm = TRUE)
                            
                            return(kdeSurface)
                          })

names(species_rasters) <- species_list

# stack each sp raster and sum for the final mapping
stack_day_birds <- rast(species_rasters)
bird_day_cooccurrence <- app(stack_day_birds, 
                                  fun = sum, 
                                  na.rm = TRUE)

# adding log transformation for mapping
bird_day_cooccurrence_log <- app(bird_cooccurrence, 
                                      fun = function(x) { log1p(x) })

writeRaster(stack_day_birds,
            "LKDEBirdDayRasterStack.tif",
            overwrite = TRUE)

mapview(bird_day_cooccurrence_log,
        col.regions = viridis::inferno(256),
        na.color = "transparent",
        layer.name = "Core migratory areas")

#======================================================================
# Multispecies Line Kernel Density Estimation Overlay bats
#======================================================================
library(terra)
library(sf)
library(dplyr)
library(purrr)
library(mapview)
library(stringr)
library(spatstat.geom)
library(spatstat.explore)

all_bats.pj <- flight_lines.pj %>%
  filter (
    Animal == "Bat"
  )

# create a blank template of 2.5 km for the region
regionTemplate <- rast(ext(all_bats.pj), 
                       resolution = 2500, 
                       crs = st_crs(all_bats.pj)$wkt)

st_write(all_bats.pj, 
         "all_bats.pj.gpkg", 
         delete_layer = TRUE)

# get the list of species to loop through
species_list <- unique(all_bats.pj$species)

# loop through the species to create the rasters
species_rasters <- lapply(species_list, 
                          function(sp_name) {
                            
                            df_sp <- all_bats.pj %>% 
                              filter(species == sp_name)
                            
                            flightsRast <- rasterize(vect(df_sp), 
                                                     regionTemplate, 
                                                     field = 1, 
                                                     fun = "sum", 
                                                     background = 0)
                            
                            #this is for the smoothing window
                            weightMatrix <- focalMat(flightsRast, 
                                                     d = 5000, 
                                                     type = "Gauss") 
                            kdeSurface <- focal(flightsRast, 
                                                w = weightMatrix, 
                                                fun = sum, 
                                                na.rm = TRUE)
                            
                            return(kdeSurface)
                          })

names(species_rasters) <- species_list

# stack each sp raster and sum for the final mapping
stack_bats <- rast(species_rasters)
bats_cooccurrence <- app(stack_bats, 
                             fun = sum, 
                             na.rm = TRUE)

# adding log transformation for mapping
bats_cooccurrence_log <- app(bats_cooccurrence, 
                                 fun = function(x) { log1p(x) })

writeRaster(stack_bats,
            "LKDEBatsRasterStack.tif",
            overwrite = TRUE)

mapview(bats_cooccurrence_log,
        col.regions = viridis::inferno(256),
        na.color = "transparent",
        layer.name = "Core migratory areas")


#==========================================================
# creating effort corrected LKDE
#==========================================================

springNoc <- rast ("LKDEBirdNocRasterStack.tif")
springTake <- rast( "LKDEBirdNocTakeoffRasterStack.tif")
springLand <- rast("LKDEBirdNocLandRasterStack.tif")
springDay <- rast( "LKDEBirdDayRasterStack.tif")
springBat <- rast("LKDEBatsRasterStack.tif")

biasRaster <- rast("biasRaster.tif")

bias_aligned <- resample(biasRaster, 
                         springNoc, 
                         method = "bilinear")

springNocCorrected <- springNoc/bias_aligned
springTakeCorrected
springLandCorrected
springDayCorrected
springBatCorrected 