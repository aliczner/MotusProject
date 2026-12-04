## landcover comparisons for take off and landing locations

library(sf)
library(terra)
library(dplyr)
library(lwgeom)


# extract the current (end) GPS point from a flight sf object
get_end_points <- function(flight_sf, season_label, behaviour_label) {
  # Grab the exact end (current) vertex of each LINESTRING
  end_pts <- st_endpoint(flight_sf)
  
  pts_sf <- st_sf(
    flight_sf %>% st_drop_geometry(),
    geometry = end_pts
  ) %>%
    mutate(
      season    = season_label,
      behaviour = behaviour_label
    )
  
  return(pts_sf)
}

all_events <- bind_rows(
  get_end_points(flight_noc_takeoff.pj,"Spring","Takeoff"),
  get_end_points(flight_noc_land.pj,"Spring", "Landing"),
  get_end_points(fall_noc_takeoff.pj,"Fall", "Takeoff"),
  get_end_points(fall_noc_land.pj, "Fall", "Landing")
)

#=============================================================
# getting the landcover from modis

library(MODISTools)
library(sf)
library(dplyr)
library(purrr)
library(tidyr)

# Extract WGS84 lat/lon (
pts_wgs84 <- st_transform(all_events, 4326)
coords    <- st_coordinates(pts_wgs84)

all_events <- all_events %>%
  mutate(
    lon = coords[, 1],
    lat = coords[, 2]
  )

# unique station-year 
unique_station_years <- all_events %>%
  st_drop_geometry() %>%
  mutate(
    modis_yr   = pmin(year_end, 2025),
    start_date = paste0(modis_yr, "-01-01"),
    end_date   = paste0(modis_yr, "-12-31")
  ) %>%
  distinct(stationID, modis_yr, lat, lon, start_date, end_date)

# Extraction function for landcover with tryCatch and progress counter
n_total <- nrow(unique_station_years)
counter <- 0

extract_modis_landcover <- function(lat, lon, start_date, end_date) {
  counter <<- counter + 1
  if (counter %% 25 == 0 || counter == 1) {
    message(sprintf("Querying %d / %d...", counter, n_total))
  }
  
  tryCatch({
    mt_subset(
      product  = "MCD12Q1",
      lat      = lat,
      lon      = lon,
      band     = "LC_Type1",
      start    = start_date,
      end      = end_date,
      km_lr    = 0,
      km_ab    = 0,
      progress = FALSE
    )
  }, error = function(e) {
    return(NULL)
  })
}

# Run pmap across unique station-years and unnest the MODIS results
station_modis <- unique_station_years %>%
  mutate(
    modis_result = pmap(
      list(
        lat        = lat,
        lon        = lon,
        start_date = start_date,
        end_date   = end_date
      ),
      extract_modis_landcover
    )
  ) %>%
  tidyr::unnest(modis_result) %>%
  dplyr::select(stationID, modis_yr, value)

# Collapse to strictly 1 value per stationID + modis_yr
station_modis_unique <- station_modis %>%
  group_by(stationID, modis_yr) %>%
  summarise(
    value = as.integer(names(sort(table(value), decreasing = TRUE))[1]),
    .groups = "drop"
  )

# 6. Lookup table for landcover classes
landLookup <- tibble(
  value = 1:17,
  landcover = c(
    "Evergreen Needleleaf Forest", "Evergreen Broadleaf Forest",
    "Deciduous Needleleaf Forest", "Deciduous Broadleaf Forest",
    "Mixed Forests", "Closed Shrublands", "Open Shrublands",
    "Woody Savannas", "Savannas", "Grasslands", "Permanent Wetlands",
    "Croplands", "Urban and Built-up", "Cropland/Natural Vegetation Mosaic",
    "Snow and Ice", "Barren", "Water Bodies"
  )
)

#Join landcover classes back 
events_with_lc <- all_events %>%
  mutate(modis_yr = pmin(year_end, 2025)) %>%
  left_join(
    station_modis_unique,
    by = c("stationID", "modis_yr"),
    relationship = "many-to-one"
  ) %>%
  left_join(landLookup, by = "value")

# double check row count
nrow(events_with_lc) == nrow(all_events)
table(events_with_lc$AnimalType, events_with_lc$season, events_with_lc$behaviour, useNA = "ifany")

#=============================================================
### testing if there is a difference among landcover classes
#=============================================================

library(sf)
library(dplyr)
library(purrr)
library(MODISTools)

#=====================================================
#getting the landcover data

events_with_lc <- readRDS("events_with_lc.rds")
fullData <- read.csv("StationPairsFiltered.csv")

# find any stations not in event with lc
all_stations <- bind_rows(
  fullData %>% select(stationID, lat, lon, year = year_end),
  fullData %>% select(stationID = previousStationID, lat = lat_previous, lon = lon_previous, year = year_start)
) %>%
  filter(!is.na(stationID), !is.na(lat), !is.na(lon)) %>%
  mutate(modis_yr = pmin(year, 2025)) %>%
  distinct(stationID, modis_yr, .keep_all = TRUE)

existing_modis <- events_with_lc %>%
  st_drop_geometry() %>%
  distinct(stationID, modis_yr, value, landcover)

missing_stations <- all_stations %>%
  anti_join(existing_modis, by = c("stationID", "modis_yr"))

# Collapse to 1 single-year query per unique stationID 
unique_locs <- missing_stations %>%
  group_by(stationID) %>%
  summarise(
    lat    = first(lat),
    lon    = first(lon),
    med_yr = as.integer(median(modis_yr)),
    .groups = "drop"
  )

# give live updates
dir.create("modis_station_cache", showWarnings = FALSE)
n_locs <- nrow(unique_locs)

for (i in seq_len(n_locs)) {
  st_id <- unique_locs$stationID[i]
  cache_file <- file.path("modis_station_cache", paste0("st_", st_id, ".rds"))
  
  if (file.exists(cache_file)) next
  
  cat(sprintf("\rStation %d / %d (ID: %s)   ", i, n_locs, st_id))
  flush.console()
  
  res <- tryCatch({
    mt_subset(
      product  = "MCD12Q1",
      lat      = unique_locs$lat[i],
      lon      = unique_locs$lon[i],
      band     = "LC_Type1",
      start    = paste0(unique_locs$med_yr[i], "-01-01"),
      end      = paste0(unique_locs$med_yr[i], "-12-31"),
      km_lr    = 0,
      km_ab    = 0,
      progress = FALSE
    )
  }, error = function(e) NULL)
  
  if (!is.null(res) && nrow(res) > 0) {
    saveRDS(res, cache_file)
  }
}

#  Combine  results and join back to all missing station-years
full_lookup <- tibble(
  value = 1:17,
  landcover = c(
    "Evergreen Needleleaf Forest", "Evergreen Broadleaf Forest",
    "Deciduous Needleleaf Forest", "Deciduous Broadleaf Forest",
    "Mixed Forests", "Closed Shrublands", "Open Shrublands",
    "Woody Savannas", "Savannas", "Grasslands", "Permanent Wetlands",
    "Croplands", "Urban and Built-up", "Cropland/Natural Vegetation Mosaic",
    "Snow and Ice", "Barren", "Water Bodies"
  )
)

cached_files <- list.files("modis_station_cache", pattern = "\\.rds$", full.names = TRUE)

station_lc <- map_dfr(cached_files, function(f) {
  df <- readRDS(f)
  st_id <- as.numeric(gsub("^st_|\\.rds$", "", basename(f)))
  tibble(
    stationID = st_id,
    value     = as.integer(names(sort(table(df$value), decreasing = TRUE))[1])
  )
}) %>%
  left_join(full_lookup, by = "value")

new_modis <- missing_stations %>%
  select(stationID, modis_yr) %>%
  inner_join(station_lc, by = "stationID")

available_stations <- bind_rows(existing_modis, new_modis) %>%
  distinct(stationID, modis_yr, value, landcover)

saveRDS(available_stations, "available_stations_lc.rds")
message("\nDone! Saved ", nrow(available_stations), " available station-years.")

#=================================================
# prepare for analysis

library(sf)
library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(car)
library(emmeans)

events_with_lc <- readRDS("events_with_lc.rds")
available_stations <- readRDS("available_stations_lc.rds")

# Available habitat proportions across all  station
avail_df <- available_stations %>%
  filter(!is.na(landcover)) %>%
  distinct(stationID, modis_yr, landcover) %>%
  count(landcover, name = "n_avail") %>%
  mutate(pi_avail = n_avail / sum(n_avail))

# exclude singleton Cuckoo n = 1
df_used <- events_with_lc %>%
  st_drop_geometry() %>%
  filter(!AnimalType %in% c("Cuckoo", "Water Bird"), !is.na(landcover))

#=================================================
# RSF GLMM

# Load data
events_with_lc <- readRDS("events_with_lc.rds")
available_stations <- readRDS("available_stations_lc.rds")

# exclude Cuckoo n=1 and Water Bird n=15 
df_used <- events_with_lc %>%
  st_drop_geometry() %>%
  filter(!AnimalType %in% c("Cuckoo", "Water Bird"), !is.na(landcover))

# Keep landcover classes with enough events (>= 15 total) 
keep_lc <- df_used %>%
  count(landcover) %>%
  filter(n >= 15) %>%
  pull(landcover)

df_used <- df_used %>%
  filter(landcover %in% keep_lc)

# available landcover data
avail_pool <- available_stations %>%
  filter(landcover %in% keep_lc) %>%
  distinct(stationID, modis_yr, landcover)

rsf_used <- df_used %>%
  select(tagDeployID, modis_yr, season, behaviour, AnimalType, landcover) %>%
  mutate(used = 1L)

set.seed(42)
rsf_avail <- rsf_used %>%
  select(tagDeployID, modis_yr, season, behaviour, AnimalType) %>%
  slice(rep(seq_len(n()), each = 10)) %>%
  group_by(modis_yr) %>%
  mutate(
    landcover = sample(
      avail_pool$landcover[avail_pool$modis_yr == cur_group()$modis_yr],
      size    = n(),
      replace = TRUE
    )
  ) %>%
  ungroup() %>%
  mutate(used = 0L)

rsf_data <- bind_rows(rsf_used, rsf_avail) %>%
  mutate(
    season = factor(season, levels = c("Spring", "Fall")),
    behaviour  = factor(behaviour, levels = c("Takeoff", "Landing")),
    AnimalType = relevel(factor(AnimalType), ref = "Songbird"),
    landcover = relevel(factor(landcover), ref = "Croplands"),
    tagDeployID = factor(tagDeployID)
  )

# RSF GLMM testing landcover selection and all interactions
rsf_mod <- glmer(
  used ~ landcover * season +
    landcover * behaviour +
    landcover * AnimalType +
    landcover:season:behaviour +
    (1 | tagDeployID),
  data    = rsf_data,
  family  = binomial(link = "logit"),
  control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))
)

#hypothesis tests (Type II Wald Chi-Square table)
anova_res <- car::Anova(rsf_mod, type = "II")
print(anova_res)

#=========================================
# posthoc contrast 1: spring v. fall in each landcover and behaviour

library(emmeans)
library(dplyr)
library(ggplot2)

# Increase emmeans reference grid limit 
emm_options(rg.limit = 50000)

emm_sb <- emmeans(rsf_mod, ~ season | landcover * behaviour)
season_pairs <- contrast(emm_sb, method = "pairwise") %>%
  summary(infer = TRUE) %>%
  as.data.frame() %>%
  filter(p.value < 0.05)

print(season_pairs %>% 
        select(landcover, behaviour, estimate, SE, z.ratio, p.value))
#positive value = stronger selection in spring than fall

# ==============================================================================
# Posthoc 2 takeoff v land in each landcover x season

emm_bs <- emmeans(rsf_mod, ~ behaviour | landcover * season)
behav_pairs <- contrast(emm_bs, method = "pairwise") %>%
  summary(infer = TRUE) %>%
  as.data.frame() %>%
  filter(p.value < 0.05)

print(behav_pairs %>% select(landcover, season, estimate, SE, z.ratio, p.value))
#positive = higher selection in takeoff

# ==============================================================================
# posthoc 3 animal type differences within each landcover

emm_guild <- emmeans(rsf_mod, ~ AnimalType | landcover)
guild_pairs <- contrast(emm_guild, 
                        method = "pairwise",
                        adjust = "tukey") %>%
  summary(infer = TRUE) %>%
  as.data.frame() %>%
  filter(p.value < 0.05)


print(guild_pairs %>% 
        select(landcover, contrast, estimate, SE, z.ratio, p.value))

# Save all post-hoc tables
write.csv(as.data.frame(summary(contrast(emm_sb, 
                                         "pairwise"), 
                                infer = TRUE)), 
          "posthoc_season_shifts.csv", 
          row.names = FALSE)
write.csv(as.data.frame(summary(contrast(emm_bs, 
                                         "pairwise"), 
                                infer = TRUE)), 
          "posthoc_behaviour_shifts.csv", 
          row.names = FALSE)
write.csv(as.data.frame(summary(contrast(emm_guild, 
                                         "pairwise", 
                                         adjust = "tukey"), 
                                infer = TRUE)), 
          "posthoc_guild_differences.csv", 
          row.names = FALSE)

#==========================================================
#making the landcover plot

library(emmeans)
library(dplyr)
library(tidyr)
library(ggplot2)

emm_options(rg.limit = 50000)

# Countused per combination so n = 0 cells will be blanked out
used_counts <- rsf_used %>%
  count(landcover, season, 
        behaviour, 
        AnimalType, 
        name = "n_used")

# Extract model predictions and blank out n = 0 cells
pred_df <- emmeans(rsf_mod, ~ landcover * season * behaviour * AnimalType) %>%
  summary(infer = TRUE) %>%
  as.data.frame() %>%
  left_join(used_counts, by = c("landcover", "season", "behaviour", "AnimalType")) %>%
  mutate(
    n_used        = replace_na(n_used, 0L),
    rel_selection = ifelse(n_used == 0, NA_real_, emmean - log(0.1)),
    ci_low        = ifelse(n_used == 0, NA_real_, asymp.LCL - log(0.1)),
    ci_high       = ifelse(n_used == 0, NA_real_, asymp.UCL - log(0.1)),
    sig_vs_avail  = case_when(
      is.na(rel_selection) ~ NA_character_,
      ci_low > 0           ~ "Selected (> Availability)",
      ci_high < 0          ~ "Avoided (< Availability)",
      TRUE                 ~ "Not Significant"
    ),
    sig_vs_avail = factor(
      sig_vs_avail,
      levels = c("Selected (> Availability)", "Not Significant", "Avoided (< Availability)")
    )
  )

# Order landcover highest to lowest
lc_order <- pred_df %>%
  group_by(landcover) %>%
  summarise(mean_sel = mean(rel_selection, na.rm = TRUE)) %>%
  arrange(mean_sel) %>%
  pull(landcover)

# Match labels
pred_df <- pred_df %>%
  mutate(
    landcover  = factor(landcover, levels = lc_order),
    season     = factor(season, levels = c("Spring", "Fall")),
    AnimalType = factor(
      as.character(AnimalType),
      levels = c("Songbird", "Aerial Insectivore", "Raptor", "Rail", "Shorebird")
    )
  )
  
pred_df <- pred_df %>%
  mutate(
    landcover  = factor(landcover, levels = lc_order),
    season     = factor(season, levels = c("Spring", "Fall")),
    AnimalType = factor(AnimalType, levels = guild_levels)
  )

#  function to generate identical, clean styling for Takeoff and Landing
make_rsf_plot <- function(df_sub, 
                          plot_title) {
  ggplot(df_sub, aes(x = rel_selection, y = landcover, colour = sig_vs_avail)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40", linewidth = 0.6) +
    geom_errorbarh(
      aes(xmin = ci_low, xmax = ci_high),
      height    = 0.25,
      linewidth = 0.65,
      na.rm     = TRUE
    ) +
    geom_point(size = 2.6, na.rm = TRUE) +
    facet_grid(AnimalType ~ season) +
    scale_colour_manual(
      values = c(
        "Selected (> Availability)" = "blue",  
        "Not Significant"    = "grey55",   
        "Avoided (< Availability)"  = "red"  
      ),
      na.translate = FALSE
    ) +
    labs(
      title  = plot_title,
      x      = "Relative Selection Strength (Log-Odds vs. Station Availability ± 95% CI)",
      y      = NULL,
      colour = "Selection Status"
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "grey94"),
      strip.text.y     = element_text(angle = 0, hjust = 0),
      legend.position  = "top",
      plot.title       = element_text(face = "bold", size = 12)
    )
}

# save both plots with shared x-axis limits for easy comparison
x_limits <- range(c(pred_df$ci_low, 
                    pred_df$ci_high), na.rm = TRUE)

p_takeoff <- make_rsf_plot(filter(pred_df,
                                  behaviour == "Takeoff"), 
                           "A. Takeoff Landcover Selection") +
  coord_cartesian(xlim = x_limits)

p_landing <- make_rsf_plot(filter(pred_df,
                                  behaviour == "Landing"),
                           "B. Landing Landcover Selection") +
  coord_cartesian(xlim = x_limits)

ggsave("rsf_selection_takeoff.png", p_takeoff, width = 9.5, height = 10, dpi = 300)
ggsave("rsf_selection_landing.png", p_landing, width = 9.5, height = 10, dpi = 300)
ggsave("rsf_selection_takeoff.pdf", p_takeoff, width = 9.5, height = 11, device = cairo_pdf)
ggsave("rsf_selection_landing.pdf", p_landing, width = 9.5, height = 11, device = cairo_pdf)
