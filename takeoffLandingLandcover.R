## landcover comparisons for take off and landing locations

library(sf)
library(terra)
library(dplyr)
library(lwgeom)

#this will get the last detection points for each row
get_end_points <- function(flight_sf, 
                           season_label, behaviour_label) {
  end_pts <- st_endpoint(flight_sf)
  st_sf(flight_sf %>% st_drop_geometry(), geometry = end_pts) %>%
    mutate(season = season_label, behaviour = behaviour_label)
}

all_events <- bind_rows(
  get_end_points(flight_noc_takeoff.pj, "Spring","Takeoff"),
  get_end_points(flight_noc_land.pj, "Spring","Landing"),
  get_end_points(fall_noc_takeoff.pj, "Fall", "Takeoff"),
  get_end_points(fall_noc_land.pj, "Fall", "Landing")
)

pts_wgs84 <- st_transform(all_events, 4326)
coords <- st_coordinates(pts_wgs84)

all_events <- all_events %>%
  mutate(lon = coords[, 1], lat = coords[, 2])

# load in the fulle data
fullData <- read.csv("StationPairsFiltered.csv")

all_station_years <- bind_rows(
  all_events %>% st_drop_geometry() %>% select(stationID, lat, lon, year = year_end),
  fullData %>% select(stationID, lat, lon, year = year_end),
  fullData %>% select(stationID = previousStationID, lat = lat_previous, lon = lon_previous, year = year_start)
) %>%
  filter(!is.na(stationID), !is.na(lat), !is.na(lon), !is.na(year)) %>%
  mutate(modis_yr = pmin(year, 2025)) %>%
  distinct(stationID, modis_yr, .keep_all = TRUE)

#=============================================================
# getting the landcover from modis
#=================================================================

#creating a new folder
dir.create("modis_12km_cache", showWarnings = FALSE)

# Collapse to 1 unique row per stationID in Great Lakes 
#reduces the number of times it needs to query modis 
unique_stations <- all_station_years %>%
  filter(lon >= -95, lon <= -70, lat >= 38, lat <= 52) %>%
  group_by(stationID) %>%
  summarise(
    lat = first(lat),
    lon = first(lon),
    min_yr = min(modis_yr, na.rm = TRUE),
    max_yr = min(max(modis_yr, na.rm = TRUE), 2024),
    .groups = "drop"
  )

process_one_station <- function(i, st_df) {
  st_id      <- st_df$stationID[i]
  cache_file <- file.path("modis_12km_cache", sprintf("st_%s.rds", st_id))
  
  if (file.exists(cache_file)) return(TRUE)
  
  raw_sub <- tryCatch({
    mt_subset(
      product  = "MCD12Q1",
      lat = st_df$lat[i],
      lon  = st_df$lon[i],
      band = "LC_Type1",
      start = paste0(st_df$min_yr[i], "-01-01"),
      end = paste0(st_df$max_yr[i], "-12-31"),
      km_lr  = 12,
      km_ab = 12,
      progress = FALSE
    )
  }, error = function(e) NULL)
  
  if (is.null(raw_sub) || nrow(raw_sub) == 0) return(FALSE)
  
  # calculates the distance once per station
  pix_coords <- raw_sub %>% distinct(pixel, longitude, latitude)
  center_pt  <- st_sfc(st_point(c(st_df$lon[i], st_df$lat[i])), 
                       crs = 4326)
  pix_pts    <- st_as_sf(pix_coords, 
                         coords = c("longitude", "latitude"), 
                         crs = 4326)
  pix_coords$dist_m <- as.numeric(st_distance(pix_pts, c
                                              enter_pt))
  
  props_df <- raw_sub %>%
    left_join(select(pix_coords, 
                     pixel, 
                     dist_m), 
              by = "pixel") %>%
    filter(dist_m <= 12000, value %in% 1:17) %>%
    mutate(modis_yr = as.integer(substr(calendar_date, 1, 4))) %>%
    count(modis_yr, value, name = "n_pix") %>%
    group_by(modis_yr) %>%
    mutate(
      stationID = st_id,
      prop      = n_pix / sum(n_pix)
    ) %>%
    ungroup() %>%
    select(stationID, modis_yr, value, prop)
  
  if (nrow(props_df) > 0) {
    saveRDS(props_df, cache_file)
  }
  TRUE
}
#setup parallel processing so it hopefully goes faster
n_cores <- max(1, detectCores() - 1)
cl <- makeCluster(n_cores)
clusterEvalQ(cl, {
  library(MODISTools)
  library(sf)
  library(dplyr)
})
clusterExport(cl, c("unique_stations", 
                    "process_one_station"), 
              envir = environment())

res <- parLapplyLB(cl, 
                   seq_len(nrow(unique_stations)), 
                   process_one_station, 
                   st_df = unique_stations)
stopCluster(cl)

# Combine cached 12 km land proportions into wide data format
landLookup <- tibble(
  value = 1:17,
  lc_col = c(
    "prop_evergreen_needleleaf", "prop_evergreen_broadleaf",
    "prop_deciduous_needleleaf", "prop_deciduous_forest",
    "prop_mixed_forest", "prop_closed_shrub", "prop_open_shrub",
    "prop_woody_savanna", "prop_savanna", "prop_grassland",
    "prop_wetland", "prop_cropland", "prop_urban",
    "prop_crop_nat_mosaic", "prop_snow_ice", "prop_barren", "prop_water"
  )
)

cached_files <- list.files("modis_12km_cache", pattern = "^st_[0-9]+\\.rds$", full.names = TRUE)

station_lc_wide <- map_dfr(cached_files, readRDS) %>%
  left_join(landLookup, by = "value") %>%
  group_by(stationID, modis_yr, lc_col) %>%
  summarise(prop = mean(prop, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = lc_col, values_from = prop, values_fill = 0) %>%
  mutate(
    prop_forest       = prop_evergreen_needleleaf + prop_evergreen_broadleaf +
      prop_deciduous_needleleaf + prop_deciduous_forest + prop_mixed_forest,
    prop_shrub_sav    = prop_closed_shrub + prop_open_shrub + prop_woody_savanna + prop_savanna,
    prop_cropland_all = prop_cropland + prop_crop_nat_mosaic
  )

saveRDS(station_lc_wide, "available_stations_12km_props.rds")

# ------------------------------------------------------------------------------
# Joining the used stations and available stations by year 
# ------------------------------------------------------------------------------
max_avail_yr <- max(station_lc_wide$modis_yr, na.rm = TRUE)

events_with_lc <- all_events %>%
  mutate(modis_yr = pmin(year_end, max_avail_yr)) %>%
  left_join(station_lc_wide, by = c("stationID", "modis_yr"), relationship = "many-to-one")

avail_with_lc <- all_station_years %>%
  filter(lon >= -95, lon <= -70, lat >= 38, lat <= 52) %>%
  mutate(modis_yr = pmin(modis_yr, max_avail_yr)) %>%
  left_join(station_lc_wide, by = c("stationID", "modis_yr"), relationship = "many-to-one")

saveRDS(events_with_lc, "events_with_12km_lc.rds")
saveRDS(avail_with_lc,  "avail_with_12km_lc.rds")


#=================================================
# prepare for analysis

library(sf)
library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(lme4)
library(car)
library(emmeans)

events_with_lc <- readRDS("events_with_12km_lc.rds")
available_stations <- readRDS("avail_with_12km_lc.rds")

# get the landcover columns
lc_cols <- names(events_with_lc)[startsWith(names(events_with_lc), "prop_")]

# Mean available 12 km landcover
avail_df <- available_stations %>%
  filter(!is.na(prop_cropland)) %>%
  distinct(stationID, modis_yr, .keep_all = TRUE) %>%
  summarise(across(all_of(lc_cols), ~ mean(.x, na.rm = TRUE))) %>%
  pivot_longer(everything(), names_to = "landcover", values_to = "pi_avail")

# Exclude singleton Cuckoo (n = 1) and Water Bird (n = 15), drop rows missing MODIS data
df_used <- events_with_lc %>%
  st_drop_geometry() %>%
  filter(!AnimalType %in% c("Cuckoo", "Water Bird"), !is.na(prop_cropland))

# Keep individual habitat classes with >= 1% mean proportion and >= 15 non-zero used events
keep_lc <- lc_cols[
  colMeans(df_used[lc_cols], na.rm = TRUE) >= 0.01 &
    colSums(df_used[lc_cols] > 0, na.rm = TRUE) >= 15
]

print(keep_lc)

#=================================================
# RSF GLMM
avail_pool <- available_stations %>%
  filter(if_all(all_of(keep_lc), ~ !is.na(.x))) %>%
  distinct(stationID, modis_yr, across(all_of(keep_lc)))

rsf_used <- df_used %>%
  select(tagDeployID, modis_yr, season, behaviour, AnimalType, all_of(keep_lc)) %>%
  mutate(used = 1L)

set.seed(42)
# Sample 10 available station-years per used event within the same year
rsf_avail <- rsf_used %>%
  select(tagDeployID, modis_yr, season, behaviour, AnimalType) %>%
  slice(rep(seq_len(n()), each = 10)) %>%
  group_by(modis_yr) %>%
  group_modify(~ {
    pool_yr <- avail_pool %>% filter(modis_yr == .y$modis_yr)
    sampled_rows <- pool_yr[sample(nrow(pool_yr), size = nrow(.x), replace = TRUE), keep_lc]
    bind_cols(.x, sampled_rows)
  }) %>%
  ungroup() %>%
  mutate(used = 0L)

rsf_data <- bind_rows(rsf_used, rsf_avail) %>%
  mutate(
    season = factor(season, levels = c("Spring", "Fall")),
    behaviour = factor(behaviour, levels = c("Takeoff", "Landing")),
    AnimalType  = relevel(factor(AnimalType), ref = "Songbird"),
    tagDeployID = factor(tagDeployID)
  )

# Fit continuous RSF GLMM for eachlandcover class 
#extract Type II ANOVA + slopes

emm_options(rg.limit = 50000)

# Ensure only the 10 individual ungrouped IGBP classes are used
keep_lc <- setdiff(keep_lc, c("prop_forest", "prop_shrub_sav", "prop_cropland_all"))

# Fit continuous RSF GLMM including AnimalType x Behaviour and AnimalType x Season interactions
rsf_results <- map(keep_lc, function(lc_var) {
  fml <- as.formula(sprintf(
    "used ~ %s * season * behaviour + %s * AnimalType * behaviour + %s * AnimalType * season + (1 | tagDeployID)",
    lc_var, lc_var, lc_var
  ))
  
  mod <- glmer(
    fml,
    data = rsf_data,
    family  = binomial(link = "logit"),
    control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))
  )
  
  list(
    landcover = lc_var,
    model = mod,
    anova = car::Anova(mod, type = "II")
  )
})
names(rsf_results) <- keep_lc

#=========================================
# posthoc contrasts
library(tibble)

# 1. Type II Wald Chi-Square ANOVA table (all landcovers combined)
anova_summary <- map_dfr(rsf_results, function(res) {
  as.data.frame(res$anova) %>%
    rownames_to_column("term") %>%
    filter(grepl("^prop_", term)) %>%
    mutate(landcover = res$landcover, .before = 1)
}) %>%
  group_by(term) %>%
  mutate(p_adj = p.adjust(`Pr(>Chisq)`, method = "fdr")) %>%
  ungroup()

# 2. Selection slopes for every AnimalType x Season x Behaviour combination
all_slopes <- map_dfr(rsf_results, function(res) {
  lc_var <- res$landcover
  tr <- emtrends(res$model, ~ AnimalType | season * behaviour, var = lc_var)
  
  summary(tr, infer = TRUE) %>%
    as.data.frame() %>%
    rename(slope = 4) %>%
    mutate(
      landcover       = lc_var,
      slope_per_10pct = slope / 10, # log-odds change per 10% habitat increase
      .before = 1
    )
})

# 3. Takeoff vs. Landing contrasts within each AnimalType and Season
behav_by_guild_season <- map_dfr(rsf_results, function(res) {
  lc_var <- res$landcover
  tr <- emtrends(res$model, ~ behaviour | AnimalType * season, var = lc_var)
  
  contrast(tr, method = "pairwise") %>% # Takeoff - Landing
    summary(infer = TRUE) %>%
    as.data.frame() %>%
    mutate(landcover = lc_var, .before = 1)
})

# 4. Spring vs. Fall contrasts within each AnimalType and Behaviour
season_by_guild_behav <- map_dfr(rsf_results, function(res) {
  lc_var <- res$landcover
  tr <- emtrends(res$model, ~ season | AnimalType * behaviour, var = lc_var)
  
  contrast(tr, method = "pairwise") %>% # Spring - Fall
    summary(infer = TRUE) %>%
    as.data.frame() %>%
    mutate(landcover = lc_var, .before = 1)
})

# 5. Pairwise AnimalType (guild) contrasts within each Behaviour and Season
guild_contrasts <- map_dfr(rsf_results, function(res) {
  lc_var <- res$landcover
  tr <- emtrends(res$model, ~ AnimalType | season * behaviour, var = lc_var)
  
  contrast(tr, method = "pairwise") %>%
    summary(infer = TRUE) %>%
    as.data.frame() %>%
    mutate(landcover = lc_var, .before = 1)
})

# Save everything in one R object 
rsf_outputs <- list(
  models = rsf_results,
  anova_summary         = anova_summary,
  all_slopes = all_slopes,
  behav_by_guild_season = behav_by_guild_season,
  season_by_guild_behav = season_by_guild_behav,
  guild_contrasts = guild_contrasts
)
saveRDS(rsf_outputs, "rsf_12km_results_with_animaltype.rds")

# Export
dir.create("rsf_tables", showWarnings = FALSE)
write.csv(anova_summary,"rsf_tables/01_anova_summary.csv", row.names = FALSE)
write.csv(all_slopes, "rsf_tables/02_subgroup_slopes.csv", row.names = FALSE)
write.csv(behav_by_guild_season, "rsf_tables/03_takeoff_vs_landing.csv", row.names = FALSE)
write.csv(season_by_guild_behav, "rsf_tables/04_spring_vs_fall.csv", row.names = FALSE)
write.csv(guild_contrasts,"rsf_tables/05_animaltype_contrasts.csv", row.names = FALSE)
# ====================================================
# need to get the significant factors and interactions
#======================================================

library(dplyr)
library(tidyr)

# Clea labels so every land cover class has identical term names
sig_matrix <- anova_summary %>%
  mutate(
    effect = gsub("^prop_[a-z_]+", "Habitat", term),
    sig    = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      `Pr(>Chisq)` < 0.05 ~ "(unadj *)",
      TRUE          ~ ""
    )
  ) %>%
  select(landcover, effect, sig) %>%
  pivot_wider(names_from = effect, values_from = sig)

print(sig_matrix %>% 
        select(landcover, contains(":")), width = Inf, n = Inf)

#================================================================
#making the landcover plot
#===============================================================
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)

# Map column names to clean facet labels
lc_label_map <- c(
  "prop_cropland" = "Croplands",
  "prop_crop_nat_mosaic" = "Cropland/Nat. Veg. Mosaic",
  "prop_savanna" = "Savannas",
  "prop_grassland" = "Grasslands",
  "prop_wetland" = "Permanent Wetlands",
  "prop_water" = "Water Bodies",
  "prop_mixed_forest" = "Mixed Forests",
  "prop_woody_savanna" = "Woody Savannas",
  "prop_urban" = "Urban and Built-up",
  "prop_deciduous_forest" = "Deciduous Broadleaf Forest"
)

lc_clean_levels <- unname(lc_label_map)
lc_cols_plot <- names(lc_label_map)

# Use exact guild levels present in your data (ordered with Songbird at top)
preferred_order <- c("Songbird", "Aerial Insectivore", "Raptor", "Rail", "Shorebird", "Bat")
present_guilds <- unique(na.omit(as.character(rsf_used$AnimalType)))
guild_levels <- c(intersect(preferred_order, present_guilds), setdiff(present_guilds, preferred_order))

# Mean 12 km USED buffer proportions per season x behaviour x AnimalType
used_props <- rsf_used %>%
  filter(!is.na(AnimalType)) %>%
  group_by(season, behaviour, AnimalType) %>%
  summarise(across(all_of(lc_cols_plot), ~ mean(.x, na.rm = TRUE)), .groups = "drop") %>%
  pivot_longer(
    cols      = all_of(lc_cols_plot),
    names_to  = "lc_col",
    values_to = "prop"
  ) %>%
  mutate(landcover = lc_label_map[lc_col]) %>%
  complete(
    season     = c("Spring", "Fall"),
    behaviour  = c("Takeoff", "Landing"),
    AnimalType = guild_levels,
    landcover  = lc_clean_levels,
    fill       = list(prop = 0)
  ) %>%
  mutate(
    landcover  = factor(landcover, levels = lc_clean_levels),
    season     = factor(season, levels = c("Spring", "Fall")),
    behaviour  = factor(behaviour, levels = c("Takeoff", "Landing")),
    AnimalType = factor(AnimalType, levels = rev(guild_levels))
  )

# Mean 12 km AVAILABLE buffer proportions across available station-years
avail_lines <- rsf_data %>%
  filter(used == 0) %>%
  summarise(across(all_of(lc_cols_plot), ~ mean(.x, na.rm = TRUE))) %>%
  pivot_longer(
    cols      = all_of(lc_cols_plot),
    names_to  = "lc_col",
    values_to = "avail_prop"
  ) %>%
  mutate(
    landcover   = factor(lc_label_map[lc_col], levels = lc_clean_levels),
    avail_label = paste0("Avail: ", round(avail_prop * 100, 1), "%")
  )

#  x-axis upper limit so bars + "Avail:" labels never clip
x_max <- max(c(used_props$prop, avail_lines$avail_prop), na.rm = TRUE) * 1.22
y_top <- length(guild_levels) + 0.55

# 3. Plot function: separate Takeoff & Landing figures
make_behav_comp_plot <- function(behav_name, plot_title) {
  df_u <- filter(used_props, behaviour == behav_name)
  
  ggplot(df_u, aes(x = prop, y = AnimalType, fill = season)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.68) +
    geom_vline(
      data = avail_lines,
      aes(xintercept = avail_prop),
      linetype  = "dashed",
      colour    = "black",
      linewidth = 0.65
    ) +
    geom_text(
      data = avail_lines,
      aes(x = avail_prop, y = y_top, label = avail_label),
      hjust       = -0.08,
      size        = 3.0,
      colour      = "grey20",
      inherit.aes = FALSE
    ) +
    facet_wrap(~ landcover, ncol = 2) +
    scale_x_continuous(
      labels = percent_format(accuracy = 1),
      limits = c(0, x_max),
      expand = expansion(mult = c(0, 0.02))
    ) +
    scale_y_discrete(expand = expansion(add = c(0.5, 1.05))) +
    scale_fill_manual(
      values = c("Spring" = "#1b9e77", "Fall" = "#d95f02")
    ) +
    labs(
      title = plot_title,
      x     = "Mean 12 km Buffer Proportion (%)",
      y     = NULL,
      fill  = "Season"
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      panel.spacing    = unit(0.6, "lines"),
      axis.text.y      = element_text(size = 9.5),
      strip.background = element_rect(fill = "grey94"),
      strip.text       = element_text(face = "bold", size = 10),
      legend.position  = "top",
      plot.title       = element_text(face = "bold", size = 12)
    )
}

p_comp_takeoff <- make_behav_comp_plot("Takeoff", "A. Takeoff 12 km Landcover Composition vs. Station Availability")
p_comp_landing <- make_behav_comp_plot("Landing", "B. Landing 12 km Landcover Composition vs. Station Availability")

ggsave("raw_composition_12km_takeoff.png", p_comp_takeoff, width = 9.5, height = 10.5, dpi = 300)
ggsave("raw_composition_12km_takeoff.pdf", p_comp_takeoff, width = 9.5, height = 10.5, device = cairo_pdf)
ggsave("raw_composition_12km_landing.png", p_comp_landing, width = 9.5, height = 10.5, dpi = 300)
ggsave("raw_composition_12km_landing.pdf", p_comp_landing, width = 9.5, height = 10.5, device = cairo_pdf)

#================================================
#RSF results plot
lc_label_map <- c(
  "prop_cropland" = "Croplands",
  "prop_crop_nat_mosaic" = "Cropland/Nat. Veg. Mosaic",
  "prop_savanna" = "Savannas",
  "prop_grassland" = "Grasslands",
  "prop_wetland" = "Permanent Wetlands",
  "prop_water" = "Water Bodies",
  "prop_mixed_forest" = "Mixed Forests",
  "prop_woody_savanna" = "Woody Savannas",
  "prop_urban" = "Urban and Built-up",
  "prop_deciduous_forest" = "Deciduous Broadleaf Forest"
)

lc_clean_levels <- unname(lc_label_map)
lc_cols_plot    <- names(lc_label_map)

preferred_order <- c("Songbird", "Aerial Insectivore", "Raptor", "Rail", "Shorebird", "Bat")
present_guilds  <- unique(na.omit(as.character(all_slopes$AnimalType)))
guild_levels    <- c(intersect(preferred_order, present_guilds), setdiff(present_guilds, preferred_order))

slope_plot_df <- all_slopes %>%
  filter(landcover %in% lc_cols_plot) %>%
  mutate(
    landcover  = factor(lc_label_map[landcover], levels = lc_clean_levels),
    season     = factor(season, levels = c("Spring", "Fall")),
    behaviour  = factor(behaviour, levels = c("Takeoff", "Landing")),
    AnimalType = factor(AnimalType, levels = rev(guild_levels)),
    est_10     = slope,
    lcl_10     = asymp.LCL,
    ucl_10     = asymp.UCL,
    selection  = case_when(
      lcl_10 > 0 ~ "Selected",
      ucl_10 < 0 ~ "Avoided",
      TRUE       ~ "Neutral"
    ),
    selection  = factor(selection, levels = c("Selected", "Avoided", "Neutral"))
  ) %>%
  filter(SE < 15)

make_rsf_slope_plot <- function(behav_name, plot_title) {
  df_b <- filter(slope_plot_df, behaviour == behav_name)
  
  ggplot(df_b, aes(x = est_10, y = AnimalType, colour = selection, shape = season)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_errorbarh(
      aes(xmin = lcl_10, xmax = ucl_10),
      position  = position_dodge(width = 0.6),
      height    = 0.25,
      linewidth = 0.65
    ) +
    geom_point(position = position_dodge(width = 0.6), size = 2.6) +
    facet_wrap(~ landcover, ncol = 2, scales = "free_x") +
    scale_colour_manual(
      values = c(
        "Selected" = "blue",
        "Avoided" = "red",
        "Neutral" = "grey55"
      ),
      drop = FALSE
    ) +
    scale_shape_manual(values = c("Spring" = 16, "Fall" = 17)) +
    labs(
      title  = plot_title,
      x      = "RSF Selection Slope (Log-Odds, ±95% CI)",
      y      = NULL,
      colour = "Habitat Response",
      shape  = "Season"
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      panel.spacing    = unit(0.6, "lines"),
      axis.text.y      = element_text(size = 9.5),
      strip.background = element_rect(fill = "grey94"),
      strip.text       = element_text(face = "bold", size = 10),
      legend.position  = "top",
      legend.box       = "horizontal",
      plot.title       = element_text(face = "bold", size = 12)
    )
}

p_rsf_takeoff <- make_rsf_slope_plot("Takeoff", "A. Takeoff 12 km Habitat Selection Slopes")
p_rsf_landing <- make_rsf_slope_plot("Landing", "B. Landing 12 km Habitat Selection Slopes")

ggsave("rsf_slopes_12km_takeoff.png", p_rsf_takeoff, width = 9.5, height = 10.5, dpi = 300)
ggsave("rsf_slopes_12km_takeoff.pdf", p_rsf_takeoff, width = 9.5, height = 10.5, device = cairo_pdf)
ggsave("rsf_slopes_12km_landing.png", p_rsf_landing, width = 9.5, height = 10.5, dpi = 300)
ggsave("rsf_slopes_12km_landing.pdf", p_rsf_landing, width = 9.5, height = 10.5, device = cairo_pdf)

#===============================================
#prints the results for the text
#==================================================

# 1. Takeoff vs. Landing slope differences 
sig_behav <- behav_by_guild_season %>%
  filter(p.value < 0.05) %>%
  select(landcover, AnimalType, season, estimate, SE, z.ratio, p.value) %>%
  arrange(landcover, AnimalType, season)

print(as_tibble(sig_behav), n = Inf)

# 2. Spring vs. Fall slope differences 
sig_season <- season_by_guild_behav %>%
  filter(p.value < 0.05) %>%
  select(landcover, AnimalType, behaviour, estimate, SE, z.ratio, p.value) %>%
  arrange(landcover, AnimalType, behaviour)

print(as_tibble(sig_season), n = Inf)

# 3. Also compute pooled Takeoff vs. Landing contrasts for forests & savanna
#    (where Habitat:behaviour is *** without a 3-way guild interaction)
behav_pooled <- map_dfr(rsf_results, function(res) {
  lc_var <- res$landcover
  tr <- emtrends(res$model, ~ behaviour, var = lc_var)
  
  contrast(tr, method = "pairwise") %>% # Takeoff - Landing averaged over season & guild
    summary(infer = TRUE) %>%
    as.data.frame() %>%
    mutate(landcover = lc_var, .before = 1)
}) %>%
  filter(p.value < 0.05)

print(behav_pooled %>% select(landcover, estimate, SE, z.ratio, p.value))


# 1. See all 10 land covers (without filtering p < 0.05) to spot inflated SEs
behav_pooled_all <- map_dfr(rsf_results, function(res) {
  lc_var <- res$landcover
  tr <- emtrends(res$model, ~ behaviour, var = lc_var)
  
  contrast(tr, method = "pairwise") %>%
    summary(infer = TRUE) %>%
    as.data.frame() %>%
    mutate(landcover = lc_var, .before = 1)
})
print(behav_pooled_all %>% select(landcover, estimate, SE, z.ratio, p.value))

# 2. Sample-size-weighted Takeoff vs. Landing contrast (matches Type II ANOVA weighting)
behav_weighted <- map_dfr(rsf_results, function(res) {
  lc_var <- res$landcover
  tr <- emtrends(res$model, ~ behaviour, var = lc_var, weights = "proportional")
  
  contrast(tr, method = "pairwise") %>%
    summary(infer = TRUE) %>%
    as.data.frame() %>%
    mutate(landcover = lc_var, .before = 1)
})
print(behav_weighted %>% filter(p.value < 0.05) %>% select(landcover, estimate, SE, z.ratio, p.value))
