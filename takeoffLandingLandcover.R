# getting the current points 
library(sf)
library(dplyr)
library(lwgeom)

# From the top of your original script:
get_end_points <- function(flight_sf, season_label, behaviour_label) {
  end_pts <- st_endpoint(flight_sf)
  st_sf(flight_sf %>% st_drop_geometry(), geometry = end_pts) %>%
    mutate(season = season_label, behaviour = behaviour_label)
}

all_events <- bind_rows(
  get_end_points(flight_noc_takeoff.pj, "Spring", "Takeoff"),
  get_end_points(flight_noc_land.pj,    "Spring", "Landing"),
  get_end_points(fall_noc_takeoff.pj,   "Fall",   "Takeoff"),
  get_end_points(fall_noc_land.pj,      "Fall",   "Landing")
)

pts_wgs84 <- st_transform(all_events, 4326)
coords <- st_coordinates(pts_wgs84)

all_events <- all_events %>%
  mutate(lon = coords[, 1], lat = coords[, 2])

#================================
# getting modis data
#==============================

library(MODISTools)
library(parallel)
library(sf)
library(dplyr)
library(tidyr)
library(purrr)


# 1. Load seasonal effort-corrected station tables
spring_effort <- readRDS("SpringDepsDuration.rds") %>% 
  mutate(season = "Spring")
fall_effort   <- readRDS("FallDepsDuration.rds")   %>% 
  mutate(season = "Fall")

#remove any NA coords or test stations
effort_stations_seasonal <- bind_rows(spring_effort, 
                                      fall_effort) %>%
  filter(!is.na(stationID), 
         !is.na(latitude), 
         !is.na(longitude), 
         !is.na(year)) %>%
  filter(!grepl("test", 
                name, 
                ignore.case = TRUE), 
         active_days > 0) %>%
  filter(longitude >= -95, 
         longitude <= -70, 
         latitude >= 38, 
         latitude <= 52) %>%
  mutate(modis_yr = pmin(as.integer(year), 2024)) %>%
  distinct(stationID, 
           season, 
           modis_yr, 
           .keep_all = TRUE)

# 2. Build all_station_years and unique_stations
all_station_years <- bind_rows(
  all_events %>%
    st_drop_geometry() %>%
    transmute(
      stationID,
      season,
      latitude  = lat,
      longitude = lon,
      modis_yr  = pmin(as.integer(year_end), 2024)
    ),
  effort_stations_seasonal %>%
    select(stationID, season, latitude, longitude, modis_yr)
) %>%
  filter(!is.na(stationID), !is.na(latitude), !is.na(longitude), !is.na(modis_yr)) %>%
  filter(longitude >= -95, longitude <= -70, latitude >= 38, latitude <= 52) %>%
  distinct(stationID, season, modis_yr, .keep_all = TRUE)

unique_stations <- all_station_years %>%
  group_by(stationID) %>%
  summarise(
    latitude  = first(latitude),
    longitude = first(longitude),
    min_yr    = min(modis_yr, na.rm = TRUE),
    max_yr    = max(modis_yr, na.rm = TRUE),
    .groups   = "drop"
  )

# 3. get modis data function
fetch_modis_radius <- function(radius_km, cache_dir, st_df) {
  dir.create(cache_dir, showWarnings = FALSE)
  
  process_one <- function(i, st_df) {
    st_id      <- st_df$stationID[i]
    cache_file <- file.path(cache_dir, sprintf("st_%s.rds", st_id))
    if (file.exists(cache_file)) return(TRUE)
    
    raw_sub <- tryCatch({
      mt_subset(
        product  = "MCD12Q1",
        lat      = st_df$latitude[i],
        lon      = st_df$longitude[i],
        band     = "LC_Type1",
        start    = paste0(st_df$min_yr[i], "-01-01"),
        end      = paste0(st_df$max_yr[i], "-12-31"),
        km_lr    = radius_km,
        km_ab    = radius_km,
        progress = FALSE
      )
    }, error = function(e) NULL)
    
    if (is.null(raw_sub) || nrow(raw_sub) == 0) return(FALSE)
    
    pix_coords <- raw_sub %>% distinct(pixel, longitude, latitude)
    center_pt  <- st_sfc(st_point(c(st_df$longitude[i], st_df$latitude[i])), crs = 4326)
    pix_pts    <- st_as_sf(pix_coords, coords = c("longitude", "latitude"), crs = 4326)
    pix_coords$dist_m <- as.numeric(st_distance(pix_pts, center_pt))
    
    props_df <- raw_sub %>%
      left_join(select(pix_coords, pixel, dist_m), by = "pixel") %>%
      filter(dist_m <= (radius_km * 1000), value %in% 1:17) %>%
      mutate(modis_yr = as.integer(substr(calendar_date, 1, 4))) %>%
      count(modis_yr, value, name = "n_pix") %>%
      group_by(modis_yr) %>%
      mutate(
        stationID = st_id,
        prop      = n_pix / sum(n_pix)
      ) %>%
      ungroup() %>%
      select(stationID, modis_yr, value, prop)
    
    if (nrow(props_df) > 0) saveRDS(props_df, cache_file)
    TRUE
  }
  
  n_cores <- max(1, detectCores() - 1)
  cl <- makeCluster(n_cores)
  clusterEvalQ(cl, { library(MODISTools); library(sf); library(dplyr) })
  clusterExport(cl, c("st_df", "process_one", "radius_km", "cache_dir"), envir = environment())
  parLapplyLB(cl, seq_len(nrow(st_df)), process_one, st_df = st_df)
  stopCluster(cl)
  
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
  
  cached_files <- list.files(cache_dir, pattern = "^st_.*\\.rds$", full.names = TRUE)
  
  map_dfr(cached_files, readRDS) %>%
    left_join(landLookup, by = "value") %>%
    group_by(stationID, modis_yr, lc_col) %>%
    summarise(prop = mean(prop, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = lc_col, values_from = prop, values_fill = 0)
}

# Run both scales
station_lc_12km <- fetch_modis_radius(12, "modis_12km_cache", unique_stations)
saveRDS(station_lc_12km, "available_stations_12km_props.rds")

station_lc_50km <- fetch_modis_radius(50, "modis_50km_cache", unique_stations)
saveRDS(station_lc_50km, "available_stations_50km_props.rds")


#========================================================
# now need to build the RSF dataset
#========================================================

#building it at 2 scales, 12 km buffer and 50 km buffer

library(sf)
library(dplyr)
library(tidyr)
library(purrr)

build_rsf_dataset <- function(station_lc_df, 
                              all_events_sf, 
                              all_stn_yrs_df, 
                              radius_km = 12) {
  max_yr <- max(station_lc_df$modis_yr, 
                na.rm = TRUE)
  
  # 1. Join MODIS available to modis used
  df_used <- all_events_sf %>%
    st_drop_geometry() %>%
    mutate(modis_yr = pmin(as.integer(year_end), 
                           max_yr)) %>%
    filter(!AnimalType %in% c("Cuckoo", #only one of each so remove
                              "Water Bird")) %>%
    left_join(station_lc_df, 
              by = c("stationID", "modis_yr"), 
              relationship = "many-to-one") %>%
    filter(!is.na(prop_cropland))
  
  # 2. Identify inlandcover classes with enough coverage (>=1% mean, >=15 non-zero events)
  all_props <- names(station_lc_df)[startsWith(names(station_lc_df), 
                                               "prop_")] #get landcover
  keep_lc <- all_props[
    colMeans(df_used[all_props], na.rm = TRUE) >= 0.01 &
      colSums(df_used[all_props] > 0, na.rm = TRUE) >= 15
  ]
  
  # 3. Clean pool of seasonally active effort-corrected station-years
  avail_pool <- all_stn_yrs_df %>%
    mutate(modis_yr = pmin(modis_yr, 
                           max_yr)) %>% #detections after 2024 are given
    #2024 landcover as that is the latest modis file
    distinct(stationID, 
             season, 
             modis_yr, 
             latitude, 
             longitude) %>% #removes any duplicates
    left_join(station_lc_df, 
              by = c("stationID", "modis_yr"), 
              relationship = "many-to-one") %>%
    filter(if_all(all_of(keep_lc), ~ !is.na(.x)))
  
  # 4. creating istance matrix (km) across all unique stations
  stn_coords <- avail_pool %>%
    distinct(stationID, latitude, longitude) %>%
    mutate(station_chr = as.character(stationID))
  
  stn_sf <- st_as_sf(stn_coords, 
                     coords = c("longitude", "latitude"), 
                     crs = 4326)
  dist_mat_km <- as.numeric(st_distance(stn_sf)) / 1000
  dim(dist_mat_km) <- c(nrow(stn_coords), nrow(stn_coords))
  rownames(dist_mat_km) <- stn_coords$station_chr
  colnames(dist_mat_km) <- stn_coords$station_chr
  
  # 5. Pair each used event with 10 active stations in the SAME year & season (<=150 km random + nearest fallback)
  set.seed(42)
  
  rsf_paired <- map_dfr(seq_len(nrow(df_used)), function(i) {
    ev       <- df_used[i, ]
    used_stn <- as.character(ev$stationID)
    yr       <- ev$modis_yr
    ssn      <- ev$season
    
    pool_yr_ssn <- avail_pool %>%
      filter(modis_yr == yr, season == ssn, as.character(stationID) != used_stn)
    
    cand_ids <- as.character(pool_yr_ssn$stationID)
    d_vec    <- dist_mat_km[used_stn, cand_ids]
    
    within_150  <- names(d_vec[d_vec <= 150])
    outside_150 <- names(sort(d_vec[d_vec > 150]))
    
    if (length(within_150) >= 10) {
      chosen_ids <- sample(within_150, size = 10, replace = FALSE)
    } else {
      n_needed   <- 10 - length(within_150)
      chosen_ids <- c(within_150, head(outside_150, n_needed))
    }
    
    used_row <- ev %>%
      select(tagDeployID, stationID, modis_yr, season, behaviour, AnimalType, all_of(keep_lc)) %>%
      mutate(used = 1L, avail_dist_km = 0)
    
    avail_rows <- pool_yr_ssn %>%
      filter(as.character(stationID) %in% chosen_ids) %>%
      select(stationID, all_of(keep_lc)) %>%
      mutate(
        tagDeployID   = ev$tagDeployID,
        modis_yr      = yr,
        season        = ssn,
        behaviour     = ev$behaviour,
        AnimalType    = ev$AnimalType,
        used          = 0L,
        avail_dist_km = as.numeric(d_vec[as.character(stationID)]),
        .before       = 1
      )
    
    bind_rows(used_row, avail_rows)
  }) %>%
    mutate(
      season      = factor(season, levels = c("Spring", "Fall")),
      behaviour   = factor(behaviour, levels = c("Takeoff", "Landing")),
      AnimalType  = relevel(factor(AnimalType), ref = "Songbird"),
      tagDeployID = factor(tagDeployID)
    )
  
  list(rsf_data = rsf_paired, keep_lc = keep_lc, radius_km = radius_km)
}

station_lc_12km <- readRDS("available_stations_12km_props.rds")
station_lc_50km <- readRDS("available_stations_50km_props.rds")

ds_12km <- build_rsf_dataset(station_lc_12km, all_events, all_station_years, radius_km = 12)
ds_50km <- build_rsf_dataset(station_lc_50km, all_events, all_station_years, radius_km = 50)

saveRDS(ds_12km, "rsf_input_12km.rds")
saveRDS(ds_50km, "rsf_input_50km.rds")

#======================================================
# RSF GLMM function
#======================================================

library(lme4)
library(car)
library(emmeans)
library(tibble)
library(ggplot2)
library(scales)

emm_options(rg.limit = 50000) #increase default rows

run_rsf_scale <- function(ds_obj, out_prefix) {
  rsf_data  <- ds_obj$rsf_data
  keep_lc   <- ds_obj$keep_lc
  radius_km <- ds_obj$radius_km
  
  # Fit GLMMs
  rsf_results <- map(keep_lc, function(lc_var) {
    fml <- as.formula(sprintf(
      "used ~ %s * season * behaviour + %s * AnimalType * behaviour + %s * AnimalType * season + (1 | tagDeployID)",
      lc_var, lc_var, lc_var
    ))
    
    mod <- glmer(
      fml,
      data    = rsf_data,
      family  = binomial(link = "logit"),
      control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))
    )
    
    list(landcover = lc_var, model = mod, anova = car::Anova(mod, type = "II"))
  })
  names(rsf_results) <- keep_lc
  
  # Extract ANOVA + slopes + contrasts
  anova_summary <- map_dfr(rsf_results, function(res) {
    as.data.frame(res$anova) %>%
      rownames_to_column("term") %>%
      filter(grepl("^prop_", term)) %>%
      mutate(landcover = res$landcover, .before = 1)
  }) %>%
    group_by(term) %>%
    mutate(p_adj = p.adjust(`Pr(>Chisq)`, method = "fdr")) %>%
    ungroup()
  
  all_slopes <- map_dfr(rsf_results, function(res) {
    lc_var <- res$landcover
    tr <- emtrends(res$model, ~ AnimalType | season * behaviour, var = lc_var)
    summary(tr, infer = TRUE) %>%
      as.data.frame() %>%
      rename(slope = 4) %>%
      mutate(landcover = lc_var, slope_per_10pct = slope / 10, .before = 1)
  })
  
  behav_by_guild_season <- map_dfr(rsf_results, function(res) {
    lc_var <- res$landcover
    tr <- emtrends(res$model, ~ behaviour | AnimalType * season, var = lc_var)
    contrast(tr, method = "pairwise") %>%
      summary(infer = TRUE) %>%
      as.data.frame() %>%
      mutate(landcover = lc_var, .before = 1)
  })
  
  season_by_guild_behav <- map_dfr(rsf_results, function(res) {
    lc_var <- res$landcover
    tr <- emtrends(res$model, ~ season | AnimalType * behaviour, var = lc_var)
    contrast(tr, method = "pairwise") %>%
      summary(infer = TRUE) %>%
      as.data.frame() %>%
      mutate(landcover = lc_var, .before = 1)
  })
  
  guild_contrasts <- map_dfr(rsf_results, function(res) {
    lc_var <- res$landcover
    tr <- emtrends(res$model, ~ AnimalType | season * behaviour, var = lc_var)
    contrast(tr, method = "pairwise") %>%
      summary(infer = TRUE) %>%
      as.data.frame() %>%
      mutate(landcover = lc_var, .before = 1)
  })
  
  behav_weighted <- map_dfr(rsf_results, function(res) {
    lc_var <- res$landcover
    tr <- emtrends(res$model, ~ behaviour, var = lc_var, weights = "proportional")
    contrast(tr, method = "pairwise") %>%
      summary(infer = TRUE) %>%
      as.data.frame() %>%
      mutate(landcover = lc_var, .before = 1)
  })
  
  # Save outputs and CSVs
  dir.create(out_prefix, showWarnings = FALSE)
  outputs <- list(
    models                = rsf_results,
    anova_summary         = anova_summary,
    all_slopes            = all_slopes,
    behav_by_guild_season = behav_by_guild_season,
    season_by_guild_behav = season_by_guild_behav,
    guild_contrasts       = guild_contrasts,
    behav_weighted        = behav_weighted
  )
  saveRDS(outputs, file.path(out_prefix, sprintf("rsf_%dkm_results.rds", radius_km)))
  write.csv(anova_summary,         file.path(out_prefix, "01_anova_summary.csv"), row.names = FALSE)
  write.csv(all_slopes,            file.path(out_prefix, "02_subgroup_slopes.csv"), row.names = FALSE)
  write.csv(behav_by_guild_season, file.path(out_prefix, "03_takeoff_vs_landing.csv"), row.names = FALSE)
  write.csv(season_by_guild_behav, file.path(out_prefix, "04_spring_vs_fall.csv"), row.names = FALSE)
  write.csv(guild_contrasts,       file.path(out_prefix, "05_animaltype_contrasts.csv"), row.names = FALSE)
  write.csv(behav_weighted,        file.path(out_prefix, "06_behav_weighted.csv"), row.names = FALSE)
  
  outputs
}

res_12km <- run_rsf_scale(ds_12km, "rsf_tables_12km")
res_50km <- run_rsf_scale(ds_50km, "rsf_tables_50km")

#=======================================================
# results plot
#=======================================================
library(ggplot2)
library(dplyr)

lc_labels <- c(
  prop_cropland         = "Cropland",
  prop_deciduous_forest = "Deciduous Forest",
  prop_mixed_forest     = "Mixed Forest",
  prop_urban            = "Urban",
  prop_water            = "Open Water",
  prop_wetland          = "Wetland",
  prop_grassland        = "Grassland",
  prop_savanna          = "Savanna",
  prop_woody_savanna    = "Woody Savanna",
  prop_crop_nat_mosaic  = "Crop / Natural Mosaic"
)

plot_rsf_slopes <- function(res_obj, radius_km, out_dir, xlim_range = c(-25, 25)) {
  dir.create(out_dir, showWarnings = FALSE)
  
  slope_df <- res_obj$all_slopes %>%
    mutate(
      Habitat = recode(landcover, !!!lc_labels),
      star    = ifelse(p.value < 0.05, "*", ""),
      star_x  = ifelse(
        slope >= 0,
        pmin(asymp.UCL + 1.2, xlim_range[2] - 0.8),
        pmax(asymp.LCL - 1.2, xlim_range[1] + 0.8)
      )
    )
  
  p_slopes <- ggplot(
    slope_df,
    aes(x = slope, y = reorder(Habitat, slope), colour = season)
  ) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    geom_errorbarh(
      aes(xmin = asymp.LCL, xmax = asymp.UCL),
      height = 0.25,
      position = position_dodge(width = 0.55)
    ) +
    geom_point(size = 2.2, position = position_dodge(width = 0.55)) +
    geom_text(
      aes(x = star_x, label = star),
      position = position_dodge(width = 0.55),
      size = 4.5,
      vjust = 0.75,
      show.legend = FALSE
    ) +
    facet_grid(
      behaviour ~ AnimalType,
      labeller = labeller(AnimalType = label_wrap_gen(12))
    ) +
    coord_cartesian(xlim = xlim_range) +
    scale_colour_manual(values = c("Spring" = "#1B7837", "Fall" = "#E66101")) +
    labs(
      x      = "Log-Odds Selection Slope",
      y      = NULL,
      colour = "Season"
    ) +
    theme_bw() +
    theme(
      strip.background = element_rect(fill = "grey95"),
      legend.position  = "top"
    )
  
  for (ext in c("png", "pdf")) {
    ggsave(
      file.path(out_dir, sprintf("fig2_slopes_%dkm.%s", radius_km, ext)),
      p_slopes,
      width  = 11,
      height = 7,
      dpi    = 300
    )
  }
  
  p_slopes
}

p_slopes_12km <- plot_rsf_slopes(res_12km, 12, "rsf_tables_12km", xlim_range = c(-25, 25))
p_slopes_50km <- plot_rsf_slopes(res_50km, 50, "rsf_tables_50km", xlim_range = c(-35, 30))


#the raw landcover composition plot

library(tidyr)

plot_raw_comp_pooled_season <- function(ds_obj, out_dir) {
  dir.create(out_dir, showWarnings = FALSE)
  radius_km <- ds_obj$radius_km
  
  subgroup_df <- ds_obj$rsf_data %>%
    pivot_longer(
      cols      = all_of(ds_obj$keep_lc),
      names_to  = "landcover",
      values_to = "prop"
    ) %>%
    mutate(
      Status  = factor(ifelse(used == 1, "Used", "Available"), levels = c("Used", "Available")),
      Habitat = factor(recode(landcover, !!!lc_labels), levels = names(lc_palette))
    ) %>%
    group_by(AnimalType, behaviour, Status, Habitat) %>%
    summarise(mean_prop = mean(prop, na.rm = TRUE), .groups = "drop")
  
  p <- ggplot(subgroup_df, aes(x = Status, y = mean_prop, fill = Habitat)) +
    geom_col(position = "stack", width = 0.65) +
    facet_grid(
      behaviour ~ AnimalType,
      labeller = labeller(AnimalType = label_wrap_gen(12))
    ) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    scale_fill_manual(values = lc_palette) +
    labs(x = NULL, y = "Mean Buffer Proportion", fill = "Land Cover") +
    theme_bw() +
    theme(
      strip.background = element_rect(fill = "grey95"),
      axis.text.x      = element_text(size = 9)
    )
  
  for (ext in c("png", "pdf")) {
    ggsave(file.path(out_dir, sprintf("raw_comp_guild_%dkm.%s", radius_km, ext)), p, width = 10, height = 6.5, dpi = 300)
  }
  p
}

p_guild_12km <- plot_raw_comp_pooled_season(ds_12km, "rsf_tables_12km")
p_guild_50km <- plot_raw_comp_pooled_season(ds_50km, "rsf_tables_50km")
