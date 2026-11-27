# script to create biased correlated random walks for sensitivity testing
# will create one for spring, and one for fall

#====================================================================
#  Calibrate directional bias (kappa) from empirical flight bearings
#====================================================================

library(dplyr)
library(sf)
library (lubridate)

#kappa = a measure of how closely the bird sticks to North/South
# k = 0, completely random direction
# k = 0.5 - 1, heads loosely north but pretty wide
# k = 1.5 - 3, mainly northward flight, some deviations
# k = >5 sticks to North

calculate_kappa <- function(flights_sf, season = "Spring") {
  
  # Set the main migration direction in radians:
  #    0 radians = Due North (Spring)
  #    pi radians = Due South (Fall)
  target_rad <- if (grepl("Spring", 
                          season, 
                          ignore.case = TRUE)) 0 else pi
  
  # Drop spatial geometry 
  df <- st_drop_geometry(flights_sf)
  
  # Convert degrees (coordinates) to radians 
  rad  <- pi / 180
  phi1 <- df$lat_previous * rad # previous tower latitude
  phi2 <- df$lat * rad # current tower latitude
  dlon <- (df$lon - df$lon_previous) * rad # Change in longitude to account
  #for longitude distortion at the poles
  
  # Calculate the compass bearing (in radians, -pi to +pi) for every row
  bearings <- atan2(
    sin(dlon) * cos(phi2), #spherical law of sines (E/W)
    cos(phi1) * sin(phi2) - sin(phi1) * cos(phi2) * cos(dlon) ## Spherical cosine identity (N/S)
  )
  
  # Measure how aligned the real flights are with due North (Spring) or due South (Fall).
  # R_proj ranges from 0 (no directional alignment) to 1 (straight due North/South).
  R_proj <- max(0.01, 
                min(0.95, 
                    mean(cos(bearings - target_rad), 
                         na.rm = TRUE)))
  
  # R_proj into the von Mises concentration parameter 'kappa' (Banerjee et al. 2005)
  kappa <- (R_proj * (2 - R_proj^2)) / (1 - R_proj^2)
  
  message(sprintf("[%s] Calculated kappa = %.2f (directional alignment = %.2f)",
                  season, kappa, R_proj))
  return(kappa)
}

##############################
# running the kappa calculation function

#spring nocturnal birds
spring_noc_kappa <- calculate_kappa(flights_sf = flight_noc_bird.pj, 
                              season = "Spring Migration")
#spring nocturnal takeoff
spring_takeoff_kappa <- calculate_kappa(flights_sf = flight_noc_takeoff.pj, 
                                        season = "Spring Migration")
#spring nocturnal landing
spring_land_kappa <- calculate_kappa(flights_sf = flight_noc_land.pj, 
                                        season = "Spring Migration")
#spring diurnal birds
spring_day_kappa <- calculate_kappa(flights_sf = day_birds.pj, 
                                     season = "Spring Migration")
#spring bats
spring_bats_kappa <- calculate_kappa(flights_sf = all_bats.pj, 
                                    season = "Spring Migration")
#fall nocturnal birds
fall_noc_kappa <- calculate_kappa(flights_sf = fall_noc_bird, 
                                    season = "Fall Migration")
#Fall nocturnal takeoff
fall_takeoff_kappa <- calculate_kappa(flights_sf = fall_takeoff_bird, 
                                        season = "Fall Migration")
#Fall nocturnal landing
fall_land_kappa <- calculate_kappa(flights_sf = fall_land_bird, 
                                     season = "Fall Migration")
#Fall diurnal birds
fall_day_kappa <- calculate_kappa(flights_sf = fall_day_bird, 
                                    season = "Fall Migration")
#Fall bats
fall_bats_kappa <- calculate_kappa(flights_sf = fall_bats, 
                                     season = "Fall Migration")


# ==============================================================================
# Continuous-Space Biased random walk + Tower Detection
# ==============================================================================
library(dplyr)
library(sf)
library(circular)

# Create the station file for plotting later (run once)
stations <- read.csv("StationDownloads/Motus-data-region-undefined_stations_downloaded-2026-09-09.csv")
stations.sf <- st_as_sf(stations,
                        coords = c("longitude", "latitude"),
                        crs = 4326)
stations_pj <- st_transform(stations.sf, crs = 3978)

GLWatershed <- st_read("./greatlakes_subbasins/greatlakes_subbasins.shp", quiet = TRUE)
GLWS_proj2 <- st_transform(GLWatershed, crs = 3978)

# Filter points outside of the watershed
stations_pj2 <- stations_pj %>%
  st_filter(GLWS_proj2)

##################################################################

#the function 
run_great_lakes_brw <- function(
    true_flights_sf,            # True Motus flights (sf) for one group
    study_poly_sf = GLWS_proj2, # Great Lakes watershed polygon (EPSG:3978)
    towers_sf = stations_pj2,   # Filtered watershed station towers (EPSG:3978)
    season = "Spring",          # "Spring" (flies North, +pi/2) or "Fall" (flies South, -pi/2)
    n_reps = 50,                # Monte Carlo replicates per individual (50 for large groups, 100-200 for small)
    start_lat_spring = 39.9,    # Fixed starting latitude for Spring (39.9°N)
    start_lat_fall = 50.9,      # Fixed starting latitude for Fall (50.9°N)
    kappa_range = c(2.5, 4.5),  # Per-track N/S concentration range (±30° to ±43° cone)
    s_mean_kmh = NULL,          # Automatically calculated per group from true_flights_sf
    s_sd_kmh = NULL,            # Automatically calculated per group from true_flights_sf
    step_mins = 10,             # Minutes per simulation step (10 mins)
    target_dist_km = 2000,      # Target cumulative distance (km) so even slow groups cross the basin
    r_detect_km = 10,           # Tower detection radius (10 km)
    p_detect = 0.85,            # Base detection probability when inside radius
    seed = 123,
    chunk_size = 25             # Runs 25 reps at a time so R never hits RAM swap
) {
  set.seed(seed)
  
  # Calculate flight speed mean & SD from true_flights_sf per group
  if (is.null(s_mean_kmh) || is.null(s_sd_kmh)) {
    speed_col <- intersect(c("speedKmH", "step_speed_kmh", "speed_kmh", "speed", "rate_kmh"), names(true_flights_sf))[1]
    if (is.na(speed_col)) {
      stop("Could not find a speed column in true_flights_sf; pass s_mean_kmh / s_sd_kmh or check column name.")
    }
    group_speeds <- true_flights_sf[[speed_col]]
    group_speeds <- group_speeds[is.finite(group_speeds) & group_speeds > 0 & group_speeds < 150]
    if (is.null(s_mean_kmh)) s_mean_kmh <- mean(group_speeds, na.rm = TRUE)
    if (is.null(s_sd_kmh))   s_sd_kmh   <- sd(group_speeds, na.rm = TRUE)
  }
  
  # Time & directional setup (scales max_hours automatically by group speed)
  step_hours <- step_mins / 60
  max_hours  <- target_dist_km / s_mean_kmh
  n_steps    <- as.integer(max_hours / step_hours)
  is_spring  <- grepl("Spring", season, ignore.case = TRUE)
  target_dir <- if (is_spring) pi / 2 else -pi / 2
  
  # set start point to 39.9N (Spring) or 50.9N (Fall)
  true_starts_df <- true_flights_sf %>%
    st_drop_geometry() %>%
    group_by(tagDeployID) %>%
    slice(1) %>%
    ungroup() %>%
    mutate(
      ID            = row_number(),
      sim_start_lon = lon_previous,
      sim_start_lat = if (is_spring) {
        start_lat_spring
      } else {
        pmax(lat_previous, start_lat_fall)
      }
    )
  
  # Keep individual species & deployment timestamp metadata for downstream prioritizr pipeline
  ind_meta <- true_starts_df %>%
    dplyr::select(ID, tagDeployID, species, tsEnd_dt)
  
  start_coords <- st_as_sf(true_starts_df, coords = c("sim_start_lon", "sim_start_lat"), crs = 4326) %>%
    st_transform(3978) %>%
    st_coordinates()
  
  n_animals <- nrow(start_coords)
  
  # Build effort-weighted tower buffers
  effort_rds <- ifelse(is_spring, "SpringDepsDuration.rds", "FallDepsDuration.rds")
  
  station_effort_summary <- readRDS(effort_rds) %>%
    group_by(stationID) %>%
    summarise(active_days = sum(active_days, na.rm = TRUE), .groups = "drop") %>%
    filter(active_days > 0)
  
  tow_buffers <- towers_sf %>%
    filter(isBadStation == "false", nAnt > 0) %>%
    inner_join(station_effort_summary, by = "stationID") %>%
    mutate(
      effort_scale = log(active_days + 1) / max(log(active_days + 1), na.rm = TRUE),
      p_det_eff    = p_detect * effort_scale
    ) %>%
    select(stationID, name, p_det_eff) %>%
    st_buffer(dist = r_detect_km * 1000)
  
  tow_bbox  <- st_bbox(tow_buffers)
  tow_meta  <- st_drop_geometry(tow_buffers)
  zero_circ <- circular::circular(0)
  
  # Simulate all tracks in lightweight chunks so peak RAM stays low
  rep_chunks   <- split(seq_len(n_reps), ceiling(seq_len(n_reps) / chunk_size))
  flights_list <- vector("list", length(rep_chunks))
  
  for (c_idx in seq_along(rep_chunks)) {
    reps_sub <- rep_chunks[[c_idx]]
    n_sub    <- length(reps_sub)
    n_tracks <- n_animals * n_sub
    
    track_id  <- rep(seq_len(n_animals), times = n_sub)
    track_rep <- rep(reps_sub, each = n_animals)
    
    x0_vec <- start_coords[track_id, 1]
    y0_vec <- start_coords[track_id, 2]
    
    ind_kappa <- runif(n_tracks, min = min(kappa_range), max = max(kappa_range))
    ind_dir   <- rnorm(n_tracks, mean = target_dir, sd = pi / 16)
    
    # Matrix of step lengths (rows = n_steps - 1, cols = n_tracks)
    v_mat <- matrix(
      pmax(500, rnorm((n_steps - 1) * n_tracks, mean = s_mean_kmh, sd = s_sd_kmh) * step_hours * 1000),
      nrow = n_steps - 1,
      ncol = n_tracks
    )
    
    # Matrix of turning angles around each track's preferred heading (von Mises deviations + ind_dir)
    # Draws von Mises deviations centered at 0 for each track's kappa, then adds ind_dir
    dev_mat <- vapply(
      ind_kappa,
      function(k) as.numeric(circular::rvonmises(n_steps - 2, mu = zero_circ, kappa = k)),
      numeric(n_steps - 2)
    )
    theta_mat <- rbind(ind_dir, sweep(dev_mat, 2, ind_dir, "+"))
    
    # Cumulative X and Y positions across all tracks simultaneously
    dx_mat <- v_mat * cos(theta_mat)
    dy_mat <- v_mat * sin(theta_mat)
    
    x_mat <- rbind(x0_vec, sweep(apply(dx_mat, 2, cumsum), 2, x0_vec, "+"))
    y_mat <- rbind(y0_vec, sweep(apply(dy_mat, 2, cumsum), 2, y0_vec, "+"))
    
    brw_sub <- data.frame(
      rep       = rep(track_rep, each = n_steps),
      ID        = rep(track_id, each = n_steps),
      kappa_sim = rep(ind_kappa, each = n_steps),
      time_mins = rep((0:(n_steps - 1)) * step_mins, times = n_tracks),
      x_flight  = as.vector(x_mat),
      y_flight  = as.vector(y_mat)
    )
    
    # Pre-filter points to tower bounding box before sf spatial intersection (massive speedup)
    brw_candidates <- brw_sub %>%
      filter(
        x_flight >= tow_bbox["xmin"], x_flight <= tow_bbox["xmax"],
        y_flight >= tow_bbox["ymin"], y_flight <= tow_bbox["ymax"]
      )
    
    if (nrow(brw_candidates) > 0) {
      brw_sf  <- st_as_sf(brw_candidates, coords = c("x_flight", "y_flight"), crs = 3978, remove = FALSE)
      hits    <- st_intersects(brw_sf, tow_buffers)
      hit_idx <- rep(seq_along(hits), lengths(hits))
      buf_idx <- unlist(hits)
      
      detects_sub <- bind_cols(brw_candidates[hit_idx, ], tow_meta[buf_idx, ]) %>%
        mutate(detect = rbinom(n(), size = 1, prob = p_det_eff)) %>%
        filter(detect == 1) %>%
        arrange(rep, ID, time_mins)
      
      # convert to station-to-station flights
      flights_list[[c_idx]] <- detects_sub %>%
        group_by(rep, ID) %>%
        # If a bird is inside two overlapping tower buffers at the exact same timestamp, keep the higher-effort tower
        arrange(rep, ID, time_mins, desc(p_det_eff)) %>%
        distinct(rep, ID, time_mins, .keep_all = TRUE) %>%
        filter(stationID != lag(stationID, default = -999999)) %>%
        mutate(
          stationID_prev = lag(stationID),
          name_prev      = lag(name),
          x_prev         = lag(x_flight),
          y_prev         = lag(y_flight),
          time_prev_mins = lag(time_mins)
        ) %>%
        filter(!is.na(stationID_prev)) %>%
        ungroup()
    }
    
    rm(v_mat, dev_mat, theta_mat, x_mat, y_mat, brw_sub, brw_candidates)
    gc()
  }
  
  sim_flights_df <- bind_rows(flights_list) %>%
    left_join(ind_meta, by = "ID")
  
  # Convert station-to-station segments into LINESTRING sf ready for prioritizrPrep_pipeline()
  wkt_lines <- sprintf(
    "LINESTRING(%f %f, %f %f)",
    sim_flights_df$x_prev, sim_flights_df$y_prev,
    sim_flights_df$x_flight, sim_flights_df$y_flight
  )
  
  sim_flights_sf <- st_sf(
    sim_flights_df,
    geometry = st_as_sfc(wkt_lines, crs = st_crs(true_flights_sf))
  )
  
  return(sim_flights_sf) # Station-to-station flights (sf) ready for prioritizrPrep_pipeline
}


###############################

# running the function 

### spring nocturnal birds
spring_noc <- st_read("flight_noc_bird.pj.gpkg")

spring_noc_sim <- run_great_lakes_brw(
  true_flights_sf = spring_noc,
  season = "Spring",
  n_reps = 50,
  seed = 101
)
saveRDS(spring_noc_sim, "spring_noc_sim.rds")

# Free RAM before running the next group
rm(spring_noc, spring_noc_sim)
gc()

### spring take off birds
spring_takeoff <- st_read("flight_noc_takeoff.pj.gpkg")

spring_takeoff_sim <- run_great_lakes_brw(
  true_flights_sf = spring_takeoff,
  season = "Spring",
  n_reps = 200,
  seed = 102
)

# Save only the station-to-station flight paths table
saveRDS(spring_takeoff_sim, "spring_takeoff_sim.rds")

# Free RAM before running the next group
rm(spring_takeoff, spring_takeoff_sim)
gc()

### spring landing birds
spring_land <- st_read("flight_noc_land.pj.gpkg")

spring_land_sim <- run_great_lakes_brw(
  true_flights_sf = spring_land,
  season = "Spring",
  n_reps = 200,
  seed = 103
)

# Save only the station-to-station flight paths table
saveRDS(spring_land_sim, "spring_land_sim.rds")

# Free RAM before running the next group
rm(spring_land, spring_land_sim)
gc()

### spring day birds 

spring_day <- st_read("day_birds.pj.gpkg")

spring_day_sim <- run_great_lakes_brw(
  true_flights_sf = spring_day,
  season = "Spring",
  n_reps = 200,
  seed = 103
)

# Save only the station-to-station flight paths table
saveRDS(spring_day_sim, "spring_day_sim.rds")

# Free RAM before running the next group
rm(spring_day, spring_day_sim)
gc()

### spring bats

spring_bats <- st_read("all_bats.pj.gpkg")

spring_bats_sim <- run_great_lakes_brw(
  true_flights_sf = spring_bats,
  season = "Spring",
  n_reps = 200,
  seed = 104
)

# Save only the station-to-station flight paths table
saveRDS(spring_bats_sim, "spring_bats_sim")

# Free RAM before running the next group
rm(spring_bats, spring_bats_sim)
gc()

##### Fall

### fall nocturnal birds
fall_noc <- st_read("fall_all_Bird_nocturnal.gpkg")

fall_noc_sim <- run_great_lakes_brw(
  true_flights_sf = fall_noc,
  season = "Fall",
  n_reps = 50,
  seed = 105
)
saveRDS(fall_noc_sim, "fall_noc_sim.rds")

# Free RAM before running the next group
rm(fall_noc, fall_noc_sim)
gc()

### fall takeoff birds
fall_takeoff <- st_read("fall_takeoff_Bird_nocturnal.gpkg")

fall_takeoff_sim <- run_great_lakes_brw(
  true_flights_sf = fall_takeoff,
  season = "Fall",
  n_reps = 200,
  seed = 106
)
saveRDS(fall_takeoff_sim, "fall_takeoff_sim.rds")

# Free RAM before running the next group
rm(fall_takeoff, fall_takeoff_sim)
gc()

### fall landing birds
fall_land <- st_read("fall_land_Bird_nocturnal.gpkg")

fall_land_sim <- run_great_lakes_brw(
  true_flights_sf = fall_land,
  season = "Fall",
  n_reps = 200,
  seed = 107
)
saveRDS(fall_land_sim, "fall_land_sim.rds")

# Free RAM before running the next group
rm(fall_land, fall_land_sim)
gc()

### fall day birds

fall_day <- st_read("fall_all_Bird_diurnal.gpkg")
fall_day_sim <- readRDS("fall_day_sim.rds")

fall_day_sim <- run_great_lakes_brw(
  true_flights_sf = fall_day,
  season = "Fall",
  n_reps = 200,
  seed = 108
)
saveRDS(fall_day_sim, "fall_day_sim.rds")

# Free RAM before running the next group
rm(fall_day, fall_day_sim)
gc()

### Fall bats

fall_bats <- st_read("fall_bat_Bat_unclassified.gpkg")

fall_bats_sim <- run_great_lakes_brw(
  true_flights_sf = fall_bats,
  season = "Fall",
  n_reps = 200,
  seed = 108
)
saveRDS(fall_bats_sim, "fall_bats_sim.rds")

# Free RAM before running the next group
rm(fall_bats, fall_bats_sim)
gc()

