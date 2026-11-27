# Comparison between the true flights and the random walk flights


library(dplyr)
library(terra)

# Helper to load all scenario .rds files in a folder and compute proportion selected (0 to 1)
calc_sel_freq <- function(folder_path) {
  rds_files <- list.files(folder_path, pattern = "^scenario_.*\\.rds$", 
                          full.names = TRUE)
  if (length(rds_files) == 0) stop("No scenario .rds files found in: ",
                                   folder_path)
  
  sol_list <- lapply(rds_files, 
                     function(f) {
    obj <- readRDS(f)
    terra::unwrap(obj$solution_raster)
  })
  
  sol_stack <- rast(sol_list)
  sel_freq <- sum(sol_stack, na.rm = TRUE) / nlyr(sol_stack)
  return(sel_freq)
}

null_base <- file.path("prioritizrOutput", "biasWalk")
obs_base  <- file.path("prioritizrOutput", "effortCorrected")

seasons <- list.dirs(null_base, 
                     full.names = FALSE, 
                     recursive = FALSE)
comparison_summary <- data.frame()

for (s in seasons) {
  groups <- list.dirs(file.path(null_base, s), 
                      full.names = FALSE, 
                      recursive = FALSE)
  
  for (g in groups) {
    obs_dir  <- file.path(obs_base, s, g)
    null_dir <- file.path(null_base, s, g)
    
    if (!dir.exists(obs_dir)) {
      warning(sprintf("Skipping %s - %s: matching observed folder not found at %s", s, g, obs_dir))
      next
    }
    
    sf_obs  <- calc_sel_freq(obs_dir)
    sf_null <- calc_sel_freq(null_dir)
    
    # Subtract BiasWalk from Observed (True Flights - Random Walk)
    delta_sf <- sf_obs - sf_null
    names(delta_sf) <- paste0("delta_", g, "_", s)
    
    # Mask background cells never selected in either model
    either_selected <- (sf_obs > 0) | (sf_null > 0)
    delta_sf_masked <- mask(delta_sf, either_selected, maskvalues = FALSE)
    
    # Save difference raster inside the biasWalk group folder
    out_tif <- file.path(null_dir, sprintf("delta_selection_freq_%s_%s.tif", g, s))
    writeRaster(delta_sf_masked, out_tif, overwrite = TRUE)
    
    # Record spatial correlation on active cells for your results summary
    vals_df <- values(c(sf_obs, sf_null), mat = TRUE)
    active_rows <- which(vals_df[, 1] > 0 | vals_df[, 2] > 0)
    r_val <- cor(vals_df[active_rows, 1], vals_df[active_rows, 2], method = "spearman")
    
    comparison_summary <- rbind(comparison_summary, data.frame(
      season       = s,
      group        = g,
      spearman_rho = round(r_val, 3),
      mean_delta   = round(mean(vals_df[active_rows, 1] - vals_df[active_rows, 2], na.rm = TRUE), 3),
      output_file  = out_tif
    ))
    
    message(sprintf("Saved difference raster: %s (Spearman rho = %.3f)", out_tif, r_val))
  }
}

print(comparison_summary)
write.csv(comparison_summary, file.path(null_base, "obs_vs_biasWalk_summary.csv"), row.names = FALSE)


#=========================================================
# Delta Selection Frequency Plot (Effort-Corrected - BiasWalk)
#=========================================================
library(terra)
library(sf)
library(maptiles)
library(ggplot2)
library(tidyterra)

# 1Load stations & watershed
stations <- read.csv("StationDownloads/Motus-data-region-undefined_stations_downloaded-2026-09-09.csv")
stations.sf <- st_as_sf(stations,
                        coords = c("longitude", "latitude"),
                        crs = 4326)
stations_pj <- st_transform(stations.sf, crs = 3978)

GLWatershed <- st_read("./greatlakes_subbasins/greatlakes_subbasins.shp", quiet = TRUE)
GLWS_proj2 <- st_transform(GLWatershed, crs = 3978)

stations_pj2 <- stations_pj %>%
  st_filter(GLWS_proj2)

# basemap tiles 
smaller_extent <- st_as_sfc(st_bbox(
  c(xmin = -94.46, 
    xmax = -74.24, 
    ymin = 40, 
    ymax = 48), 
  crs = 4326
))
smaller_extent.pj <- st_transform(smaller_extent, crs = 3978)

tiles <- get_tiles(
  x = smaller_extent.pj, 
  provider = "Esri.WorldGrayCanvas", 
  zoom = 8, 
  crop = TRUE
)
b <- st_bbox(tiles)

# Helper to compute 0-1 selection frequency from scenario .rds files
calc_sel_freq <- function(folder_path) {
  scenario_files <- list.files(path = folder_path, 
                               pattern = "^scenario_.*\\.rds$", 
                               full.names = TRUE)
  if (length(scenario_files) == 0) {
    stop(sprintf("No scenario files found in directory: '%s'", folder_path))
  }
  
  first_data <- readRDS(scenario_files[1])
  sum_raster <- terra::unwrap(first_data$solution_raster)
  
  if (length(scenario_files) > 1) {
    for (i in 2:length(scenario_files)) {
      data <- readRDS(scenario_files[i])
      r <- terra::unwrap(data$solution_raster)
      sum_raster <- sum_raster + r
    }
  }
  
  return(sum_raster / length(scenario_files))
}

#plotting function
plot_discrete_comparison <- function(group_name,
                                     season = "Spring",
                                     include_stations = TRUE) {
  
  obs_dir  <- file.path("prioritizrOutput", "effortCorrected", season, group_name)
  null_dir <- file.path("prioritizrOutput", "biasWalk",        season, group_name)
  
  message(sprintf("Creating discrete overlap map for [%s - %s]...", group_name, season))
  
  freq_obs  <- calc_sel_freq(obs_dir)
  freq_null <- calc_sel_freq(null_dir)
  
  # Any cell selected in >= 1 scenario (freq > 0)
  obs_any  <- freq_obs  > 0
  null_any <- freq_null > 0
  
  # 1 = Null Model Only, 2 = Observed Only, 3 = Both Models (any overlap)
  cat_raster <- obs_any * 2 + null_any * 1
  cat_raster[cat_raster == 0] <- NA  # Keep unvisited background transparent
  
  levels(cat_raster) <- data.frame(
    id = c(1, 2, 3),
    category = c("Null Model Only", "Observed Only", "Both Models")
  )
  
  # Crop to your exact mapping extent
  cat_cropped <- terra::crop(cat_raster, 
                             ext(b["xmin"], b["xmax"], b["ymin"], b["ymax"]))
  
  cat_colours <- c(
    "Null Model Only" = "#6290C8",  # Blue
    "Observed Only"   = "#DF2935",  # Red
    "Both Models"     = "#7E007B"   # Purple (Blue + Red overlap)
  )
  
  p_cat <- ggplot() +
    geom_spatraster_rgb(data = tiles, maxcell = 500000) +
    geom_spatraster(data = cat_cropped, 
                    na.rm = TRUE,
                    maxcell = 500000) + 
    scale_fill_manual(
      values       = cat_colours,
      name         = "Priority Selection",
      na.value     = "transparent",
      na.translate = FALSE
    )
  
  if (include_stations) {
    p_cat <- p_cat +
      geom_sf(
        data   = stations_pj2, 
        color  = "black",
        fill   = NA,
        size   = 2,
        stroke = 0.3,
        shape  = 21
      )
  }
  
  p_cat <- p_cat +
    labs(
      title    = paste("Spatial Priority Overlap (Observed vs. Null):", group_name),
      subtitle = paste("Season:", season, "| Any scenario selected")
    ) +
    theme_minimal() +
    coord_sf(
      xlim   = c(b["xmin"], b["xmax"]), 
      ylim   = c(b["ymin"], b["ymax"]), 
      expand = FALSE
    )
  
  pdf_filename <- file.path(null_dir,
                            paste0("Discrete_Overlap_Map_", group_name, ".pdf"))
  ggsave(pdf_filename, plot = p_cat, width = 8, height = 6)
  
  # Compute cell counts and % breakdown for your manuscript table
  counts <- terra::freq(cat_raster)
  counts$season <- season
  counts$group  <- group_name
  counts$pct    <- round(100 * counts$count / sum(counts$count), 1)
  
  message(sprintf("Discrete overlap map saved to '%s'", pdf_filename))
  return(list(plot = p_cat, stats = counts))
}

#loop over scenarios

seasons <- c("Spring", "Fall")
groups  <- c("nocturnal_birds", "nocturnal_takeoff", "nocturnal_land", "day_birds", "bats")

all_stats <- list()

for (s in seasons) {
  for (g in groups) {
    res <- plot_discrete_comparison(group_name = g, season = s, include_stations = TRUE)
    all_stats[[length(all_stats) + 1]] <- res$stats
  }
}

overlap_summary <- do.call(rbind, all_stats)
print(overlap_summary)
write.csv(overlap_summary,
          file.path("prioritizrOutput", "biasWalk", "discrete_overlap_summary.csv"),
          row.names = FALSE)
