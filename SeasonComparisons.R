# comparing the solutions for spring and fall

#================================================
# within group comparisons
#================================================
library(terra)     
library(sf)        
library(dplyr)     
library(ggplot2)   
library(tidyterra) 
library(maptiles)

compare_selection_frequency <- function(group_name) {
  
  # Point directly to effortCorrected/<Season>/<Group>
  spring_dir <- file.path("prioritizrOutput", 
                          "effortCorrected",
                          "Spring", 
                          group_name)
  fall_dir   <- file.path("prioritizrOutput", 
                          "effortCorrected",
                          "Fall", 
                          group_name)
  
  if (!dir.exists(spring_dir) || !dir.exists(fall_dir)) {
    stop(sprintf("Directory missing. Checked:\n- Spring: %s\n- Fall: %s", 
                 spring_dir, 
                 fall_dir))
  }
  
  # Load Spring files and calc frequency
  spring_files <- list.files(path = spring_dir, 
                             pattern = "^scenario_.*\\.rds$", 
                             full.names = TRUE)
  if (length(spring_files) == 0) stop(sprintf("No Spring scenarios found for %s", 
                                              group_name))
  
  first_spring <- readRDS(spring_files[1])
  spring_sum <- terra::unwrap(first_spring$solution_raster)
  if (length(spring_files) > 1) {
    for (i in 2:length(spring_files)) {
      spring_sum <- spring_sum + terra::unwrap(readRDS(spring_files[i])$solution_raster)
    }
  }
  spring_freq <- spring_sum / length(spring_files)
  
  # Load Fall files and calc frequency
  fall_files <- list.files(path = fall_dir, 
                           pattern = "^scenario_.*\\.rds$", 
                           full.names = TRUE)
  if (length(fall_files) == 0) stop(sprintf("No Fall scenarios found for %s", 
                                            group_name))
  
  first_fall <- readRDS(fall_files[1])
  fall_sum <- terra::unwrap(first_fall$solution_raster)
  if (length(fall_files) > 1) {
    for (i in 2:length(fall_files)) {
      fall_sum <- fall_sum + terra::unwrap(readRDS(fall_files[i])$solution_raster)
    }
  }
  fall_freq <- fall_sum / length(fall_files)
  
  # Define extent bounding box (-94.46 to -74.24 Lon, 40 to 48 Lat in EPSG 3978)
  bbox_wgs84 <- sf::st_bbox(c(xmin = -94.46,
                              xmax = -74.24, 
                              ymin = 40, 
                              ymax = 48), 
                            crs = 4326)
  bbox_proj  <- sf::st_transform(sf::st_as_sfc(bbox_wgs84), 
                                 crs = 3978)
  
  # Fetch the Esri background tiles
  tiles <- maptiles::get_tiles(
    x = bbox_proj, 
    provider = "Esri.WorldGrayCanvas", 
    zoom = 8, 
    crop = TRUE
  )
  
  # Get bounding box directly from the tiles
  b <- sf::st_bbox(tiles)
  
  # Crop and align rasters to the tile bounding box
  spring_cropped <- terra::crop(spring_freq, 
                                terra::ext(b["xmin"], 
                                           b["xmax"], 
                                           b["ymin"], 
                                           b["ymax"]))
  fall_cropped <- terra::crop(fall_freq, terra::ext(b["xmin"], 
                                                    b["xmax"], 
                                                    b["ymin"], 
                                                    b["ymax"]))
  fall_aligned <- terra::resample(fall_cropped, 
                                  spring_cropped, 
                                  method = "near")
  
  # Classification of pixels (any overlap across scenarios -> Both Seasons)
  cat_raster <- spring_cropped * 0
  
  s_valid <- !is.na(spring_cropped) & (spring_cropped > 0)
  f_valid <- !is.na(fall_aligned) & (fall_aligned > 0)
  
  is_both   <- s_valid & f_valid
  is_spring <- s_valid & !f_valid
  is_fall   <- !s_valid & f_valid
  
  cat_raster[is_spring] <- 1
  cat_raster[is_fall]   <- 2
  cat_raster[is_both]   <- 3
  cat_raster[!(is_spring | is_fall | is_both)] <- NA
  
  # Convert to factor 
  cat_raster <- as.factor(cat_raster)
  levels(cat_raster) <- data.frame(
    id = c(1, 2, 3), 
    category = c("Spring Only", "Fall Only", "Both Seasons")
  )
  names(cat_raster) <- "Seasonality"
  
  # Plot with na.translate = FALSE to make background fully transparent
  p <- ggplot() +
    tidyterra::geom_spatraster_rgb(data = tiles) +
    tidyterra::geom_spatraster(data = cat_raster, na.rm = TRUE, alpha = 0.9) + 
    scale_fill_manual(
      values = c(
        "Spring Only"  = "#2E5266", 
        "Fall Only"    = "#E9C46A", 
        "Both Seasons" = "#519872"
      ),
      name = "Migration Seasonality",
      na.value = "transparent",
      na.translate = FALSE,
      drop = FALSE
    ) +
    theme_minimal() +
    coord_sf(
      crs = 3978,
      xlim = c(b["xmin"], b["xmax"]), 
      ylim = c(b["ymin"], b["ymax"]), 
      expand = FALSE
    ) 
  
  # Save output inside effortCorrected/Seasonal_Comparisons
  output_dir <- file.path("prioritizrOutput", 
                          "effortCorrected",
                          "Seasonal_Comparisons")
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  
  pdf_filename <- file.path(output_dir, paste0("Selection_Cat_Comparison_", 
                                               group_name, 
                                               ".pdf"))
  ggsave(pdf_filename, plot = p, width = 8, height = 6)
  
  message(sprintf("Categorical selection comparison map successfully saved to '%s'", 
                  pdf_filename))
  return(p)
}

# Run with the standardized group names
compare_selection_frequency(group_name = "nocturnal_birds")
compare_selection_frequency(group_name = "nocturnal_takeoff")
compare_selection_frequency(group_name = "nocturnal_land")
compare_selection_frequency(group_name = "day_birds")
compare_selection_frequency(group_name = "bats")

#===========================================================
# identifying seasonal comparisons
#===========================================================
library(terra)    
library(sf)       
library(maptiles)
library(tidyterra)  
library(ggplot2)

synthesize_migration_hotspots <- function() {
  
  # removing take off and landing
  guilds <- c("nocturnal_birds", "day_birds", "bats")
  
  # Mean frequency across scenarios for a group/season
  get_group_freq <- function(dir_path) {
    files <- list.files(path = dir_path, 
                        pattern = "^scenario_.*\\.rds$", 
                        full.names = TRUE)
    if (length(files) == 0) stop(sprintf("No scenarios found in %s", 
                                         dir_path))
    
    sum_rast <- terra::unwrap(readRDS(files[1])$solution_raster)
    if (length(files) > 1) {
      for (i in 2:length(files)) {
        sum_rast <- sum_rast + terra::unwrap(readRDS(files[i])$solution_raster)
      }
    }
    return(sum_rast / length(files))
  }
  
  # Define extent bounding box (-94.46 to -74.24 Lon, 40 to 48 Lat in EPSG 3978)
  bbox_wgs84 <- sf::st_bbox(c(xmin = -94.46, 
                              xmax = -74.24, 
                              ymin = 40, ymax = 48), 
                            crs = 4326)
  bbox_proj  <- sf::st_transform(sf::st_as_sfc(bbox_wgs84), 
                                 crs = 3978)
  
  # Esri background tiles
  tiles <- maptiles::get_tiles(x = bbox_proj, 
                               provider = "Esri.WorldGrayCanvas", 
                               zoom = 8, 
                               crop = TRUE)
  b <- sf::st_bbox(tiles)
  ext_template <- terra::ext(b["xmin"], 
                             b["xmax"], 
                             b["ymin"], 
                             b["ymax"])
  
  # Template raster from effortCorrected/Spring/nocturnal_birds
  sample_raw <- get_group_freq(file.path("prioritizrOutput", 
                                         "effortCorrected",
                                         "Spring", 
                                         "nocturnal_birds"))
  template_rast <- terra::rast(ext_template, 
                               resolution = terra::res(sample_raw), 
                               crs = "EPSG:3978")
  
  spring_rasters <- list()
  fall_rasters <- list()
  
  # Loop through, crop, and resample to template grid
  for (g in guilds) {
    s_dir <- file.path("prioritizrOutput", 
                       "effortCorrected",
                       "Spring", 
                       g)
    f_dir <- file.path("prioritizrOutput", 
                       "effortCorrected",
                       "Fall", 
                       g)
    
    # Load and crop Spring
    s_raw <- get_group_freq(s_dir)
    s_raw[s_raw < 0.5] <- 0
    s_raw[s_raw >= 0.5] <- 1
    s_crop <- terra::crop(s_raw, ext_template)
    s_resamp <- terra::resample(s_crop, 
                                template_rast, 
                                method = "near")
    
    # Load and crop Fall
    f_raw <- get_group_freq(f_dir)
    f_raw[f_raw < 0.5] <- 0
    f_raw[f_raw >= 0.5] <- 1
    f_crop <- terra::crop(f_raw, 
                          ext_template)
    f_resamp <- terra::resample(f_crop, 
                                template_rast, 
                                method = "near")
    
    spring_rasters[[g]] <- s_resamp
    fall_rasters[[g]] <- f_resamp
  }
  
  # Stack and sum across the 3 core groups within each season (0 to 3)
  spring_stack <- terra::rast(spring_rasters)
  fall_stack   <- terra::rast(fall_rasters)
  
  spring_hotspot <- terra::app(spring_stack, 
                               fun = "sum", 
                               na.rm = TRUE)
  fall_hotspot   <- terra::app(fall_stack, 
                               fun = "sum", 
                               na.rm = TRUE)
  
  # Fully combined master stack across all 6 group-season layers (0 to 6)
  master_stack <- c(spring_stack, 
                    fall_stack)
  master_hotspot <- terra::app(master_stack, 
                               fun = "sum", 
                               na.rm = TRUE)
  
  # Mask out zero-values so they become NAs
  spring_hotspot[spring_hotspot <= 0] <- NA
  fall_hotspot[fall_hotspot <= 0] <- NA
  master_hotspot[master_hotspot <= 0] <- NA
  
  spring_hotspot <- terra::as.factor(spring_hotspot)
  fall_hotspot <- terra::as.factor(fall_hotspot)
  master_hotspot <- terra::as.factor(master_hotspot)
  
  # Save rasters and PDFs inside effortCorrected/Synthesis
  out_dir <- file.path("prioritizrOutput", 
                       "effortCorrected",
                       "Synthesis")
  if (!dir.exists(out_dir)) dir.create(out_dir, 
                                       recursive = TRUE)
  
  terra::writeRaster(spring_hotspot, 
                     file.path(out_dir, 
                               "Spring_MultiGuild_Hotspots.tif"), 
                     overwrite = TRUE)
  terra::writeRaster(fall_hotspot, 
                     file.path(out_dir, 
                               "Fall_MultiGuild_Hotspots.tif"), 
                     overwrite = TRUE)
  terra::writeRaster(master_hotspot, 
                     file.path(out_dir, 
                               "Master_Invariant_Core_Refugia.tif"), 
                     overwrite = TRUE)
  
  # Plotting spring, fall, and both combined
  plot_hotspot <- function(rast_obj, 
                           title_text, 
                           filename_suffix) {
    
    p <- ggplot() +
      tidyterra::geom_spatraster_rgb(data = tiles) +
      tidyterra::geom_spatraster(data = rast_obj, 
                                 na.rm = TRUE, 
                                 alpha = 0.95) + 
      scale_fill_viridis_d(
        option = "inferno",
        direction = -1,
        begin = 0.05,
        end = 0.94,
        name = "Overlapping\nGroups",
        na.value = "transparent",
        na.translate = FALSE
      )   +
      theme_minimal() +
      coord_sf(
        crs = 3978,
        xlim = c(b["xmin"], 
                 b["xmax"]), 
        ylim = c(b["ymin"], 
                 b["ymax"]), 
        expand = FALSE
      ) +
      labs(title = title_text)
    
    pdf_path <- file.path(out_dir, 
                          paste0("Synthesis_", 
                                 filename_suffix, 
                                 ".pdf"))
    ggsave(pdf_path, 
           plot = p, 
           width = 8, 
           height = 6)
    return(p)
  }
  
  p_spring <- plot_hotspot(spring_hotspot, 
                           "Spring", 
                           "Spring_Hotspots")
  p_fall   <- plot_hotspot(fall_hotspot, 
                           "Fall", 
                           "Fall_Hotspots")
  p_master <- plot_hotspot(master_hotspot, 
                           "Both Seasons", 
                           "Master_Refugia")
  
  message("Discrete synthesis and plotting complete! Files saved to 'prioritizrOutput/effortCorrected/Synthesis/'")
  
  return(list(
    spring_raster = spring_hotspot, 
    fall_raster = fall_hotspot, 
    master_raster = master_hotspot,
    spring_plot = p_spring,
    fall_plot = p_fall,
    master_plot = p_master
  ))
}

hotspot_results <- synthesize_migration_hotspots()

