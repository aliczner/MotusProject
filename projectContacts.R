# summarize the detections by project to contact data owners

library(dplyr)

project_outreach <- flightInfo_geo %>%
  filter(flight_type == "flight", !isTestTag %in% TRUE) %>%
  group_by(tagProjectID) %>%
  summarise(
    n_steps      = n(),
    n_flights    = n_distinct(paste(tagDeployID, flight_ID)),
    n_tags       = n_distinct(tagDeployID),
    n_species    = n_distinct(species),
    species_list = paste(sort(unique(species)), collapse = ", "),
    seasons      = paste(sort(unique(na.omit(season))), collapse = ", "),
    year_min     = min(year_start, na.rm = TRUE),
    year_max     = max(year_end, na.rm = TRUE),
    n_stations   = n_distinct(c(
      stationID[!is.na(stationID)],
      previousStationID[!is.na(previousStationID)]
    )),
    .groups = "drop"
  ) %>%
  arrange(desc(n_steps)) %>%
  mutate(
    motus_project_url = paste0("https://motus.org/data/project?id=", tagProjectID)
  )

write.csv(project_outreach, "Motus_TagProject_Outreach.csv", row.names = FALSE)


library(motus)
library(dplyr)

# Check exact arguments for metadata retrieval in your installed version of `motus`
args(motus::metadata)

# Authenticate with your Motus credentials (prompting or passing your login)
# Example pattern — check `?motus::metadata` for exact parameter names in your version:
proj_ids <- unique(na.omit(project_outreach$tagProjectID))