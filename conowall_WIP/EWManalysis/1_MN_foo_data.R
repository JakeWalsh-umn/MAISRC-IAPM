# last edited on 10/20/2026
# ==============================================================================
# SCRIPT 2: RECURRING PI SURVEY DATA CLEANING PIPELINE
# Purpose: Loads raw PI Charter station-level parquet data and the finalized
#          taxonomic reference table, converts submersed taxa to 0/1 presence,
#          builds station-level CMA_GROUP complexes, aggregates to lake-survey
#          level (PI_rake_dates), and computes Frequency of Occurrence (MN_foo).
# ==============================================================================

library(tidyverse)
library(lubridate)
library(arrow)

setwd("~/GitHub/MAISRC-IAPM")

# 1. Load inputs (parquet database, directory, and pre-built taxa lookup) ----
directory  <- read.csv("data/PICharterDirectory.csv")
taxa_xwalk <- read.csv("conowall_WIP/outputdata/clean_taxa_xwalk.csv")
db         <- read_parquet("data/db_unified_2026-02-12.parquet")

# 2. Define column groups by name ----
desc_cols <- intersect(directory$fieldNames[directory$Taxonomic == "N"], names(db))
submersed_cols  <- intersect(taxa_xwalk$TAXON[taxa_xwalk$is_submersed], names(db))
natives   <- taxa_xwalk$TAXON[taxa_xwalk$is_native & taxa_xwalk$is_submersed]

# Subset database to non-taxonomic metadata + submersed plant columns only
db_sub <- db %>%
  dplyr::select(all_of(c(desc_cols, submersed_cols)))

# 3. Convert station-level rake values to 0/1 presence-absence & build MC groups ----
db_sub_pa <- db_sub %>%
  mutate(
    across(all_of(submersed_cols), ~ {
      num_val <- suppressWarnings(as.numeric(.x))
      if_else(!is.na(num_val) & num_val > 0, 1L, 0L)
    }),
    SURVEY_START = ymd(SURVEY_START),
    survey_yr    = year(SURVEY_START),
    survey_month = month(SURVEY_START),
    depth_ft     = suppressWarnings(as.numeric(depth_ft))
  ) %>%
  mutate(
    # Station-level native richness computed BEFORE lumping taxa complexes
    native.rich = rowSums(across(any_of(natives)) == 1L, na.rm = TRUE),
    .before = RAKE_MAX
  )

# Automatically build every MC_groups defined in Script 1 at the station level
# Using rowSums(...) > 0 acts as a logical OR so co-occurring members count once per station
mc_map <- taxa_xwalk %>%
  filter(!is.na(MC_groups), is_submersed) %>%
  group_by(MC_groups) %>%
  summarise(members = list(TAXON), .groups = "drop")

for (i in seq_len(nrow(mc_map))) {
  grp_name <- mc_map$MC_groups[i]
  members  <- intersect(mc_map$members[[i]], names(db_sub_pa))
  
  if (length(members) > 0) {
    db_sub_pa[[grp_name]] <- as.integer(
      rowSums(db_sub_pa[, members, drop = FALSE], na.rm = TRUE) > 0
    )
  }
}

# Track both individual submersed species and the newly created CMA columns
MC_cols       <- intersect(mc_map$MC_groups, names(db_sub_pa))
all_taxon_cols <- c(submersed_cols, MC_cols)

# 4. Aggregate station rows into one row per lake-survey (PI_rake_dates) ----
PI_rake_dates <- db_sub_pa %>%
  group_by(DOW, SURVEY_START) %>%
  summarise(
    station_count = n(),
    
    # Mean depth across all stations vs. stations where EWM was detected
    depth_ft      = mean(depth_ft, na.rm = TRUE),
    ewm.avg.depth = mean(depth_ft[myriophyllum_spicatum > 0], na.rm = TRUE),
    
    # Native richness per station & count of stations with >= 1 native taxon
    avg.rich      = mean(native.rich, na.rm = TRUE),
    nat.ab        = sum(native.rich > 0, na.rm = TRUE),
    
    # Total stations where each individual species or CMA complex was detected
    across(all_of(all_taxon_cols), ~ sum(.x, na.rm = TRUE)),
    
    # Carry forward survey-level metadata (excluding already-summarized columns)
    across(
      !any_of(c(all_taxon_cols, "depth_ft", "ewm.avg.depth", "native.rich")),
      ~ first(.x)
    ),
    .groups = "drop"
  ) %>%
  mutate(
    # Whole-survey unique native species count & richness normalized by effort
    total.rich = rowSums(across(any_of(natives)) > 0, na.rm = TRUE),
    lake.rich  = total.rich / station_count,
    .after = nat.ab
  ) %>%
  mutate(
    # Parent lake DOW (replaces basin suffix with "00") and Julian survey day
    DOW_parent = str_replace(DOW, "\\d{2}$", "00"),
    survey_DOY = yday(SURVEY_START),
    .after = DOW
  ) %>%
  mutate(survey_id = row_number(), .before = 1)

# 5. Calculate survey-level Frequency of Occurrence (MN_foo) ----
# Both individual `sub_cols` and `cma_cols` are divided by `station_count` here,
# guaranteeing valid [0, 1] Frequency of Occurrence values for all taxa and complexes.
MN_foo <- PI_rake_dates %>%
  mutate(across(all_of(all_taxon_cols), ~ .x / station_count))

# 6. Save clean outputs for downstream modeling ----
write.csv(PI_rake_dates, "conowall_WIP/outputdata/PI_rake_dates.csv")
write.csv(MN_foo,        "conowall_WIP/outputdata/MN_foo.csv")

# SKIP ------
library(tidyverse)
library(lubridate)
library(arrow)
library(readxl)

# if working directory is not set:
setwd("~/GitHub/MAISRC-IAPM")

taxa <- read.csv("data/commonsci_name_lookup.csv")

# Column descriptions for db_unified.parquet
directory <- read.csv("data/PICharterDirectory.csv")

# PI Charter Database ----
db <- read_parquet("data/db_unified_2026-02-12.parquet")

# Reorganize db: non-taxonomic metadata first, taxonomic columns second
db <- cbind(
  db[, colnames(db) %in% directory$fieldNames[directory$Taxonomic == "N"]],
  db[, colnames(db) %in% directory$fieldNames[directory$Taxonomic == "Y"]]
)

## Taxa lookup & subsetting submersed species ----
# [EDIT 2 - CLARIFIED WORKFLOW]: Guarded the one-time crosswalk export behind an `if (!file.exists(...))`
# check so re-running the script doesn't overwrite files or waste time before loading the manual xlsx.
if (!file.exists("conowall_WIP/outputdata/directory_taxonomic_updated.xlsx")) {
  taxa_xwalk_raw <- read_xlsx("data/MNDNR_AquaticPlant_TaxaListExport.xlsx") %>%
    mutate(
      TAXON = tolower(SCIENTIFIC_NAME),
      TAXON = gsub(", |\\. |,|\\.| ", "_", TAXON),
      TAXON = if_else(grepl("genus", COMMON_NAME), paste0(TAXON, "_sp"), TAXON)
    )
  
  directory_taxonomic_init <- left_join(
    directory %>% filter(Taxonomic == "Y"),
    taxa_xwalk_raw %>% dplyr::select(TAXON, VEGETATION_ID, ORIGIN),
    by = c("fieldNames" = "TAXON")
  )
  write.csv(directory_taxonomic_init, "conowall_WIP/outputdata/directory_taxonomic.csv", row.names = FALSE)
}

# Load manually updated taxonomic lookup table
taxa_xwalk <- read_xlsx("conowall_WIP/outputdata/directory_taxonomic_updated.xlsx") %>%
  rename(TAXON = fieldNames)

# Changing DNR list classifications:
taxa_xwalk$ORIGIN[taxa_xwalk$TAXON %in% c(
  "typha_angustifolia",
  "typha_xglauca",
  "typha_xglauca_-or-_t_angustifolia",
  "myriophyllum_sibiricum_x_spicatum"
)] <- "nonnative" # changing hybrids/non-natives to nonnative

taxa_xwalk$VEGETATION_ID[taxa_xwalk$TAXON %in% c("juncus_pelocarpus", "veronica_americana")] <- "WE"
taxa_xwalk$VEGETATION_ID[taxa_xwalk$TAXON == "hydrocotyle_ranunculoides"] <- "F"

# Filter "db" to non-taxonomic metadata + submersed taxa only
submersed <- taxa_xwalk$TAXON[grepl("S", taxa_xwalk$VEGETATION_ID)]

db_sub <- cbind(
  db[, colnames(db) %in% directory$fieldNames[directory$Taxonomic == "N"]],
  db[, colnames(db) %in% submersed]
)

## Convert taxonomic columns to 0/1 presence-absence ----
# [EDIT 3 - REPLACED HARDCODED INDICES 23:127]: Used explicit column names (`sub_cols`) instead of
# `[, 23:127]` so future column additions/removals in `directory` never shift or corrupt columns.
sub_cols <- intersect(submersed, names(db_sub))

# [EDIT 4 - CASE-SAFE NATIVE FILTER]: Added `tolower(trimws(...))` so capitalized "Native" entries
# in Excel aren't silently dropped alongside lowercase manual edits.
natives <- taxa_xwalk %>%
  filter(tolower(trimws(ORIGIN)) == "native") %>%
  pull(TAXON)

db_sub_pa <- db_sub %>%
  mutate(
    across(all_of(sub_cols), ~ {
      num_val <- suppressWarnings(as.numeric(.x))
      ifelse(!is.na(num_val) & num_val > 0, 1L, 0L)
    }),
    SURVEY_START = ymd(SURVEY_START), # already returns Date; removed redundant as.Date() later
    survey_yr    = year(SURVEY_START),
    survey_month = month(SURVEY_START),
    depth_ft     = suppressWarnings(as.numeric(depth_ft))
  ) %>%
  mutate(
    native.rich = rowSums(across(any_of(natives)) == 1L, na.rm = TRUE),
    .before = RAKE_MAX
  )

## Collapse station rows to one row per lake-survey (PI_rake_dates) ----
# [EDIT 5 - CONSOLIDATED PIPELINE & RESTORED ewm.avg.depth]:
# - Merged 5 separate `PI_rake_dates <- ...` blocks into one clean pipe.
# - Restored `ewm.avg.depth` from your second script version (and excluded it from `first(.x)`).
# - Kept `across(!any_of(...), ~ first(.x))` from your first version so survey metadata is preserved.
PI_rake_dates <- db_sub_pa %>%
  group_by(DOW, SURVEY_START) %>%
  summarise(
    station_count = n(),
    depth_ft      = mean(depth_ft, na.rm = TRUE),
    ewm.avg.depth = mean(depth_ft[myriophyllum_spicatum > 0], na.rm = TRUE),
    avg.rich      = mean(native.rich, na.rm = TRUE),
    nat.ab        = sum(native.rich > 0, na.rm = TRUE),
    
    # Sum submersed plant columns to get # of stations with each species
    across(all_of(sub_cols), ~ sum(.x, na.rm = TRUE)),
    
    # Retain first value for remaining survey-level metadata
    across(!any_of(c(sub_cols, "depth_ft", "ewm.avg.depth", "native.rich")), ~ first(.x)),
    .groups = "drop"
  ) %>%
  mutate(
    total.rich = rowSums(across(any_of(natives)) > 0, na.rm = TRUE),
    lake.rich  = total.rich / station_count,
    .after = nat.ab
  ) %>%
  mutate(
    DOW_parent = str_replace(DOW, "\\d{2}$", "00"),
    survey_DOY = yday(SURVEY_START),
    .after = DOW
  ) %>%
  mutate(survey_id = row_number(), .before = 1)

## Calculate Frequency of Occurrence (MN_foo) ----
# [EDIT 6 - REMOVED REDUNDANT DOW_parent]: `DOW_parent` is already in `PI_rake_dates`, so no need
# to recompute it on `MN_foo`. Also note: columns in `sub_cols` are now proportions (0-1), so do NOT
# divide `myriophyllum_spicatum` by `station_count` again downstream.
MN_foo <- PI_rake_dates %>%
  mutate(across(all_of(sub_cols), ~ .x / station_count))

# add lake acreage and average depth to the PI surveys
# add lake acreage and average depth to the infested acres dataset
# fix the step in the analysis script that adds uninvaded/invaded and treated/invaded and untreated
## make it so the untreated is looking for lakes that don't have IAPM permits. 
### also make it so the untreated lakes that don't fit the range of depth and acreage is just filtered out. 
#### add some kind of filter for funky outliers. 


# Fun data viz ------
MN_foo_DOY <- MN_foo %>% 
    mutate(survey_DOY = yday(SURVEY_START),
           EWM_foo = myriophyllum_spicatum/station_count)
# figures, briefly:
ggplot(MN_foo_DOY, aes(x = survey_DOY, y = EWM_foo)) +
  # Ticks along x-axis showing every survey date
  geom_rug(sides = "b", color = "#2b5c3f", alpha = 0.5, length = unit(0.04, "npc")) +
  
  geom_point(color = "#2b5c3f", alpha = 0.7, size = 2.5) +
  geom_smooth(method = "loess", color = "#e06d53", fill = "#e06d53", alpha = 0.2, se = TRUE) +
  
  scale_x_continuous(
    breaks = c(91, 121, 152, 182, 213, 244, 274),
    labels = c("April 1", "May 1", "Jun 1", "Jul 1", "Aug 1", "Sep 1", "Oct 1")
  ) +
  labs(
    title = "Time (DOY) vs. EWM",
    x = "Survey Date",
    y = "EWM Frequency of Occurrence"
  ) +
  theme_minimal(base_size = 12)
