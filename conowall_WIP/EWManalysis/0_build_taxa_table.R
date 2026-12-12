# ==============================================================================
# SCRIPT 1: ONE-TIME TAXONOMIC REFERENCE TABLE BUILDER
# Purpose: Merges PI Charter directory fields with MN DNR taxa classifications,
#          applies manual Excel edits and programmatic overrides, and outputs
#          a clean, self-contained lookup table for recurring survey cleaning.
# Copied over some code from 1_loading and preparing PI data.R
# ==============================================================================

library(tidyverse)
library(readxl)

setwd("~/GitHub/MAISRC-IAPM")

# 1. Load raw directory and MN DNR taxa export ----
directory  <- read.csv("data/PICharterDirectory.csv")
taxa_raw   <- read_xlsx("data/MNDNR_AquaticPlant_TaxaListExport.xlsx")

# 2. Standardize MN DNR scientific names to match PI Charter column naming ----
taxa_standardized <- taxa_raw %>%
  mutate(
    TAXON = tolower(SCIENTIFIC_NAME),
    TAXON = gsub(", |\\. |,|\\.| ", "_", TAXON),
    TAXON = if_else(grepl("genus", COMMON_NAME), paste0(TAXON, "_sp"), TAXON)
  )

# 3. Join taxonomic directory fields to MN DNR classifications ----
directory_taxonomic_init <- directory %>%
  filter(Taxonomic == "Y") %>%
  left_join(
    taxa_standardized %>% dplyr::select(TAXON, VEGETATION_ID, ORIGIN),
    by = c("fieldNames" = "TAXON")
  )

# 4. Guarded export for manual Excel review ----
# DECISION: Only write the template CSV if the manually updated Excel file does
# not yet exist, preventing accidental overwrites of manual work.
updated_xlsx_path <- "conowall_WIP/outputdata/directory_taxonomic_updated.xlsx"

if (!file.exists(updated_xlsx_path)) {
  write.csv(
    directory_taxonomic_init,
    "conowall_WIP/outputdata/directory_taxonomic.csv",
    row.names = FALSE
  )
  stop(
    "Template exported to 'conowall_WIP/outputdata/directory_taxonomic.csv'. ",
    "Fill in missing VEGETATION_ID and ORIGIN values, save as ",
    "'directory_taxonomic_updated.xlsx', and re-run this script."
  )
}

clean_taxa_xwalk <- read_xlsx(updated_xlsx_path) %>%
  rename(TAXON = fieldNames) %>%
  mutate(
    # Standardize casing/whitespace so downstream filters never miss matches
    ORIGIN        = tolower(trimws(ORIGIN)),
    VEGETATION_ID = toupper(trimws(VEGETATION_ID)),
    
    # Override 1: Reclassify invasive/hybrid cattails and milfoil hybrids to nonnative
    ORIGIN = if_else(
      TAXON %in% c(
        "typha_angustifolia",
        "typha_xglauca",
        "typha_xglauca_-or-_t_angustifolia",
        "myriophyllum_sibiricum_x_spicatum"
      ),
      "nonnative",
      ORIGIN
    ),
    
    # Override 2: Reclassify emergent rushes/brooklime (WE) and floating pennywort (F)
    VEGETATION_ID = case_when(
      TAXON %in% c("juncus_pelocarpus", "veronica_americana") ~ "WE",
      TAXON == "hydrocotyle_ranunculoides"                    ~ "F",
      TRUE                                                    ~ VEGETATION_ID
    ),
    
    # Override 3: Define taxonomic complexes (MC_groups) for station-level lumping
    MC_groups = case_when(
      TAXON %in% c("elodea_canadensis", "elodea_sp") ~ "elodea_sp_grp",
      TAXON %in% c(
        "aquatic_moss", "drepanocladus_sp",
        "fontinalis_antipyretica", "fontinalis_sp"
      ) ~ "aquatic_mosses_grp",
      TAXON %in% c("nitella_flexilis", "nitella_sp") ~ "nitella_sp_grp",
      TAXON %in% c("utricularia_macrorhiza", "utricularia_vulgaris") ~ "utricularia_vulgaris_grp",
      TRUE ~ NA_character_
    ),
    
    # Pre-compute boolean flags so Script 2 needs zero classification logic
    is_submersed = grepl("S", VEGETATION_ID),
    is_native    = (ORIGIN == "native")
  )

grouped_taxa <- c(
  "elodea_canadensis", "elodea_sp",
  "aquatic_moss", "drepanocladus_sp", "fontinalis_antipyretica", "fontinalis_sp",
  "nitella_flexilis", "nitella_sp",
  "utricularia_macrorhiza", "utricularia_vulgaris"
)

new_groups <- c(
  "elodea_sp_grp",
  "aquatic_mosses_grp",
  "nitella_sp_grp",
  "utricularia_vulgaris_grp"
)

natives <- union(setdiff(natives, grouped_taxa), new_groups)

# 6. Save finalized reference table for recurring use ----
write.csv(clean_taxa_xwalk, "conowall_WIP/outputdata/clean_taxa_xwalk.csv")

