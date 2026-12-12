# last updated 12/10/2026
# this script creates lake-year summaries of treatment activities that are not iapm-chemical
# these datasets will be used for added context for anaylsis and PI charter 
# NOTE: this data will need additional filtering based on target species/species group
#       also, AACPD permits were left in but can easily be filtered out
###### fix the script to account for that, if necessary.

library(tidyverse)
library(purrr)
library(stringr)
library(lubridate)

ifelse(!dir.exists("data"), 
       dir.create("data"), 
       "Folder exists already")
ifelse(!dir.exists("outputdata"), 
       dir.create("outputdata"), 
       "Folder exists already")
ifelse(!dir.exists("draftcode"), 
       dir.create("draftcode"), 
       "Folder exists already")

# load data
apm_iapm_permits <- read.csv('data/apm_iapm_permit_detail.csv')
iapm_permits <- read.csv('data/iapm_export_v1.csv')

# standardize columns in permit data
iapm_permits <- iapm_permits %>% 
  mutate(permit_year = year(ymd(effective_date)),
         issued_date = ymd(issued_date))

apm_iapm_permits <- apm_iapm_permits %>%
  filter(
    !is.na(water_resource_numbers),
    str_detect(str_trim(water_resource_numbers), "^\\d+$")
  ) %>%
  rename(dow = water_resource_numbers) %>%
  relocate(dow, .after = permit_number) %>%
  mutate(
    dow_parent = str_replace(as.character(dow), "\\d{2}$", "00"),
    .after = dow
  )

iapm_permits <- iapm_permits %>%
  mutate(
    water_resource_numbers = str_extract(water_resource, "(?<=\\()\\d+(?=\\)[^()]*$)")
  ) %>%
  filter(!is.na(water_resource_numbers)) %>%
  rename(dow = water_resource_numbers) %>%
  relocate(dow, .after = permit_number) %>%
  mutate(
    dow_parent = str_replace(as.character(dow), "\\d{2}$", "00"),
    .after = dow
  )

# Add littoral zone data
lake_attribute_df <- read.csv('data/MN_lake_basin_littoral_zone_15_ft_std.csv', colClasses = c(DOWLKNUM = "character"))

# join littoral zone data
# all DOWs will be simplified to 6 digit DOW for compatibility 
lz_df <- lake_attribute_df %>%
  
  dplyr::select(DOWLKNUM, lake_lz_acres = LK_LZACRES) %>%
  
  mutate(dow_parent = str_replace(DOWLKNUM, "\\d{2}$", "00")) %>%
  
  group_by(dow_parent) %>%
  
  summarise(across(2, sum, na.rm = TRUE))


###########################################
# lake-year summaries for APM-chemical ----
###########################################

# fitler by APM pesticide permits 
apm_chem_permits <- apm_iapm_permits %>%
  filter(treatment_method == "Pesticide Control" & permit_type == "Aquatic Plant Management") %>%
  #filter(str_detect(species_groups, "Submersed Plants")) %>%
  mutate(across(everything(), str_trim)) %>%
  dplyr::select(-c(gid, geom_type, the_geom, restoration_type, multi_party, attachment_types)) 

# turn year matrix into individual permit-year rows
apm_chem_permits <- apm_chem_permits %>%
  pivot_longer(
    cols = starts_with("permit_approved_acres_"),
    names_to = "permit_year",
    names_prefix = "permit_approved_acres_",
    values_to = "yr_approved_acres",
    values_drop_na = TRUE,
    values_transform = list(
      yr_approved_acres = as.numeric
    )) %>% 
  distinct()

# if there are duplicate rows per permit-year, take the one with the biggest acreage 
# we can't narrow down by dates or status because we only have these data for most recent issuance
apm_chem_permits <- apm_chem_permits %>%
  group_by(permit_number, permit_year) %>%
  arrange(desc(yr_approved_acres), .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()


# collapse/sum all details across lake-years to get total acres permitted
# NOTE: do we need to separate emergent before doing this step? 
apm_chem_lksum <- apm_chem_permits %>%
  dplyr::select(lake_name = water_resource_names, dow, dow_parent, permit_type,
                treatment_method, species_groups, permit_year, yr_approved_acres) %>%
  group_by(dow_parent, permit_year) %>%
  summarise(
    dow = str_flatten(unique(na.omit(dow)), collapse = ", "),
    species_groups = species_groups %>%
      na.omit() %>%
      str_c(collapse = "; ") %>%
      str_split_1("[;,/]\\s*") %>%
      str_squish() %>%
      str_to_lower() %>%
      .[. != ""] %>%
      unique() %>%
      sort() %>%                         
      str_to_sentence() %>%
      str_flatten(collapse = ", ") %>%
      na_if(""),
    yr_approved_acres = sum(yr_approved_acres, na.rm = TRUE),
    lake_name = first(lake_name),
    permit_type = first(permit_type),
    treatment_method = first(treatment_method),
    .groups = "drop"
  ) %>%
  distinct()

table(apm_chem_lksum$species_groups)

apm_chem_lksum <- apm_chem_lksum %>%
  filter(yr_approved_acres > 0)

apm_chem_lksum <- apm_chem_lksum %>% 
  left_join(lz_df, by = c("dow_parent")
  )

apm_chem_lksum <- apm_chem_lksum %>%
  mutate(
    prop_lz_permit = round(yr_approved_acres / lake_lz_acres, digits = 5)
    )

##############################################
# lake-year summaries for APM-mechanical ----
##############################################

# Filter by mechanical and APM
# NOTE: AAPCD is included but can separate later if needed
apm_mech_permits <- apm_iapm_permits %>%
  filter((treatment_method == "Mechanical Control" | treatment_method == "Automated Aquatic Plant Control Device (AAPCD)") 
         & permit_type == "Aquatic Plant Management") %>%
  #filter(str_detect(species_groups, "Submersed Plants")) %>%
  mutate(across(everything(), str_trim)) %>%
  dplyr::select(-c(gid, geom_type, the_geom, restoration_type, multi_party, attachment_types)) 

# pivot longer to permit-year 
apm_mech_permits <- apm_mech_permits %>%
  pivot_longer(
    cols = starts_with("permit_approved_acres_"),
    names_to = "permit_year",
    names_prefix = "permit_approved_acres_",
    values_to = "yr_approved_acres",
    values_drop_na = TRUE,
    values_transform = list(
      yr_approved_acres = as.numeric
    )) %>% 
  distinct()

# # if there are duplicate rows per permit-year, take the one with the biggest acreage 
# we can't narrow down by dates or status because we only have these data for most recent issuance
apm_mech_permits <- apm_mech_permits %>%
  group_by(permit_number, permit_year) %>%
  arrange(desc(yr_approved_acres), .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

# sum permitted acres and collapse other columns to a lake-year level
apm_mech_lksum <- apm_mech_permits %>%
  dplyr::select(lake_name = water_resource_names, dow, dow_parent, permit_type,
                treatment_method, species_groups, permit_year, yr_approved_acres) %>%
  group_by(dow_parent, permit_year) %>%
  summarise(
    dow = str_flatten(unique(na.omit(dow)), collapse = ", "),
    species_groups = species_groups %>%
      na.omit() %>%
      str_c(collapse = "; ") %>%
      str_split_1("[;,/]\\s*") %>%
      str_squish() %>%
      str_to_lower() %>%
      .[. != ""] %>%
      unique() %>%
      sort() %>%                         
      str_to_sentence() %>%
      str_flatten(collapse = ", ") %>%
      na_if(""),
    yr_approved_acres = sum(yr_approved_acres, na.rm = TRUE),
    lake_name = first(lake_name),
    permit_type = first(permit_type),
    treatment_method = first(treatment_method),
    .groups = "drop"
  ) %>%
  distinct()

apm_mech_lksum <- apm_mech_lksum %>%
  filter(yr_approved_acres > 0)

apm_mech_lksum <- apm_mech_lksum %>% 
  left_join(lz_df, by = c("dow_parent")
  )

apm_mech_lksum <- apm_mech_lksum %>%
  mutate(
    prop_lz_permit = round(yr_approved_acres / lake_lz_acres, digits = 5)
  )

###############################################
# lake-year summaries for IAPM-mechanical ----
###############################################

# filter to mechanical and IAPM
# NOTE: AAPCD is included but can separate later if needed
iapm_mech_permits <- iapm_permits %>%
  filter((treatment_method == "Mechanical Control" | treatment_method == "Automated Aquatic Plant Control Device (AAPCD)") 
         & permit_type_name == "Invasive Aquatic Plant Management") %>%
  #filter(str_detect(species_groups, "Submersed Plants")) %>% #need to fix this line for species rather than group
  mutate(across(everything(), str_trim))

# if there are multiple permit-years, take the one with the latest issuance date
iapm_mech_permits <- iapm_mech_permits %>%
  group_by(permit_number, permit_year) %>%
  arrange(desc(issued_date), .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

# sum permitted acres and collapse other columns to a lake-year level
iapm_mech_lksum <- iapm_mech_permits %>%
  mutate(
    lake_name = str_trim(str_extract(water_resource, "^[^(]+"))) %>%
  dplyr::select(c(lake_name, dow, dow_parent, permit_type_name,
                  treatment_method, species, permit_year, approved_acres)) %>%
  group_by(dow_parent, permit_year) %>%
  summarise(
    dow = str_flatten(unique(na.omit(dow)), collapse = ", "),
    species = species %>%
      na.omit() %>%
      str_c(collapse = "; ") %>%          
      str_split_1("[;,/]\\s*") %>%        
      str_squish() %>%                   
      str_to_lower() %>%                 
      .[. != ""] %>%                     
      unique() %>%                       
      str_to_sentence() %>%             
      str_flatten(collapse = ", ") %>%   
      na_if(""),
    approved_acres = sum(as.numeric(approved_acres), na.rm = TRUE),
    lake_name = first(lake_name),
    treatment_method = first(treatment_method),
    .groups = "drop"
  ) %>%
  ungroup() %>%
  distinct()

iapm_mech_lksum <- iapm_mech_lksum %>%
  mutate(approved_acres = as.numeric(approved_acres)) %>%
  filter(approved_acres > 0)

iapm_mech_lksum <- iapm_mech_lksum %>% 
  left_join(lz_df, by = c("dow_parent")
  )

iapm_mech_lksum <- iapm_mech_lksum %>%
  mutate(
    prop_lz_permit = round(approved_acres / lake_lz_acres, digits = 5)
  )

# invasive species reference table where each possible IAPM species has a code
species_reference <- tibble::tribble(
  ~species_name,                ~code,
  "Brittle Naiad",               "BN",
  "Curly-leaf Pondweed",         "CLP",
  "Eurasian Watermilfoil",       "EWM",
  "Flowering Rush",              "FR",
  "Java waterdropwort",          "JW",
  "Purple Loosestrife",          "PL",
  "Starry Stonewort",            "SS",
  "Water Hyacinth",              "WH",
  "Yellow Iris",                 "YI",
  "Zebra Mussels",               "ZM",
  "non-native Phragmites spp.",  "PHR",
  "non-native water lily",       "NWL",
  "NULL",                        "UNKNOWN"
)

ref_species_clean <- species_reference$species_name %>% 
  str_to_lower() %>% 
  str_remove_all("[\\s-]")


# clean up species into clean species codes
iapm_mech_lksum <- iapm_mech_lksum %>%
  mutate(
    # Split on BOTH commas and semicolons (with any surrounding whitespace)
    species_list = str_split(species, "\\s*[,;]\\s*"),
    
    # Compare list to reference table
    species_code = map_chr(species_list, function(x) {
      x_clean <- x %>% 
        str_squish() %>% 
        str_to_lower() %>% 
        str_remove_all("[\\s-]")
      
      # Drop empty strings if there was a trailing comma/semicolon
      x_clean <- x_clean[x_clean != ""]
      
      matched_codes <- species_reference$code[match(x_clean, ref_species_clean)]
      matched_codes <- coalesce(matched_codes, "NA")
      
      # Deduplicate and sort alphabetically so order never creates artificial variants
      matched_codes <- sort(unique(matched_codes))
      
      # Re-combine into a clean comma-separated string
      paste(matched_codes, collapse = ", ")
    })
  ) %>%
  dplyr::select(-c(species_list, species))

###############################
# IAPM chem permit history -----
###############################

iapm_chem_permits <- iapm_permits %>% 
  filter(treatment_method == "Pesticide Control" & permit_type_name == "Invasive Aquatic Plant Management") %>%
  #filter(str_detect(species_groups, "Submersed Plants")) %>%
  mutate(across(everything(), str_trim)) 


iapm_chem_permits <- iapm_chem_permits %>%
  group_by(permit_number, permit_year) %>%
  arrange(desc(issued_date), .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()


iapm_chem_permits <- iapm_chem_permits %>%
  mutate(lake_name = str_trim(str_extract(water_resource, "^[^(]+"))) %>%
  dplyr::select(c(permit_number, lake_name, dow, dow_parent,
                  treatment_method, species, permit_year,
                  effective_date, expiration_date, approved_acres))

iapm_chem_permits <- iapm_chem_permits %>%
  mutate(approved_acres = as.numeric(approved_acres)) %>%
  filter(approved_acres > 0)

iapm_chem_permits <- iapm_chem_permits %>% 
  left_join(lz_df, by = c("dow_parent")
  )

iapm_chem_permits <- iapm_chem_permits %>%
  mutate(
    prop_lz_permit = round(as.numeric(approved_acres) / lake_lz_acres, digits = 5)
  )


iapm_chem_permits <- iapm_chem_permits %>%
  mutate(
    # Split on BOTH commas, semicolons, and slashes (with any surrounding whitespace)
    species_list = str_split(species, "\\s*[,;/]\\s*"),
    
    # Compare list to reference table
    species_code = map_chr(species_list, function(x) {
      x_clean <- x %>% 
        str_squish() %>% 
        str_to_lower() %>% 
        str_remove_all("[\\s-]")
      
      # Drop empty strings if there was a trailing comma/semicolon
      x_clean <- x_clean[x_clean != ""]
      
      matched_codes <- species_reference$code[match(x_clean, ref_species_clean)]
      matched_codes <- coalesce(matched_codes, "NA")
      
      # Deduplicate and sort alphabetically so order never creates artificial variants
      matched_codes <- sort(unique(matched_codes))
      
      # Re-combine into a clean comma-separated string
      paste(matched_codes, collapse = ", ")
    })
  ) %>%
  dplyr::select(-c(species_list, species))

# create a combined apm_lksum dataframe
apm_lksum <- bind_rows(apm_chem_lksum, apm_mech_lksum)

list(
  apm_chem_lksum    = apm_chem_lksum,
  apm_mech_lksum    = apm_mech_lksum,
  iapm_mech_lksum   = iapm_mech_lksum,
  iapm_chem_permits = iapm_chem_permits,
  apm_lksum         = apm_lksum
) %>%
  map(~ .x %>%
        mutate(across(
          any_of(c("yr_approved_acres", "approved_acres")),
          ~ round(as.numeric(.x), 3)
        ))
  ) %>%
  list2env(envir = .GlobalEnv)


apm_chem_lksum %>%
  write_csv("conowall_WIP/outputdata/apm_chem_lksum.csv")

apm_mech_lksum %>%
  write_csv("conowall_WIP/outputdata/apm_mech_lksum.csv")

iapm_mech_lksum %>%
  write_csv("conowall_WIP/outputdata/iapm_mech_lksum.csv")

iapm_chem_permits %>% 
  write_csv("conowall_WIP/outputdata/iapm_chem_permits.csv")

apm_lksum %>% 
  write_csv("conowall_WIP/outputdata/apm_lksum.csv")
