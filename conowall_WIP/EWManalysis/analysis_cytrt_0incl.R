library(tidyverse)
library(lubridate)
library(DescTools)
library(arrow)

#don't use the following step until I clean up script
#source(here::here("conowall_WIP/EWManalysis/1_MN_foo_data.R"))

source(here::here("conowall_WIP/EWManalysis/2_MN_IAPM_trts.R"))

source(here::here("conowall_WIP/EWManalysis/3_cytrt.R"))

#source(here::here("conowall_WIP/EWManalysis/4_infested_waters.R"))

source(here::here("conowall_WIP/EWManalysis/5_MN_lake_chem.R"))


# START HERE IF SCRIPTS WERE PREVIOUSLY RUN ------
# join cytrt matrix and water quality matrix to PI data ----

#MN_foo <- PI_rake_dates %>%
#  mutate(DOW_parent = str_replace(DOW, "\\d{2}$", "00"))

#### filter step: only keep PI surveys that have EWM ----
PI_rake_dates_MS <- PI_rake_dates %>% 
  filter(myriophyllum_spicatum > 0 )

PI_rake_dates_MS <- PI_rake_dates_MS %>% 
  left_join(
    cytrt_matrix %>% 
      select(1, 4:18),
    by = c("survey_id")
  )

#wq_cols <- c("pH", "Phosphorus", "chlorophyll_corrected", "alkalinity_total", 
#             "chlorophyll_a", "secchi", "TDS")

# here add a join with WQ data if it's needed

#### filter step: only keep surveys after 2012 ----
#### because of the lags we're interested in and the permit data dates.
PI_rake_dates_MS <- PI_rake_dates_MS %>%
  mutate(
    SURVEY_START = as.Date(SURVEY_START),
    survey_year  = year(SURVEY_START),
    survey_month = month(SURVEY_START)
  ) %>%
  filter(year(SURVEY_START) >= 2012)


########################

# set up dataframe with pre and post data ----

# treatment records from 2017 on
EWM_trt_df <- EWM_trts %>%
  filter(
    treatment_year >= 2016,
    !(start_date %in% no_data)
  )

# format dates
EWM_trt_df <- EWM_trt_df %>% 
  mutate(end_date = as.Date(end_date, format = "%m/%d/%Y"),
          start_date = as.Date(start_date, format = "%m/%d/%Y"))

PI_rake_dates_MS  <- PI_rake_dates_MS  %>% mutate(SURVEY_START = as.Date(SURVEY_START))

#### filter step: created an "effective end date" where I added a 14 day lag to the treatment date ----
# Match each treatment to the closest PI survey on or before the start date of treatment
EWM_trt_df <- EWM_trt_df %>%
  left_join(
    PI_rake_dates_MS %>% select(DOW_parent, SURVEY_START, survey_id),
    by = join_by(DOW_parent, closest(start_date >= SURVEY_START))
  ) %>% 
  rename(
    pre_surveyid = survey_id,         # define the pre-treatment survey id for later reference
    pre_SURVEY_START = SURVEY_START   # and the start date
  ) %>%
  mutate(effective_end_date = end_date + days(14))

#EWM_trts <- EWM_trts %>%
#  left_join(
#    MN_foo_plus %>% 
#      # Exclude spring surveys (keep only surveys on or after June 15)
#      filter(month(SURVEY_START) > 6 | (month(SURVEY_START) == 6 & day(SURVEY_START) >= 15)) %>%
#      select(DOW_parent, SURVEY_START, survey_id),
#    by = join_by(DOW_parent, closest(start_date >= SURVEY_START))
#  ) %>% 
#  rename(
#    pre_surveyid = survey_id,         # define the pre-treatment survey id for later reference
#    pre_SURVEY_START = SURVEY_START   # and the start date
#  ) %>%
#  mutate(effective_end_date = end_date + days(14))
  
EWM_trt_df <- EWM_trt_df %>%
  arrange(DOW_parent, end_date, desc(prcnt_LZ)) %>%
  distinct(DOW_parent, end_date, .keep_all = TRUE)

# label surveys as belonging to a treated or untreated lake
# NOTE this isn't fully accurate because it doesn't account for permit only records
pi.trt.status <- PI_rake_dates_MS %>% 
  mutate(status = if_else(DOW_parent %in% EWM_permits$DOW_parent, "treated", "untreated"))


pi.trt.status$DOW_parent = as.character(pi.trt.status$DOW_parent)

pi.trt.status %>%
  group_by(status) %>%
  summarise(n_unique_DOW = n_distinct(DOW, na.rm = TRUE))

# merge treatments to post survey(s)

df <- PI_rake_dates_MS %>%
  left_join(
    EWM_trt_df,
    by = join_by(DOW_parent, closest(SURVEY_START >= effective_end_date))
  )

#df <- pi.trt.status %>%
  # Exclude spring surveys (keep only surveys occurring on or after June 15)
 # filter(month(SURVEY_START) > 6 | (month(SURVEY_START) == 6 & day(SURVEY_START) >= 15)) %>%
  #left_join(
   # EWM_trts,
    #by = join_by(DOW_parent, closest(SURVEY_START >= effective_end_date))
  #)


df$treatment_year = as.numeric(df$treatment_year)

# organize milfoil infestation years accounting for DOW standardization
EWM_iw_lks <- iw %>% 
  filter(tolower(species) == "eurasian watermilfoil") %>% 
  group_by(DOW_parent) %>% 
  arrange(year, .by_group = TRUE) %>% 
  slice(1) %>% 
  ungroup()

# join EWM infest data
df <- df %>%
  left_join(
    EWM_iw_lks %>% 
      # Add dplyr:: to force the correct select function
      dplyr::select(DOW_parent, connected, year_confirm = year),
    by = c("DOW_parent")
  )

ewm_lakes <- read.csv("data/BtS_map_records.csv") %>% 
  mutate(DOW_parent = as.character(DOW),
         .before = DOW) %>% 
  select(-c(DOW))

#df <- df %>% 
#  left_join(
#    ewm_lakes %>% 
#      select(DOW_parent, year_confirm = year),
#    by = c("DOW_parent")
#  )


# calculate time since treatment and time since invasion
df$yrs.post.tx <- year(df$SURVEY_START) - df$treatment_year
df$YSI = df$treatment_year - df$year_confirm
df$EWM_foo = df$myriophyllum_spicatum/df$station_count

df_clean <- df %>%
  # Keep valid, non-negative treatment lags
  filter(!is.na(yrs.post.tx) & yrs.post.tx >= 0)
  

# separate out pre and post treatment surveys
#pre = df %>% filter(yrs.post.tx < 0)
#post = df %>% filter(yrs.post.tx > 0)


# filtered by predeteremined MN EWM infested lake niche
#EWM_nichelks <- hydrography %>% 
#  filter(lk_area < 2000 & lk_avdepth < 20)

# setting up the status for lake surveys ----
# NOTE: adapt the following code to help sort out which lakes should be part of the analysis and which ones shouldn't
# IDEA: add a category that is treated within year, treated ever, invaded not treated, not EWM niche lake 
#### for most analysis we might only care about treated within year and invaded not treated, but others may be interesting.


#EWM_nichelks <- EWM_nichelks %>%
#  mutate(DOW_parent = str_replace(dowlknum, "\\d{2}$", "00"))

#iapm_permits <- iapm_permits %>% 
#  mutate(DOW_parent = str_replace(water_resource_numbers, "\\d{2}$", "00"))

#niche_vector   <- EWM_nichelks$DOW_parent
#permit_vector  <- iapm_permits$DOW_parent  # update column name if different
#trt.lakes = unique(EWM_trts$DOW_parent)

#df_status <- df %>%
#  mutate(
#    DOW_parent = as.character(DOW_parent),
#    
#    tx_status = case_when(
 #     yrs.post.tx == 1                                                        ~ "treated_lastyr",
 #     DOW_parent %in% trt.lakes     & !is.na(myriophyllum_spicatum) ~ "invaded_treated",
#      !DOW_parent %in% permit_vector & !is.na(myriophyllum_spicatum) ~ "invaded_untreated",
#      TRUE                                                           ~ NA_character_
#    )
#  )


# separate out pre and post treatment surveys

pre <- df %>%
  filter(survey_id %in% EWM_trt_df$pre_surveyid) 

pre = pre %>% 
  group_by(DOW_parent) %>%
  arrange(DOW_parent, yrs.post.tx) %>%
  group_by(survey_id) %>%
  slice_tail(n = 1) %>%
  ungroup()

#join pre treatment characteristics to the post data
paired_tx_surv <- df_clean %>%
  left_join(
    pre %>%
      mutate(pre.avg.n.ab = nat.ab / station_count) %>% 
      select(
        survey_id,
        pre.avg.n.rich = avg.rich,
        pre.avg.n.ab,
        preEWM = myriophyllum_spicatum,
        preEWM_foo = EWM_foo,
        pre.richness = total.rich
      ),
    by = c("pre_surveyid" = "survey_id")
  )

# define the number of years before treatment the pre-survey occurred
paired_tx_surv$pre.lag = year(paired_tx_surv$pre_SURVEY_START)- paired_tx_surv$treatment_year

# native richness across survey
paired_tx_surv$nat.richness = rowSums(dplyr::select(pi.tx,`bidens_beckii`:`zannichellia_palustris`) > 0, na.rm =T)

paired_tx_surv <- paired_tx_surv %>% 
  select(-c( year_confirm, YSI))

paired_tx_surv <- paired_tx_surv %>%
  left_join(
    EWM_iw_lks %>% 
      # Add dplyr:: to force the correct select function
      dplyr::select(DOW_parent, year_confirm = year),
    by = c("DOW_parent")
  ) 


# calculate time since treatment and time since invasion
paired_tx_surv$YSI = year(paired_tx_surv$SURVEY_START)- paired_tx_surv$year_confirm

pi.ewmlks <- paired_tx_surv %>% 
  filter(YSI > 0 | is.na(YSI))

pi.ewmlks <- pi.ewmlks %>%
  mutate(across(c(cytrt, prcnt_LZ), ~ replace_na(., 0)))

inspect <- pi.ewmlks %>% select(SURVEY_START, end_date, pre_SURVEY_START, treatment_id, pre.lag, yrs.post.tx, YSI, DOW_parent)

pi.ewmlks <- pi.ewmlks %>% 
  mutate(survey_DOY = yday(SURVEY_START))

# filter step: only keep data that has pre and post and EWM in both
pre.post.tx <- pi.ewmlks %>% 
  filter(EWM_foo > 0 & preEWM_foo > 0) %>%
  mutate(EWMchangeFOO = EWM_foo - preEWM_foo, 
         nRich_change = avg.rich - pre.avg.n.rich ,
         total_richchange = total.rich - pre.richness,
         nAb_change = (nat.ab/station_count) - pre.avg.n.ab)

#pre1.post3.tx <- pre.post.tx %>% 
#  filter (pre.lag > -2 & yrs.post.tx < 4)

#pre1.post.tx <- pre.post.tx %>% 
#  filter(pre.lag > -2)
#################

# figures, briefly:
ggplot(pi.ewmlks, aes(x = survey_DOY, y = EWM_foo)) +
  # Ticks along x-axis showing every survey date
  geom_rug(sides = "b", color = "#2b5c3f", alpha = 0.5, length = unit(0.04, "npc")) +
  
  geom_point(color = "#2b5c3f", alpha = 0.7, size = 2.5) +
  geom_smooth(method = "loess", color = "#e06d53", fill = "#e06d53", alpha = 0.2, se = TRUE) +
  
  scale_x_continuous(
    breaks = c(121, 152, 182, 213, 244, 274),
    labels = c("May 1", "Jun 1", "Jul 1", "Aug 1", "Sep 1", "Oct 1")
  ) +
  labs(
    title = "Time (DOY) vs. EWM",
    x = "Survey Date",
    y = "EWM Frequency of Occurrence"
  ) +
  theme_minimal(base_size = 12)

# 12/7 MODELING HERE -----

pi.ewmlks.fluridone <- pi.ewmlks %>%
  filter(active_ing == "Fluridone")

pi.ewmlks <- pi.ewmlks %>%
  filter(active_ing != "Fluridone" | is.na(active_ing))

###### EWM models -----
#EWM_0 pre_EWM + survey_DOY + YSI + re(parent_DOW)
ewm_0 <- gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    s(YSI, k = 5) +
    preEWM_foo +
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"),  # 1. Handles overdispersion
  data = pi.ewmlks,
  method = "REML",                       # 2. Unbiased variance estimation
  gamma = 1.4,                            # 3. Heavy penalty against overfitting
  select = TRUE                           # 4. Enables shrinkage (null-space penalty)
)

summary(ewm_0)

#EWM_1 (frequency) pre_EWM + YSI + re(parent_DOW) + cytrt

ewm_1 <- gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    s(cytrt, k = 5) +
    s(YSI, k = 5) +
    preEWM_foo +
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"),  
  data = pi.ewmlks,
  method = "REML",                    
  gamma = 1.4,                            
  select = TRUE                           
)

summary(ewm_1)

#EWM_2 (intensity) pre_EWM + YSI + re(parent_DOW) + prcnt_LZ

ewm_2 <- gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    prcnt_LZ  +
    s(YSI, k = 5) +
    preEWM_foo +
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"), 
  data = pi.ewmlks,
  method = "REML",                      
  gamma = 1.4,                        
  select = TRUE                      
)

summary(ewm_2)

#EWM_3 (recency) pre_EWM + YSI + re(parent_DOW) + yrs.since.tx

ewm_3 <- gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    s(yrs.post.tx, k = 4) +
    s(YSI, k = 5) +
    preEWM_foo +
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"), 
  data = pi.ewmlks,
  method = "REML",                    
  gamma = 1.4,                          
  select = TRUE                         
)

summary(ewm_3)

#EWM_4 (frequency + intensity +recency) pre_EWM + YSI + re(parent_DOW) + yrs.since.tx + prcnt_lz + cytrt

ewm_4 <- gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    prcnt_LZ+
    s(cytrt, k = 5) +
    s(yrs.post.tx, k = 4) +
    s(YSI, k = 5) +
    preEWM_foo +
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"),  
  data = pi.ewmlks,
  method = "REML",                      
  gamma = 1.4,                           
  select = TRUE                          
) 

summary(ewm_4)

#EWM_5 (recency*intensity + frequency) pre_EWM + survey_DOY + YSI + re(parent_DOW) + yrs.since.tx*prcnt_LZ + cytrt

ewm_5 <- gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    ti(yrs.post.tx, k = 4) +          
    ti(prcnt_LZ, k = 5) +                  
    ti(yrs.post.tx, prcnt_LZ, k = c(4, 5)) +
    s(cytrt, k = 5) +
    s(YSI, k = 5) + 
    preEWM_foo +
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"),  
  data = pi.ewmlks,
  method = "REML",                      
  gamma = 1.4,                           
  select = TRUE                          
) 

summary(ewm_5)

#EWM_6 (recency*YSI + frequency + intensity) pre_EWM + survey_DOY +  re(parent_DOW) + yrs.since.tx*YSI + cytrt + prcnt_LZ
#*this is similar to brooks model

ewm_6 <- gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    ti(yrs.post.tx, k = 4) +          
    ti(YSI, k = 5) +                  
    ti(yrs.post.tx, YSI, k = c(4, 5)) +
    s(cytrt, k = 5) +
    prcnt_LZ + 
    preEWM_foo +
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"),  
  data = pi.ewmlks,
  method = "REML",                      
  gamma = 1.4,                           
  select = TRUE                          
) 

summary(lm(preEWM_foo ~ DOW_parent + prcnt_LZ, data = pi.ewmlks))$r.squared

summary(ewm_6)

#EWM_7 (intensity*frequency + recency) pre_EWM + survey_DOY +  re(parent_DOW) + yrs.since.tx*YSI + cytrt + prcnt_LZ
#*this is similar to brooks model

ewm_7 <- gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    ti(cytrt, k = 5) +          
    ti(prcnt_LZ, k = 5) +                  
    ti(cytrt, prcnt_LZ, k = c(5, 5)) +
    yrs.post.tx + 
    preEWM_foo +
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"),  
  data = pi.ewmlks,
  method = "REML",                      
  gamma = 1.4,                           
  select = TRUE                          
) 

summary(ewm_7)

library(dplyr)
library(mgcv)

# 1. Put all candidate models into a named list
models <- list(
  ewm_0 = ewm_0,
  ewm_1 = ewm_1,
  ewm_2 = ewm_2,
  ewm_3 = ewm_3,
  ewm_4 = ewm_4,
  ewm_5 = ewm_5,
  ewm_6 = ewm_6,
  ewm_7 = ewm_7
)

# 2. Extract global overdispersion (scale) from your most complex/global model
#    (Replace 'ewm_7' with whichever model has the fullest parameterization)
phi_global <- summary(ewm_7)$scale

# 3. Helper function to extract metrics and compute Quasi-AIC (qAIC)
compare_gam_list <- function(mod_list, phi) {
  
  # Fit a reference binomial version of each model ONLY to extract exact binomial logLik
  # (Quasibinomial returns NA for logLik, so this gives exact quasi-likelihood / phi)
  results <- lapply(names(mod_list), function(name) {
    m <- mod_list[[name]]
    s <- summary(m)
    
    # Re-evaluate binomial log-likelihood at the fitted coefficients
    m_binom <- update(m, family = binomial(link = "logit"))
    ll_binom <- as.numeric(logLik(m_binom))
    edf_total <- sum(m$edf)
    
    # Quasi-AIC = -2 * (binomial logLik / global dispersion) + 2 * edf
    qaic <- -2 * (ll_binom / phi) + 2 * edf_total
    
    data.frame(
      Model         = name,
      Formula       = paste(deparse(formula(m)[[3]]), collapse = " "),
      n             = length(m$y),
      Total_EDF     = round(edf_total, 2),
      Scale_Est     = round(s$scale, 2),
      Dev_Explained = round(s$dev.expl * 100, 1),
      Adj_R2        = round(s$r.sq, 3),
      Neg_REML      = round(as.numeric(m$gcv.ubre), 2),
      qAIC          = round(qaic, 2),
      stringsAsFactors = FALSE
    )
  })
  
  bind_rows(results) %>%
    arrange(qAIC) %>%
    mutate(
      Delta_qAIC  = round(qAIC - min(qAIC), 2),
      qAIC_Weight = round(exp(-0.5 * Delta_qAIC) / sum(exp(-0.5 * Delta_qAIC)), 3)
    )
}

# 4. Run and view the ranked comparison table
comparison_table <- compare_gam_list(models, phi = phi_global)
print(comparison_table %>% select(-Formula))

# EWM_6 is the top model

###### Nab models -----

#Nab_0 pre_nab +  survey_DOY + re(parent_DOW)

nab_0 <- gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    pre.avg.n.ab +
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"),  # 1. Handles overdispersion
  data = pi.ewmlks,
  method = "REML",                       # 2. Unbiased variance estimation
  gamma = 1.4,                            # 3. Heavy penalty against overfitting
  select = TRUE                           # 4. Enables shrinkage (null-space penalty)
)

summary(nab_0)

#Nab_1 (frequency) pre_nab +  survey_DOY + re(parent_DOW) + cytrt

nab_1 <- gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    s(cytrt, k = 5) +
    pre.avg.n.ab +
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"), 
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                            
  select = TRUE                           
)

summary(nab_1)

#Nab_2 (intensity) pre_nab +  survey_DOY + re(parent_DOW) + prcnt_LZ

nab_2 <- gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    prcnt_LZ +
    pre.avg.n.ab +
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"), 
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                            
  select = TRUE                           
)

summary(nab_2)

#Nab_3 (recency) pre_nab +  survey_DOY + re(parent_DOW) + yrs.since.tx

nab_3 <- gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    s(yrs.post.tx, k = 4) +
    pre.avg.n.ab +
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"), 
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                            
  select = TRUE                           
)

summary(nab_3)

#Nab_4 (native richness) survey_DOY +  re(parent_DOW) + pre_rich

nab_4 <- gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    pre.avg.n.rich +
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"), 
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                            
  select = TRUE                           
)

summary(nab_4)

#Nab_5 (preEWM) survey_DOY +  re(parent_DOW) + preEWM

nab_5 <- gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    preEWM_foo +
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"), 
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                            
  select = TRUE                           
)

summary(nab_5)

#Nab_6 (frequency + intensity + recency + preEWM) 
#pre_nab +  survey_DOY + preEWM + re(parent_DOW) + cytrt + prcnt_LZ + yrs.since.tx + preEWM

nab_6 <- gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    preEWM_foo +
    pre.avg.n.ab +
    s(cytrt, k = 5) +
    s(yrs.post.tx, k = 4) + 
    prcnt_LZ +
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"), 
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                            
  select = TRUE                           
)

summary(nab_6)

#Nab_7 (intensity*native_ab + recency + frequency + preEWM)
#survey_DOY + re(parent_DOW) + preEWM + prcnt_LZ*pre_nab + yrs.since.tx + cytrt

nab_7 <- gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    preEWM_foo +
    s(cytrt, k = 5) +
    s(yrs.post.tx, k = 4) + 
    ti(pre.avg.n.ab, k = 5) +          
    ti(prcnt_LZ, k = 5) +                  
    ti(prcnt_LZ, pre.avg.n.ab, k = c(5, 5)) +
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"), 
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                            
  select = TRUE                           
)

summary(nab_7)

#Nab_8 (intensity*native richness + recency + frequency + preEWM)
#survey_DOY + re(parent_DOW) + preEWM + prcnt_LZ*pre_rich + yrs.since.tx + cytrt

nab_8 <- gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    preEWM_foo +
   # s(cytrt, k = 5) +
    s(yrs.post.tx, k = 4) + 
    ti(pre.avg.n.rich, k = 5) +          
    ti(prcnt_LZ, k = 5) +                  
    ti(prcnt_LZ, pre.avg.n.rich, k = c(5, 5)) +
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"), 
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                            
  select = TRUE                           
)

summary(nab_8)

#Nab_9 (intensity*frequency + recency + preEWM)
#pre_nab +  survey_DOY + re(parent_DOW) + preEWM + prcnt_LZ*cytrt + yrs.since.tx

nab_9 <- gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
   # pre.avg.n.ab +
    preEWM_foo +
    s(yrs.post.tx, k = 4) + 
    ti(cytrt, k = 5) +          
    ti(prcnt_LZ, k = 5) +                  
    ti(prcnt_LZ, cytrt, k = c(5, 5)) +
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"), 
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                            
  select = TRUE                           
)

summary(nab_9)

#Nab_10 (recency*preEWM)
#pre_nab +  survey_DOY + prcnt_LZ + cytrt + re(parent_DOW) + preEWM*yrs.since.tx

nab_10 <- gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    pre.avg.n.ab +
    prcnt_LZ +
   # s(cytrt, k = 5) +
    ti(preEWM_foo, k = 5) +          
    ti(yrs.post.tx, k = 4) +                  
    ti(preEWM_foo, yrs.post.tx, k = c(5, 4)) +
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"), 
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                            
  select = TRUE                           
)

summary(nab_10)

# 1. Put all candidate models into a named list
models <- list(
  nab_0 = nab_0,
  nab_1 = nab_1,
  nab_2 = nab_2,
  nab_3 = nab_3,
  nab_4 = nab_4,
  nab_5 = nab_5,
  nab_6 = nab_6,
  nab_7 = nab_7,
  nab_8 = nab_8,
  nab_9 = nab_9,
  nab_10 = nab_10
)

# 2. Extract global overdispersion (scale) from your most complex/global model
#    (Replace 'ewm_7' with whichever model has the fullest parameterization)
phi_global <- summary(nab_10)$scale

# 3. Helper function to extract metrics and compute Quasi-AIC (qAIC)
compare_gam_list <- function(mod_list, phi) {
  
  # Fit a reference binomial version of each model ONLY to extract exact binomial logLik
  # (Quasibinomial returns NA for logLik, so this gives exact quasi-likelihood / phi)
  results <- lapply(names(mod_list), function(name) {
    m <- mod_list[[name]]
    s <- summary(m)
    
    # Re-evaluate binomial log-likelihood at the fitted coefficients
    m_binom <- update(m, family = binomial(link = "logit"))
    ll_binom <- as.numeric(logLik(m_binom))
    edf_total <- sum(m$edf)
    
    # Quasi-AIC = -2 * (binomial logLik / global dispersion) + 2 * edf
    qaic <- -2 * (ll_binom / phi) + 2 * edf_total
    
    data.frame(
      Model         = name,
      Formula       = paste(deparse(formula(m)[[3]]), collapse = " "),
      n             = length(m$y),
      Total_EDF     = round(edf_total, 2),
      Scale_Est     = round(s$scale, 2),
      Dev_Explained = round(s$dev.expl * 100, 1),
      Adj_R2        = round(s$r.sq, 3),
      Neg_REML      = round(as.numeric(m$gcv.ubre), 2),
      qAIC          = round(qaic, 2),
      stringsAsFactors = FALSE
    )
  })
  
  bind_rows(results) %>%
    arrange(qAIC) %>%
    mutate(
      Delta_qAIC  = round(qAIC - min(qAIC), 2),
      qAIC_Weight = round(exp(-0.5 * Delta_qAIC) / sum(exp(-0.5 * Delta_qAIC)), 3)
    )
}

# 4. Run and view the ranked comparison table
comparison_table <- compare_gam_list(models, phi = phi_global)

print(comparison_table %>% select(-Formula))

#nab_0 is top model

#### Native richness ----

#Nrich_0 pre_rich + survey_DOY + re(parent_DOW)

nrich_0 <- gam(
  total.rich ~ 
    pre.richness +
    s(log(station_count), k = 4) +   # Controls for sampling effort / species-area curve
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = nb(link = "log"),         # True count family (handles overdispersion + enables AIC)
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                          
  select = TRUE                           
)

summary(nrich_0)

#Nab_1 (frequency) pre_rich +  survey_DOY + re(parent_DOW) + cytrt

nrich_1 <- gam(
  total.rich ~ 
    pre.richness +
    s(cytrt, k = 5) +
    s(log(station_count), k = 4) +   # Controls for sampling effort / species-area curve
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = nb(link = "log"),         # True count family (handles overdispersion + enables AIC)
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                          
  select = TRUE                           
)

summary(nrich_1)

#Nrich_2 (intensity) pre_rich +  survey_DOY + re(parent_DOW) + prcnt_LZ

nrich_2 <- gam(
  total.rich ~ 
    pre.richness +
    prcnt_LZ +
    s(log(station_count), k = 4) +   # Controls for sampling effort / species-area curve
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = nb(link = "log"),         # True count family (handles overdispersion + enables AIC)
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                          
  select = TRUE                           
)

summary(nrich_2)

#Nrich_3 (recency) pre_rich +  survey_DOY + re(parent_DOW) + yrs.since.tx

nrich_3 <- gam(
  total.rich ~ 
    pre.richness +
    s(yrs.post.tx, k = 4) +
    s(log(station_count), k = 4) +   # Controls for sampling effort / species-area curve
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = nb(link = "log"),         # True count family (handles overdispersion + enables AIC)
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                          
  select = TRUE                           
)

summary(nrich_3)

#Nrich_4 (recency) pre_rich +  survey_DOY + re(parent_DOW) + preEWM

nrich_4 <- gam(
  total.rich ~ 
    pre.richness +
    preEWM_foo +
    s(log(station_count), k = 4) +   # Controls for sampling effort / species-area curve
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = nb(link = "log"),         # True count family (handles overdispersion + enables AIC)
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                          
  select = TRUE                           
)

summary(nrich_4)

#Nrich_5 (frequency + intensity + recency) 
#Pre_rich +  survey_DOY + preEWM + re(parent_DOW) + cytrt + prcnt_LZ + yrs.since.tx 

nrich_5 <- gam(
  total.rich ~ 
    pre.richness +
    preEWM_foo +
    s(cytrt, k = 5) +
    s(yrs.post.tx, k = 4) +
    prcnt_LZ + 
    s(log(station_count), k = 4) +   # Controls for sampling effort / species-area curve
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = nb(link = "log"),         # True count family (handles overdispersion + enables AIC)
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                          
  select = TRUE                           
)

summary(nrich_5)

#Nrich_6 (intensity*native_rich + preEWM + frequency)
#survey_DOY + re(parent_DOW) + preEWM + prcnt_LZ*pre_rich + yrs.since.tx + cytrt

nrich_6 <- gam(
  total.rich ~ 
    preEWM_foo +
    s(cytrt, k = 5) +
    s(yrs.post.tx, k = 4) +
    ti(prcnt_LZ, k = 5) + 
    ti(pre.richness, k = 5) +
    ti(pre.richness, prcnt_LZ, k = c(5, 5)) +
    s(log(station_count), k = 4) +   # Controls for sampling effort / species-area curve
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = nb(link = "log"),         # True count family (handles overdispersion + enables AIC)
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                          
  select = TRUE                           
)

summary(nrich_6)

#Nrich_7 (intensity*frequency + preEWM + recency)
#pre_rich +  survey_DOY + re(parent_DOW) + preEWM + prcnt_LZ*cytrt + yrs.since.tx


nrich_7 <- gam(
  total.rich ~ 
    preEWM_foo +
    pre.richness +
    s(yrs.post.tx, k = 4) +
    ti(prcnt_LZ, k = 5) + 
    ti(cytrt, k = 5) +
    ti(cytrt, prcnt_LZ, k = c(5, 5)) +
    s(log(station_count), k = 4) +   # Controls for sampling effort / species-area curve
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = nb(link = "log"),         # True count family (handles overdispersion + enables AIC)
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                          
  select = TRUE                           
)

summary(nrich_7)

#Nrich_8 (frequency + preEWM*recency)
#pre_rich +  survey_DOY + prcnt_LZ + cytrt + re(parent_DOW) + preEWM*yrs.since.tx

nrich_8 <- gam(
  total.rich ~ 
    preEWM_foo +
    pre.richness +
    s(cytrt, k = 5) +
    ti(prcnt_LZ, k = 5) + 
    ti(yrs.post.tx, k = 4) +
    ti(yrs.post.tx, prcnt_LZ, k = c(4, 5)) +
    s(log(station_count), k = 4) +   # Controls for sampling effort / species-area curve
    s(survey_DOY, k = 4) + 
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = nb(link = "log"),         # True count family (handles overdispersion + enables AIC)
  data = pi.ewmlks,
  method = "REML",                       
  gamma = 1.4,                          
  select = TRUE                           
)

summary(nrich_8)

# 1. Put all candidate models into a named list
models <- list(
  nrich_0 = nrich_0,
  nrich_1 = nrich_1,
  nrich_2 = nrich_2,
  nrich_3 = nrich_3,
  nrich_4 = nrich_4,
  nrich_5 = nrich_5,
  nrich_6 = nrich_6,
  nrich_7 = nrich_7,
  nrich_8 = nrich_8
)

# 2. Extract global overdispersion (scale) from your most complex/global model
#    (Replace 'ewm_7' with whichever model has the fullest parameterization)
phi_global <- summary(nrich_8)$scale

# 3. Helper function to extract metrics and compute Quasi-AIC (qAIC)
compare_nb_list <- function(mod_list) {
  results <- lapply(names(mod_list), function(name) {
    m <- mod_list[[name]]
    s <- summary(m)
    
    data.frame(
      Model         = name,
      Formula       = paste(deparse(formula(m)[[3]]), collapse = " "),
      n             = length(m$y),
      Total_EDF     = round(sum(m$edf), 2),
      Theta         = round(m$family$getTheta(TRUE), 2), # NB dispersion parameter
      Dev_Explained = round(s$dev.expl * 100, 1),
      Adj_R2        = round(s$r.sq, 3),
      Neg_REML      = round(as.numeric(m$gcv.ubre), 2),
      AIC           = round(AIC(m), 2),
      stringsAsFactors = FALSE
    )
  })
  
  bind_rows(results) %>%
    arrange(AIC) %>%
    mutate(
      Delta_AIC  = round(AIC - min(AIC), 2),
      AIC_Weight = round(exp(-0.5 * Delta_AIC) / sum(exp(-0.5 * Delta_AIC)), 3)
    )
}

# 4. Run and view the ranked comparison table
comparison_table <- compare_nb_list(models)
print(comparison_table %>% select(-Formula))

# nrich_6 is top model


# 11/17 MODELING HERE -----
# pi.ewmlks is the main dataset to use, but pre.post.tx can be used if pre-variables are used.



pi.ewmlks <- pi.ewmlks %>%
  mutate(
    treatment_year = droplevels(as.factor(treatment_year)),
    DOW_parent     = droplevels(as.factor(DOW_parent))
  )

ewm_1 <- gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    prcnt_LZ + 
    yrs.post.tx + 
    cytrt + 
    YSI +
    preEWM_foo +
    survey_DOY +
    s(DOW_parent, bs = "re") + 
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"),  # 1. Handles overdispersion
  data = pi.ewmlks,
  method = "REML",                       # 2. Unbiased variance estimation
  gamma = 1.4,                            # 3. Heavy penalty against overfitting
  select = TRUE                           # 4. Enables shrinkage (null-space penalty)
)

ewm_2 <- gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    prcnt_LZ*(yrs.post.tx + cytrt) + survey_DOY +
    s(DOW_parent, bs = "re") +
    s(treatment_year, bs = "re"),
  family = quasibinomial(link = "logit"),  # 1. Handles overdispersion
  data = pi.ewmlks,
  method = "REML",                        # 2. Unbiased variance estimation
  gamma = 1.4,                            # 3. Heavy penalty against overfitting
  select = TRUE                           # 4. Enables shrinkage (null-space penalty)
)

ewm_3 <- gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    prcnt_LZ + 
    s(yrs.post.tx, k=5) + 
    s(cytrt, k = 5) +
    YSI +
    survey_DOY +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),  # 1. Handles overdispersion
  data = pi.ewmlks,
  method = "REML",                       # 2. Unbiased variance estimation
  gamma = 1.4,                            # 3. Heavy penalty against overfitting
  select = TRUE                           # 4. Enables shrinkage (null-space penalty)
)

ewm_4 <- gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    prcnt_LZ + 
    s(yrs.post.tx, k=5) + 
    YSI +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),  # 1. Handles overdispersion
  data = pi.ewmlks,
  method = "REML",                       # 2. Unbiased variance estimation
  gamma = 1.4,                            # 3. Heavy penalty against overfitting
  select = TRUE                           # 4. Enables shrinkage (null-space penalty)
)

ewm_5 <- mgcv::gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~
    prcnt_LZ +
    s(yrs.post.tx, by = prcnt_LZ, k = 5) +
    s(yrs.post.tx, k = 5) + 
    YSI +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
) ####### 

ewm_6 <- mgcv::gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    prcnt_LZ +
    s(cytrt, k = 5) + 
    s(yrs.post.tx, k = 5) + 
    ti(prcnt_LZ, cytrt, k = c(5, 5)) + 
    YSI +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)

ewm_7 <- mgcv::gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    prcnt_LZ +
    s(yrs.post.tx, by = prcnt_LZ, k = 5) +
    s(yrs.post.tx, k = 5) + 
    s(YSI) +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)

ewm_7 <- mgcv::gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    prcnt_LZ +
    s(yrs.post.tx, by = prcnt_LZ, k = 5) +
    s(yrs.post.tx, k = 5) + 
    cytrt +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)

ewm_8 <- mgcv::gam(
  cbind(myriophyllum_spicatum, pmax(0, station_count - myriophyllum_spicatum)) ~ 
    prcnt_LZ +
    s(yrs.post.tx, by = prcnt_LZ, k = 5) +
    s(yrs.post.tx, k = 5) + 
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)




anova(ewm_5, ewm_10, ewm_11, test = "F")

#### native abundance ----

nab_1 <- mgcv::gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    prcnt_LZ +
    s(cytrt, k = 5) + 
    s(yrs.post.tx, k = 5) + 
    YSI +
    pre.avg.n.ab +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)

nab_2 <- mgcv::gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    prcnt_LZ +
    s(cytrt, k = 5) + 
    s(yrs.post.tx, k = 5) + 
    s(yrs.post.tx, by = prcnt_LZ, k = 5) +
    s(cytrt, by = prcnt_LZ, k = 5) +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
) 

nab_3 <-  mgcv::gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    prcnt_LZ +
    s(cytrt, k = 5) + 
    s(yrs.post.tx, k = 5) + 
    preEWM_foo +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)

nab_4 <-  mgcv::gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    prcnt_LZ +
    s(cytrt, k = 5) + 
    s(yrs.post.tx, k = 5) + 
    EWM_foo +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)

nab_5 <-  mgcv::gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    prcnt_LZ + 
    s(yrs.post.tx, k = 5) +
    s(cytrt, k = 5) + 
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)

nab_5 <-  mgcv::gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    prcnt_LZ + 
    s(yrs.post.tx, k = 5) +
    s(cytrt, k = 5) + 
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
) ##### top? ----- 

nab_6 <-  mgcv::gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    prcnt_LZ + 
    YSI +
    s(cytrt, k = 5) + 
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)

nab_7 <-  mgcv::gam(
  cbind(nat.ab, pmax(0, station_count - nat.ab)) ~ 
    prcnt_LZ + 
    s(cytrt, k = 5) + 
    survey_DOY +
    pre.avg.n.rich +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = quasibinomial(link = "logit"),
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
) #### top? -----

AIC(nab_1, nab_2, nab_3, nab_5, nab_6, nab_7)

# native richness -----
rich_1 <- mgcv::gam(
  avg.rich ~ 
    prcnt_LZ +
    s(cytrt, k = 5) + 
    s(yrs.post.tx, k = 5) + 
    YSI +
    pre.avg.n.rich +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = Gamma(link = "log"),
  weights = station_count,
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
) #### top ----

rich_2 <- mgcv::gam(
  avg.rich ~ 
    prcnt_LZ +
    s(cytrt, k = 5) + 
    s(yrs.post.tx, k = 5) + 
    YSI +
    pre.richness +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = Gamma(link = "log"),
  weights = station_count,
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
) #### top ----

rich_2 <- mgcv::gam(
  avg.rich ~ 
    prcnt_LZ +
    s(cytrt, k = 5) + 
    s(yrs.post.tx, k = 5) + 
    s(yrs.post.tx, by = prcnt_LZ, k = 5) +
    s(cytrt, by = prcnt_LZ, k = 5) +
    YSI +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = Gamma(link = "log"),
  weights = station_count,
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)

rich_3 <- mgcv::gam(
  avg.rich ~ 
    s(cytrt, k = 5) + 
    YSI +
    survey_DOY +
    s(DOW_parent, bs = "re"),
  family = Gamma(link = "log"),
  weights = station_count,
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)

rich_4 <- mgcv::gam(
  avg.rich ~ 
    s(cytrt, k = 5) + 
    YSI +
    survey_DOY +
    preEWM_foo +
    s(DOW_parent, bs = "re"),
  family = Gamma(link = "log"),
  weights = station_count,
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)

totalrich <-  mgcv::gam(
  total.rich ~ 
    prcnt_LZ +
    s(cytrt, k = 5) + 
    s(yrs.post.tx, k = 5) + 
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = Gamma(link = "log"),
  weights = station_count,
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE)

totalrich_2 <- mgcv::gam(
  total.rich ~ 
    prcnt_LZ +
    s(cytrt, k = 5) + 
    s(yrs.post.tx, k = 5) + 
    s(yrs.post.tx, by = prcnt_LZ, k = 5) +
    s(cytrt, by = prcnt_LZ, k = 5) +
    survey_DOY +
    s(treatment_year, bs = "re") +
    s(DOW_parent, bs = "re"),
  family = Gamma(link = "log"),
  weights = station_count,
  data = pi.ewmlks,
  method = "REML",
  gamma = 1.4,
  select = TRUE
)

# figures -----
library(ggplot2)
library(dplyr)

# 1. Create a prediction grid varying cytrt while holding other covariates at their medians
newdat <- tibble(
  cytrt          = seq(min(pi.ewmlks$cytrt, na.rm = TRUE),
                       max(pi.ewmlks$cytrt, na.rm = TRUE),
                       length.out = 200),
  prcnt_LZ       = median(pi.ewmlks$prcnt_LZ, na.rm = TRUE),
  yrs.post.tx    = median(pi.ewmlks$yrs.post.tx, na.rm = TRUE),
  YSI            = median(pi.ewmlks$YSI, na.rm = TRUE),
  survey_DOY     = median(pi.ewmlks$survey_DOY, na.rm = TRUE),
  # Valid placeholder levels required by predict(), though excluded from prediction below
  DOW_parent     = pi.ewmlks$DOW_parent[1],
  treatment_year = pi.ewmlks$treatment_year[1]
)

# 2. Predict on the log-link scale excluding random effects (population-level marginal trend)
pred <- predict(
  rich_1,
  newdata = newdat,
  type    = "link",
  se.fit  = TRUE,
  exclude = c("s(DOW_parent)", "s(treatment_year)")
)

# 3. Back-transform predictions and 95% confidence intervals to the richness scale
newdat <- newdat %>%
  mutate(
    fit   = exp(pred$fit),
    lower = exp(pred$fit - 1.96 * pred$se.fit),
    upper = exp(pred$fit + 1.96 * pred$se.fit)
  )

# 4. Plot population-level smooth + 95% CI over observed survey points
ggplot() +
  geom_jitter(
    data   = pi.ewmlks,
    aes(x = cytrt, y = avg.rich, size = station_count),
    width  = 0.12,
    height = 0,
    alpha  = 0.45,
    color  = "grey35"
  ) +
  geom_ribbon(
    data = newdat,
    aes(x = cytrt, ymin = lower, ymax = upper),
    fill  = "#1b7837",
    alpha = 0.22
  ) +
  geom_line(
    data = newdat,
    aes(x = cytrt, y = fit),
    color     = "#1b7837",
    linewidth = 1.2
  ) +
  scale_x_continuous(breaks = seq(floor(min(pi.ewmlks$cytrt, na.rm = TRUE)),
                                  ceiling(max(pi.ewmlks$cytrt, na.rm = TRUE)),
                                  by = 1)) +
  scale_size_continuous(name = "Stations Surveyed", range = c(1.5, 4.5)) +
  labs(
    x        = "Cumulative Treatments (cytrt)",
    y        = "Mean Native Richness per Rake Station",
    subtitle = paste0(
      "GAM smooth (95% CI) held at median survey DOY (",
      round(median(pi.ewmlks$survey_DOY, na.rm = TRUE)),
      "), littoral %, YSI, and years post-treatment"
    )
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    plot.subtitle   = element_text(size = 9.5, color = "grey30")
  
  )

df_plot <- df %>%
  filter(!is.na(YSI), !is.na(myriophyllum_spicatum), !is.na(station_count), station_count > 0) %>%
  mutate(ewm_freq = myriophyllum_spicatum / station_count)

ggplot(df_plot, aes(x = YSI, y = ewm_freq)) +
  # Slight vertical jitter helps prevent overlapping points at 0 and 1
  geom_jitter(alpha = 0.4, width = 0, height = 0.015, color = "#2b5c8f") +
  # Weighted logistic regression curve (respects 0 to 1 bounds and sample size per lake)
  geom_smooth(
    method = "glm",
    method.args = list(family = "binomial"),
    aes(weight = station_count),
    color = "#d95f02",
    fill = "#d95f02",
    alpha = 0.2
  ) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(-0.02, 1.02)) +
  labs(
    title = "Eurasian Watermilfoil Frequency vs. YSI",
    x = "YSI",
    y = "EWM Frequency of Occurrence (myriophyllum_spicatum / station_count)"
  ) +
  theme_classic(base_size = 13)

plot(
  pi.ewmlks$pre.avg.n.rich, pi.ewmlks$pre.avg.n.ab,
  pch = 16, col = rgb(0.1, 0.4, 0.6, 0.5),
  xlab = "Pre-Treatment Rake Average Native Richness ",
  ylab = "Pre-Treatment Rake Average Native Abundance",
  main = "Collinearity Check: pre.avg.n.rich vs. pre.avg.n.ab"
)
abline(lm(pre.avg.n.rich ~ pre.avg.n.ab, data = pi.ewmlks), col = "firebrick", lwd = 2)

cor.test(pi.ewmlks$pre.avg.n.rich, pi.ewmlks$pre.avg.n.ab, method = "spearman", use = "complete.obs")

library(ggplot2)
library(dplyr)
library(tidyr)

# 1. Subset to the exact n = 142 complete observations used in nab_7
df_mod <- pi.ewmlks %>%
  drop_na(
    nat.ab, station_count, prcnt_LZ, cytrt,
    survey_DOY, pre.avg.n.rich, treatment_year, DOW_parent
  )

# 2. Build a 2D prediction grid across observed ranges of cytrt and prcnt_LZ,
#    holding survey_DOY and pre-treatment native richness at their medians
grid <- expand_grid(
  cytrt          = seq(min(df_mod$cytrt), max(df_mod$cytrt), length.out = 120),
  prcnt_LZ       = seq(min(df_mod$prcnt_LZ), max(df_mod$prcnt_LZ), length.out = 120),
  survey_DOY     = median(df_mod$survey_DOY),
  pre.avg.n.rich = median(df_mod$pre.avg.n.rich),
  # Valid placeholder levels required by predict(), excluded below
  DOW_parent     = df_mod$DOW_parent[1],
  treatment_year = df_mod$treatment_year[1]
)

# 3. Predict population-level proportion of stations with native plants (0 to 1)
grid$pred_nat <- predict(
  nab_7,
  newdata = grid,
  type    = "response",
  exclude = c("s(DOW_parent)", "s(treatment_year)")
)

# 4. Plot heatmap with contour lines and observed survey points overlaid
ggplot() +
  geom_raster(
    data = grid,
    aes(x = cytrt, y = prcnt_LZ, fill = pred_nat),
    interpolate = TRUE
  ) +
  geom_contour(
    data      = grid,
    aes(x = cytrt, y = prcnt_LZ, z = pred_nat),
    color     = "white",
    alpha     = 0.6,
    linewidth = 0.45
  ) +
  # Overlay observed surveys (sharing the same fill scale) to show data coverage
  geom_jitter(
    data   = df_mod,
    aes(x = cytrt, y = prcnt_LZ, fill = nat.ab / station_count),
    width  = 0.1,
    height = 0,
    shape  = 21,
    color  = "black",
    stroke = 0.6,
    size   = 2.6,
    alpha  = 0.9
  ) +
  scale_fill_viridis_c(
    option = "viridis",
    name   = "Native Frequency\nof Occurrence",
    limits = c(0, 1),
    labels = scales::percent_format(accuracy = 1)
  ) +
  scale_x_continuous(
    breaks = seq(min(df_mod$cytrt), max(df_mod$cytrt), by = 1),
    expand = expansion(mult = 0.03)
  ) +
  scale_y_continuous(expand = expansion(mult = 0.03)) +
  labs(
    x        = "Cumulative Treatments (cytrt)",
    y        = "Percent Littoral Zone (prcnt_LZ)",
    subtitle = paste0(
      "Predicted native frequency (contours) & observed surveys (points, n = ", nrow(df_mod),
      ") at median DOY (", round(median(df_mod$survey_DOY)),
      ") and pre-tx richness (", round(median(df_mod$pre.avg.n.rich), 2), ")"
    )
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.subtitle = element_text(size = 9, color = "grey30")
  )

library(ggplot2)
library(dplyr)
library(tidyr)

# 1. Subset to the exact n = 142 complete observations used in ewm_11
df_mod <- pi.ewmlks %>%
  drop_na(
    myriophyllum_spicatum, station_count, prcnt_LZ, yrs.post.tx,
    pre.avg.n.ab, pre.avg.n.rich, survey_DOY, treatment_year, DOW_parent
  )

# 2. Create prediction grid across yrs.post.tx holding other covariates at medians
newdat <- tibble(
  yrs.post.tx    = seq(min(df_mod$yrs.post.tx), max(df_mod$yrs.post.tx), length.out = 200),
  prcnt_LZ       = median(df_mod$prcnt_LZ),
  pre.avg.n.ab   = median(df_mod$pre.avg.n.ab),
  pre.avg.n.rich = median(df_mod$pre.avg.n.rich),
  survey_DOY     = median(df_mod$survey_DOY),
  # Valid placeholder levels required by predict(), excluded below
  DOW_parent     = df_mod$DOW_parent[1],
  treatment_year = df_mod$treatment_year[1]
)

# 3. Predict on the logit-link scale excluding random effects (population-level trend)
pred <- predict(
  ewm_11,
  newdata = newdat,
  type    = "link",
  se.fit  = TRUE,
  exclude = c("s(DOW_parent)", "s(treatment_year)")
)

# 4. Back-transform predictions and 95% CIs to frequency of occurrence (0 to 1)
newdat <- newdat %>%
  mutate(
    fit   = plogis(pred$fit),
    lower = plogis(pred$fit - 1.96 * pred$se.fit),
    upper = plogis(pred$fit + 1.96 * pred$se.fit)
  )

# 5. Plot population-level smooth + 95% CI over observed survey points
ggplot() +
  geom_jitter(
    data   = df_mod,
    aes(x = yrs.post.tx, y = myriophyllum_spicatum / station_count, size = station_count),
    width  = 0.12,
    height = 0,
    alpha  = 0.45,
    color  = "grey35"
  ) +
  geom_ribbon(
    data = newdat,
    aes(x = yrs.post.tx, ymin = lower, ymax = upper),
    fill  = "#c0392b",
    alpha = 0.22
  ) +
  geom_line(
    data = newdat,
    aes(x = yrs.post.tx, y = fit),
    color     = "#c0392b",
    linewidth = 1.2
  ) +
  scale_x_continuous(
    breaks = seq(floor(min(df_mod$yrs.post.tx)), ceiling(max(df_mod$yrs.post.tx)), by = 1)
  ) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, 1)
  ) +
  scale_size_continuous(name = "Stations Surveyed", range = c(1.5, 4.5)) +
  labs(
    x        = "Years Post-Treatment (yrs.post.tx)",
    y        = expression(italic("Myriophyllum spicatum")~"Frequency of Occurrence"),
    subtitle = paste0(
      "GAM smooth (95% CI, n = ", nrow(df_mod),
      ") held at median DOY (", round(median(df_mod$survey_DOY)),
      "), littoral %, and pre-tx native abundance/richness"
    )
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    plot.subtitle   = element_text(size = 9, color = "grey30")
  )
