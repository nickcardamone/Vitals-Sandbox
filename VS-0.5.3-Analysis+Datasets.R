## Vitals Sandbox
## 0.5 Analysis Datasets
## Version 5.3
## Last updated: October 2025

## Objective: Join all datasets together and create vital-specific datasets.

library(DBI)
library(dbplyr)
library(dplyr)
library(data.table)
library(matrixStats)
library(stringr)
library(arrow)
library(VINCI)
library(tidyverse)
library(lubridate)
library(janitor)
library(readxl)
library(openxlsx)
library(future)
library(knitr)

'%!in%' <- function(x,y)!('%in%'(x,y))

# Connect to databases (MODIFY THESE CONNECTIONS)
con_vinci <- VINCI_DB(database = '[YOUR_VINCI_DATABASE]')
con_cdw <- VINCI_DB(database = 'CDWWork')

# Set working directory (MODIFY THIS PATH)
# setwd("[YOUR_PROJECT_DIRECTORY]")

# Open parquet files from previous preprocessing steps

# Demographics and visit information
ed_visits <- open_dataset("parquet/ed_visits_vitals.parquet") %>% 
  transmute(EDISLogSID = as.character(EDISLogSID),
            PatientSID,
            Sta3n,
            Age,
            Disposition,
            admit,
            died,
            DeathDate,
            PatientArrivalDateTime,
            Gender,
            RaceEth,
            PatientVisitReason,
            AssignedProviderSID,
            no_provider = if_else(AssignedProviderSID == -1 | is.na(AssignedProviderSID), 1, 0),
            Acuity)

# Vital signs
ed_visits_filtered <- open_dataset("parquet/ed_visits_filtered.parquet") %>% 
  transmute(EDISLogSID = as.character(EDISLogSID),
            TEMPERATURE,
            PULSE,
            SYSBP,
            O2 = `PULSE OXIMETRY`)

# Provider information
ed_prov_info <- open_dataset('parquet/ed_prov_info.parquet') %>% 
  transmute(EDISLogSID = as.character(EDISLogSID), 
            allo_osto_physician, 
            emergency_med, 
            internal_med,
            hospitalist,
            family_med,
            gen_practice,
            classification,
            physician, 
            nonphysician)

# Inpatient stay information
inpat_admits_ptf_slim <- open_dataset('parquet/inpat_current_filt_arrange.parquet') %>% 
  transmute(EDISLogSID = as.character(EDISLogSID), 
            discharge_24 = as.numeric(inpat_days < 1),
            discharge_36 = as.numeric(inpat_days < 1.5),
            discharge_48 = as.numeric(inpat_days < 2))

# Comorbidity scores
dx <- open_dataset('parquet/dx2.parquet') %>% 
  transmute(EDISLogSID = as.character(EDISLogSID), comorb_sum)

# Orders (medications, labs, radiology)
orders <- open_dataset('parquet/orders_new.parquet') %>% 
  transmute(EDISLogSID = as.character(EDISLogSID), count_L, count_M, count_R)

# Inpatient length of stay in prior year
inpat_los <- open_dataset('parquet/inpat_los.parquet') %>% 
  transmute(EDISLogSID = as.character(EDISLogSID), visits, days_inpatient)

# Join all datasets
analysis_data <- ed_visits %>%
  left_join(orders, by = "EDISLogSID") %>%
  left_join(ed_visits_filtered, by = "EDISLogSID") %>% 
  left_join(ed_prov_info, by = "EDISLogSID") %>%
  left_join(inpat_admits_ptf_slim, by = "EDISLogSID") %>%
  left_join(dx, by = "EDISLogSID") %>%
  left_join(inpat_los, by = "EDISLogSID") %>%
  write_parquet("parquet/analysis_dataset.parquet")

# Apply exclusion criteria
analysis_data <- open_dataset("parquet/analysis_dataset.parquet") 

# Exclusion 1: Age between 20 and 99 years
analysis_data <- analysis_data %>% filter(between(Age, 20, 99))

# Exclusion 2: Did not die in ED
analysis_data <- analysis_data %>% filter(died == 0)

# Exclusion 3: Seen by eligible provider (physician or non-physician provider)
analysis_data <- analysis_data %>% filter(physician == 1 | nonphysician == 1)

# Exclusion 4: Exclude specific facility types (non-major EDs)
# REDACTED: Specific Sta3n values removed for de-identification
analysis_data <- analysis_data %>% collect() %>% 
  filter(Sta3n %!in% c('[REDACTED_FACILITY_LIST]'))

# Exclusion 5: Exclude certain ED dispositions (AMA, left, error)
analysis_data <- analysis_data %>% 
  filter(!str_detect(Disposition, regex("ama|elope|left|error", ignore_case = TRUE)))

# Create final filtered analysis dataset with derived variables
analysis_data_filtered <- analysis_data %>% 
  transmute(
    EDISLogSID,
    PatientSID,
    gender = factor(Gender),
    raceeth = factor(RaceEth),
    Age,
    age_group = factor(floor(Age / 5) * 5),
    comorb_sum,
    days_inpatient,
    site = factor(Sta3n),
    provider_id = factor(AssignedProviderSID),
    
    ProviderGroup = if_else(allo_osto_physician == 1 & classification == 1, 1, 0),
    PatientArrivalDateTime,
    hour = factor(hour(PatientArrivalDateTime)),
    weekday = factor(lubridate::wday(PatientArrivalDateTime, label = T, week_start = 1)),
    month = factor(month(PatientArrivalDateTime)),
    year = factor(year(PatientArrivalDateTime)),

    ESI_num = as.numeric(Acuity), 
    ESI = factor(Acuity),
    
    TEMPERATURE,
    PULSE,
    SYSBP,
    O2,
    
    admit,
    count_L,
    count_R,
    count_M,
    discharge_24,
    discharge_36,
    discharge_48,
    dead30 = if_else(!is.na(DeathDate) & difftime(DeathDate, PatientArrivalDateTime, units = "days") <= 30, 1, 0),
  )

write_parquet(analysis_data_filtered, "parquet/analysis_dataset_filtered.parquet")
