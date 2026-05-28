## Vitals Sandbox
## 0.5 Analysis datasets
## Version 5.1: Loading and joining new data
## Nick Cardamone
## Date: 5/1/2025
## Last updated: 3/13/2026

## Objective: Join all datasets together and create vital-specific datasets.

library(DBI) # Working with data in databases
library(dbplyr) # Working with data in databases
library(dplyr) # manipulate data
library(data.table) # working with big data
library(matrixStats) # functions that apply to rows and columns of matrices (fast)
library(stringr) # string var manipulation
library(arrow) # parquet files 
library(VINCI) # helper for accessing VINCI servers / databases
library(tidyverse) # helper functions
library(lubridate) # date/time variables
library(janitor) # data cleaning
library(readxl) # read excel files
library(openxlsx) # read excel files
library(future) # parallelization
library(knitr)

'%!in%' <- function(x,y)!('%in%'(x,y))


# Connect to databases (adjust as needed)
con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
con_cdw <- VINCI_DB(database = 'CDWWork')

#table_names <- tibble(name = dbListTables(con_vinci))

# Set working directory
setwd("P:/ORD_Schwartz_202412057D/nick/Vitals Sandbox/R/Vitals-Sandbox/")

# Open parquets #
ed_visits <- open_dataset("parquet/ed_visits_vitals.parquet") %>% 
  transmute(EDISLogSID = as.character(EDISLogSID)
            ,PatientSID
            ,Sta3n
            ,Age
            ,Disposition
            ,admit
            ,died
            ,DeathDate
            ,PatientArrivalDateTime
            ,Gender
            ,RaceEth
            ,PatientVisitReason
            ,AssignedProviderSID
            ,no_provider = if_else(AssignedProviderSID == -1 | is.na(AssignedProviderSID), 1, 0)
            ,Acuity)# %>% # Demographics
  #filter(as.Date(PatientArrivalDateTime) <= DeathDate | is.na(DeathDate)) # remove people with death date before arrival time (n=1,651)

# Test to see if there are duplicate ED Visits
ed_persons <- ed_visits %>% transmute(PatientSID, 
                                      Disposition,
                                      date = as.Date(PatientArrivalDateTime)) %>% distinct()

ed_visits_filtered <- open_dataset("parquet/ed_visits_filtered.parquet") %>% 
  transmute( EDISLogSID = as.character(EDISLogSID)
             ,TEMPERATURE
             ,PULSE
             ,SYSBP
             ,O2 = `PULSE OXIMETRY`)

ed_prov_info <- open_dataset('parquet/ed_prov_info.parquet') %>% 
  transmute(EDISLogSID = as.character(EDISLogSID), allo_osto_physician, 
            emergency_med, 
            internal_med,
            hospitalist,
            family_med,
            gen_practice,
            classification,
            physician, 
            nonphysician) # provider information

inpat_admits_ptf_slim <- open_dataset('parquet/inpat_current_filt_arrange.parquet') %>% 
  transmute(EDISLogSID = as.character(EDISLogSID), 
            inpat_days,
            discharge_24 = as.numeric(inpat_days < 1),
            discharge_36 = as.numeric(inpat_days < 1.5),
            discharge_48 = as.numeric(inpat_days < 2)) #inpatient stay

dx <- open_dataset('parquet/dx2.parquet') %>% transmute(EDISLogSID = as.character(EDISLogSID), comorb_sum) #comorbidity
orders <- open_dataset('parquet/orders_new.parquet') %>% transmute(EDISLogSID = as.character(EDISLogSID), count_L, count_M, count_R) #orders
inpat_los <- open_dataset('parquet/inpat_los.parquet') %>% transmute(EDISLogSID = as.character(EDISLogSID), visits, days_inpatient) # inpatient length of stay

analysis_data <- ed_visits %>%
  left_join(orders, by = "EDISLogSID") %>%  # Join orders data
  left_join(ed_visits_filtered, by = "EDISLogSID") %>% 
  left_join(ed_prov_info, by = "EDISLogSID") %>% # Join visit-specific provider data
  left_join(inpat_admits_ptf_slim, by = "EDISLogSID") %>%  # Join inpatient stay data 
  left_join(dx, by = "EDISLogSID") %>%  # Join dx data
  left_join(inpat_los, by = "EDISLogSID") %>%  # Join inpatient length of stay in previous year data
  write_parquet("parquet/analysis_dataset.parquet")

# All exclusions:

analysis_data <- open_dataset("parquet/analysis_dataset.parquet") 

analysis_data %>% select(EDISLogSID) %>% collect() %>% nrow()

analysis_data %>% select(count_M) %>% collect() %>% table()
analysis_data %>% select(count_L) %>% collect() %>% table()
analysis_data %>% select(count_R) %>% collect() %>% table()

# 29,212,469 visits

# Exclusion 1. Exclude those below 20 and above 99 years of age, exclude AMA, eloped, left, or error
analysis_data <- analysis_data %>% filter(between(Age, 20, 99))
analysis_data %>% select(EDISLogSID) %>% collect() %>% nrow()

# 29,143,206 visits

# Exclusion 2. those who died in the ED, and those seen in a non-major ED. 
analysis_data <- analysis_data %>% filter(died == 0) # must not have died in ED 
analysis_data %>% select(EDISLogSID) %>% collect() %>% nrow()

# 28,974,912 visits

# Exclusion 3. Exclude those seen by no provider or ineligible provider (e.g. rn), 
analysis_data <- analysis_data %>% filter(physician == 1 | nonphysician == 1) # must be a physician or non-physician provider
analysis_data %>% select(EDISLogSID) %>% collect() %>% nrow()

# 27,484,133 visits

# Exclusion 4. Exclude those seen in a non-major ED. 
analysis_data <- analysis_data %>% collect() %>% filter(Sta3n %!in% c('442', '502', '503', '515', '518', '542', '550', '562', '585', '608', '620', '631', '649', '653', '655', '656', '666', '668', '676'))

# 26,851,977 visits

# Exclusion 5. Exclude those with ED disposition of AMA, ELOPE, LEFT, ERROR

analysis_data <- analysis_data %>% filter(!str_detect(Disposition, regex("ama|elope|left|error", ignore_case = TRUE)))

# 26,365,679 visits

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

write_parquet(analysis_data_filtered, "parquet/analysis_dataset_filtered_old.parquet")




