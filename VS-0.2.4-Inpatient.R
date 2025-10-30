## Vitals Sandbox
## 0.2 Inpatient
## Version 2.4: Only use OMOP tables
## Last updated: October 2025

## Objective: Extract variables for inpatient stay.

library(DBI)
library(dbplyr)
library(dplyr)
library(data.table)
library(comorbidity)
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
library(tictoc)

# Set working directory (MODIFY THIS PATH)
# setwd("[YOUR_PROJECT_DIRECTORY]")

# Connect to databases (MODIFY THESE CONNECTIONS)
con_vinci <- VINCI_DB(database = '[YOUR_VINCI_DATABASE]')
con_cdw <- VINCI_DB(database = 'CDWWork')

# Load OMOP crosswalk data
cw_sid <- tbl(con_vinci, in_schema('Dflt', 'cw_sid'))
edislog <- tbl(con_vinci, in_schema('Src', 'EDIS_EDISLog'))

# Load OMOP crosswalk table
omop_xw <- tbl(con_cdw, in_schema('OMOPV5Map', 'SPatient_PERSON'))

# Get ED visits with OMOP PERSON_ID
tempED <- edislog %>%
  filter(PatientArrivalDateTime >= as.POSIXct('2011-01-01'),
         PatientArrivalDateTime < as.POSIXct('2025-01-01')) %>% 
  inner_join(cw_sid %>% select(PatientICN, PatientSID), by= "PatientSID") %>%
  select(
    EDISLogSID,
    PatientICN,
    PatientArrivalDateTime,
    PatientDepartureDateTime
  )

tempED <- omop_xw %>% 
  inner_join(tempED, by= "PatientICN", copy = T) %>%
  select(
    EDISLogSID,
    PERSON_ID,
    PatientICN,
    PatientArrivalDateTime,
    PatientDepartureDateTime
  ) %>%
  mutate(
    timecutoff1 = sql("DATEADD(YEAR, -1, PatientArrivalDateTime)"),
    timecutoff2 = sql("DATEADD(DAY, -1, PatientArrivalDateTime)"),
    timecutoff3 = sql("DATEADD(YEAR, 1, PatientArrivalDateTime)")
  )

# Prepare the OMOP visit table - take only inpatient visits
omop_inpatient <-tbl(con_cdw, in_schema('OMOPV5', 'VISIT_OCCURRENCE')) %>% 
  dplyr::filter(x_Source_Table == "Inpat_Inpatient" & (VISIT_CONCEPT_ID == 9201 | VISIT_CONCEPT_ID == 800000001))
# 9201 = Inpatient Visit
# 800000001 = Inpatient Observation Visit

### Days in inpatient care in 365 days prior to hospitalization:
inpat_base <- tempED %>% 
  inner_join(omop_inpatient , by = "PERSON_ID") 

inpat_pyear <- inpat_base %>% 
  filter(VISIT_START_DATETIME >= timecutoff1 & VISIT_END_DATETIME < PatientArrivalDateTime) %>% 
  transmute(EDISLogSID, PatientICN, PERSON_ID, VISIT_START_DATETIME, VISIT_END_DATETIME, PatientArrivalDateTime)

# Calculate length of stay
inpat_los <- inpat_pyear %>% 
  collect() %>% 
  mutate(los = as.numeric(VISIT_END_DATETIME - VISIT_START_DATETIME)/86400) %>%
  distinct()

setDT(inpat_los)

# Summarize total days and number of visits
inpat_los_sum <- inpat_los[, .(visits = .N, days_inpatient = floor(sum(los))), by = EDISLogSID]

inpat_los_sum %>% write_parquet('parquet/inpat_los.parquet')

### Time spent in acute inpatient stay following ED visit
# Keep all inpatient records that start within 1 day of PatientDepartureDateTime
inpat_current <- inpat_base %>% 
  filter(timecutoff2 <= VISIT_START_DATETIME & timecutoff3 >= VISIT_END_DATETIME) %>% 
  collect() %>% 
  mutate(gap_hrs = (VISIT_START_DATETIME - PatientDepartureDateTime)/3600) %>%
  transmute(PatientICN, PERSON_ID, EDISLogSID, PatientArrivalDateTime, PatientDepartureDateTime, 
            gap_hrs, VISIT_START_DATETIME, VISIT_END_DATETIME, CARE_SITE_ID, VISIT_SOURCE_VALUE, x_Source_Table) %>% 
  filter(abs(gap_hrs) <= 8) %>% # 8-hour gap tolerated
  arrange(EDISLogSID, PatientArrivalDateTime, PatientDepartureDateTime, VISIT_START_DATETIME, VISIT_END_DATETIME) %>% 
  distinct(EDISLogSID, .keep_all = T) %>%
  mutate(inpat_days = (VISIT_END_DATETIME - VISIT_START_DATETIME)/ddays(1)) %>% 
  write_parquet('parquet/inpat_current_filt_arrange.parquet')
