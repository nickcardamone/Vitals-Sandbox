## Vitals Sandbox
## 0.2 Inpatient
## Version 2.2: Add prior-year length of inpatient stay, cumulative.
## Version 2.3: Use OMOP tables to define current inpatient stay length
## Version 2.4: Only use OMOP tables
## Nick Cardamone
## Date: 5/1/2025
## Last updated: 7/15/2025

## Objective: Extract variables for inpatient stay.

library(DBI) # Working with data in databases
library(dbplyr) # Working with data in databases
library(dplyr) # manipulate data
library(data.table) # working with big data
library(comorbidity) #processing elixhauser data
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
library(tictoc) # code timing functions

# Set working directory
#setwd("P://ORD_Schwartz_202412057D//nick//R//Vitals-Sandbox//")

# Connect to databases (adjust as needed)
con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
con_cdw <- VINCI_DB(database = 'CDWWork')

#Load OMOP crosswalk data
# load relevant patientsids, patienticns, and scrssn
cw_sid <- tbl(con_vinci, in_schema('Dflt', 'cw_sid'))

edislog <- tbl(con_vinci, in_schema('Src', 'EDIS_EDISLog')) # EDISLog

# Load OMOP crosswalk table. Extract all PERSON_IDs that are among our cohort of ED visits via joining on PatientICN

omop_xw <- tbl(con_cdw, in_schema('OMOPV5Map', 'SPatient_PERSON'))

tempED <- edislog %>%
  filter(PatientArrivalDateTime >= as.POSIXct('2011-01-01'),
         PatientArrivalDateTime < as.POSIXct('2025-01-01')) %>% 
  inner_join(cw_sid %>% select(PatientICN, PatientSID), by= "PatientSID") 
  select(
    EDISLogSID,
    PatientICN,
    PatientArrivalDateTime,
    timecutoff,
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
  ) 

tempED <- tempED %>% 
  mutate(
    timecutoff1 = sql("DATEADD(YEAR, -1, PatientArrivalDateTime)"),
    timecutoff2 = sql("DATEADD(DAY, -1, PatientArrivalDateTime)"),
    timecutoff3 = sql("DATEADD(YEAR, 1, PatientArrivalDateTime)")
  )


# Prepare the OMOP visit table - take only inpatient visits
omop_inpatient <-tbl(con_cdw, in_schema('OMOPV5', 'VISIT_OCCURRENCE')) %>% 
  dplyr::filter(x_Source_Table == "Inpat_Inpatient" & (VISIT_CONCEPT_ID == 9201 | VISIT_CONCEPT_ID == 800000001))
#9201 = Inpatient Visit
#800000001 = Inpatient Observation Visit

### Days in inpatient care in 365 days prior to hospitalization:
# Join inpatient visits table to crosswalk table
# Create timecutoff variable which is a year prior to their arrival
# Take only rows where the visit date starts within a year of the target ED visit and ends before target ED visit admission.
inpat_base <- tempED %>% 
  inner_join(omop_inpatient , by = "PERSON_ID") 

inpat_pyear <- inpat_base %>% 
  filter(VISIT_START_DATETIME >= timecutoff & VISIT_END_DATETIME < PatientArrivalDateTime) %>% 
  transmute(EDISLogSID, PatientICN, PERSON_ID, VISIT_START_DATETIME, VISIT_END_DATETIME, PatientArrivalDateTime)

inpat_pyear <- tempED %>% 
  inner_join(omop_inpatient , by = "PERSON_ID") %>% 
  filter(VISIT_START_DATETIME >= timecutoff & VISIT_END_DATETIME < PatientArrivalDateTime) %>% 
  transmute(EDISLogSID, PatientICN, PERSON_ID, VISIT_START_DATETIME, VISIT_END_DATETIME, PatientArrivalDateTime)

# Create inpat_los which 
inpat_los <- inpat_pyear %>% 
  collect() %>% 
  mutate(los = as.numeric(VISIT_END_DATETIME - VISIT_START_DATETIME)/86400) 

inpat_los <- inpat_los %>% distinct()

chk <- get_dupes(inpat_los)

setDT(inpat_los)

inpat_los_sum <- inpat_los[, .(visits = .N, days_inpatient = floor(sum(los))), by = EDISLogSID] # sum length of stay

inpat_los_sum %>%  write_parquet('parquet/inpat_los.parquet')

table(inpat_los_sum$days_inpatient)


# Testing:
# Table values (make sure it's between 0 and 365)

### Time spent in acute inpatient stay
# Keep all inpatient records that start within 1 day of PatientDepartureDateTime
inpat_current <- inpat_base %>% 
  filter(timecutoff2 <= VISIT_START_DATETIME & timecutoff3 >= VISIT_END_DATETIME) %>% 
  collect() %>% 
  mutate(gap_hrs = (VISIT_START_DATETIME - PatientDepartureDateTime)/3600) %>% #convert to hours
  transmute(PatientICN, PERSON_ID, EDISLogSID, PatientArrivalDateTime, PatientDepartureDateTime, gap_hrs, VISIT_START_DATETIME, VISIT_END_DATETIME, CARE_SITE_ID, VISIT_SOURCE_VALUE, x_Source_Table) %>% 
  filter(abs(gap_hrs) <= 8) %>% # 8-hour gap tolerated
  arrange(EDISLogSID, PatientArrivalDateTime, PatientDepartureDateTime, VISIT_START_DATETIME, VISIT_END_DATETIME) %>% 
  distinct(EDISLogSID, .keep_all = T)%>%
  mutate(inpat_days = (VISIT_END_DATETIME - VISIT_START_DATETIME)/ddays(1)) %>% 
  write_parquet('parquet/inpat_current_filt_arrange.parquet')
  

# Testing - old vs. new method:
oldinpat = open_dataset('parquet/inpat_admits_ptf_slim.parquet') 

newinpat = open_dataset('parquet/inpat_current_filt_arrange.parquet') 

old_vs_new_inpat <- oldinpat %>% transmute(EDISLogSID = as.character(EDISLogSID), EDISLogSID, Specialty, PTFCode, MedicalService, inpat_days_old = inpat_days) %>% 
  inner_join(newinpat %>% transmute(PatientICN, PERSON_ID, EDISLogSID, PatientArrivalDateTime, PatientDepartureDateTime, gap_hrs, inpat_days_new = inpat_days, VISIT_START_DATETIME, VISIT_END_DATETIME, CARE_SITE_ID, VISIT_SOURCE_VALUE, x_Source_Table))

old_vs_new_inpat <- old_vs_new_inpat %>% mutate(dif_days = as.numeric(inpat_days_old - inpat_days_new)) %>% head(10000) %>% collect()

# count edislogsid
open_dataset('parquet/inpat_admits_ptf_slim.parquet') %>% select(EDISLogSID) %>% distinct() %>% collect() %>% nrow()
 
open_dataset('parquet/inpat_current_filt_arrange.parquet') %>% select(EDISLogSID) %>% distinct() %>% collect() %>% nrow()



