## Vitals Sandbox
## 0.0 Source Cohort and Vitals Data
## Version 0.0.1. Add low pulse and fix vitals table
## Last updated: October 2025

## Objective: This code extracts demographics, ED visit details, disposition, and vital signs.

# Load libraries
library(DBI)
library(dbplyr)
library(dplyr)
library(arrow)
library(stringr)
library(lubridate)
library(data.table)
library(VINCI)
library(tidyverse)

'%!in%' <- function(x,y)!('%in%'(x,y))

# Set working directory (MODIFY THIS PATH)
setwd('[YOUR_PROJECT_DIRECTORY]')

# Connect to databases (MODIFY THESE CONNECTIONS)
con_vinci <- VINCI_DB(database = '[YOUR_VINCI_DATABASE]')
con_cdw <- VINCI_DB(database = 'CDWWork')

# 1. Patient Crosswalk
# PatientSID ED Visit -> PatientICN of this person from the CohortCrosswalk Table
# PatientICN -> all PatientSIDs associated with this individual
# Look up PatientSIDs in the Inpatient.Inpatient -> Inpatient.InpatientDiagnosis associated the inpatient visit. 

cw <- tbl(con_vinci, in_schema('Src', 'CohortCrosswalk')) %>%
  select(PatientSID, Sta3n, PatientICN, ScrSSN) %>% 
  filter(PatientICN != "0" | PatientSID != "0" | ScrSSN != "0") %>% 
  distinct() %>% 
  collect()

cw_de_dup <- cw %>% 
  select(PatientICN, ScrSSN) %>% 
  distinct() %>% 
  collect()

scrssn_icn = cw_de_dup %>% group_by(ScrSSN) %>% 
  mutate(n_id = n_distinct(PatientICN)) %>% 
  ungroup() %>% arrange(desc(n_id)) %>% filter(n_id>1)

icn_scrssn = cw_de_dup %>% group_by(PatientICN) %>% 
  mutate(n_id = n_distinct(ScrSSN)) %>% 
  ungroup() %>% arrange(desc(n_id)) %>% filter(n_id>1)

bad_icns = rbind(scrssn_icn, icn_scrssn) %>% select(PatientICN) %>% distinct() 

# Remove ICNs in bad_icns
cw <- cw %>%
  transmute(PatientICN, PatientSID, Sta3n, SCRSSN = ScrSSN) %>% 
  filter(PatientICN %!in% bad_icns)

cw_sid <- cw %>% select(PatientICN, PatientSID, Sta3n) 
cw_icn <- cw %>% select(PatientICN) %>% distinct()
cw_scrssn <- cw %>% select(PatientICN, SCRSSN)

# Save crosswalk files
cw %>% select(PatientICN, PatientSID, Sta3n) %>% write_parquet("parquet/cw_sid.parquet")
cw %>% select(PatientICN) %>% distinct() %>% write_parquet("parquet/cw_icn.parquet")
cw %>% select(PatientICN, SCRSSN) %>% distinct() %>% write_parquet("parquet/cw_scrssn.parquet")

# Write to database tables (MODIFY TABLE NAMES AS NEEDED)
DBI::dbWriteTable(con_vinci, SQL("[YOUR_DATABASE].Dflt.cw_sid"), cw_sid)
DBI::dbWriteTable(con_vinci, SQL("[YOUR_DATABASE].Dflt.cw_icn"), cw_icn)
DBI::dbWriteTable(con_vinci, SQL("[YOUR_DATABASE].Dflt.cw_scrssn"), cw_scrssn)

# Load relevant patient identifiers
cw_sid <- tbl(con_vinci, in_schema('Dflt', 'cw_sid'))
cw_icn <- tbl(con_vinci, in_schema('Dflt', 'cw_icn'))
cw_scrssn <- open_dataset("parquet/cw_scrssn.parquet")

edis <- tbl(con_vinci, in_schema('Src', 'EDIS_EDISLog')) %>% 
  select(EDISLogSID, PatientArrivalDateTime, PatientSID, PatientDepartureDateTime)

cw_edislog <- edis %>%
  inner_join(cw_sid, by = "PatientSID")

# 2. Patient Demographics
patients_tbl <- tbl(con_vinci, in_schema('Src', 'SPatient_SPatient')) %>%
  select(PatientSID, Sta3n, Gender, BirthDateTime, DeathDateTime) %>% 
  inner_join(cw_sid, by = "PatientSID") %>%
  mutate(BirthDate = as.Date(BirthDateTime),
         DeathDate = as.Date(DeathDateTime))

# 2.1 Modal Gender per PatientICN
gender_tbl <- patients_tbl %>%
  group_by(PatientICN, Gender) %>%
  summarise(cnt = n(), .groups = "drop") %>% 
  collect() %>% 
  arrange(PatientICN, desc(cnt), desc(Gender)) %>% # Arrange by person, by frequency of gender
  distinct(PatientICN, .keep_all = TRUE)

# 2.2 Modal BirthDate per PatientICN
birth_tbl <- patients_tbl %>%
  group_by(PatientICN, BirthDate) %>%
  summarise(cnt = n(), .groups = "drop") %>%
  collect() %>% 
  arrange(PatientICN, desc(cnt), desc(BirthDate)) %>%
  distinct(PatientICN, .keep_all = TRUE)

# 2.3 Modal DeathDate per PatientICN
death_tbl <- patients_tbl %>%
  group_by(PatientICN, DeathDate) %>%
  summarise(cnt = n(), .groups = "drop") %>%
  collect() %>% 
  arrange(PatientICN, desc(cnt), desc(DeathDate)) %>%
  distinct(PatientICN, .keep_all = TRUE)

# 2.4 Ethnicity
ethnicity_tbl <- tbl(con_vinci, in_schema('Src', 'PatSub_PatientEthnicity')) %>% 
  transmute(PatientSID, 
            Ethnicity = if_else(Ethnicity == "HISPANIC OR LATINO", "HISPANIC", "NON-HISPANIC"),
            CollectionMethod) %>% 
  inner_join(cw_sid, by= "PatientSID") %>% 
  group_by(PatientICN, Ethnicity) %>%
  summarise(cnt = n(), 
            self_identified = sum(CollectionMethod == "SELF IDENTIFICATION", na.rm = T), 
            .groups = "drop") %>%
  collect() %>% 
  arrange(PatientICN, desc(self_identified), desc(cnt), desc(Ethnicity)) %>%
  distinct(PatientICN, .keep_all = TRUE)

# 2.5 Race
race_tbl <- tbl(con_vinci, in_schema('Src', 'PatSub_PatientRace')) %>% 
  transmute(PatientSID, 
            Race = if_else(Race %in% c("*Missing*", "DECLINED TO ANSWER", "UNKNOWN BY PATIENT"), "OTHER", Race),
            Race = if_else(Race == "WHITE NOT OF HISP ORIG", "WHITE", Race),
            Race = if_else(Race %in% c("ASIAN", "NATIVE HAWAIIAN OR OTHER PACIFIC ISLANDER"), "ASIAN", Race),
            CollectionMethod) %>% 
  inner_join(cw_sid, by= "PatientSID") %>% 
  group_by(PatientICN, Race) %>%
  summarise(cnt = n(), 
            self_identified = sum(CollectionMethod == "SELF IDENTIFICATION", na.rm = T), 
            .groups = "drop") %>%
  collect() %>% 
  arrange(PatientICN, desc(self_identified), desc(cnt), desc(Race)) %>%
  distinct(PatientICN, .keep_all = TRUE)

# Supplement gender, birth date, and death date info with what's listed in the MVI
mvi <- tbl(con_vinci, in_schema('Src', 'SVeteran_SMVIPerson')) %>% 
  select(MVIPersonICN, Gender, BirthDateTime, DeathDateTime) %>% 
  inner_join(cw_icn, by = c("MVIPersonICN"="PatientICN")) %>%
  mutate(PatientICN = MVIPersonICN,
         Gender_MVI = Gender,
         BirthDate_MVI = as.Date(BirthDateTime),
         DeathDate_MVI = as.Date(DeathDateTime)) %>% 
  select(PatientICN, Gender_MVI, BirthDate_MVI, DeathDate_MVI) %>% 
  collect()

# Supplement race information with what's listed Vital Status Master (pulled from CMS).
vsm <- tbl(con_cdw, in_schema('VitalStatus', 'Master')) %>% 
  select(SCRSSN, CMS_RACE_Label) %>% 
  collect() %>% 
  inner_join(cw_scrssn %>% collect(), by = "SCRSSN") %>%
  transmute(PatientICN,
            vsm_Race = CMS_RACE_Label,
            vsm_Race = if_else(vsm_Race == "UNKNOWN", "OTHER", vsm_Race),
            vsm_Race = if_else(vsm_Race == "NORTH AMERICAN NATIVE", "AMERICAN INDIAN OR ALASKA NATIVE", vsm_Race),
            vsm_Race = if_else(vsm_Race == "BLACK", "BLACK OR AFRICAN AMERICAN", vsm_Race)) %>% 
  distinct()

# Join together all data sets onto the crosswalks (retains missing rows)
all_pts <- 
  cw_icn %>% 
  collect() %>% 
  left_join(gender_tbl, by = "PatientICN") %>%
  left_join(birth_tbl, by = "PatientICN") %>%
  left_join(death_tbl, by = "PatientICN") %>%
  left_join(race_tbl, by = "PatientICN") %>%
  left_join(ethnicity_tbl, by = "PatientICN") %>%
  left_join(mvi, by = "PatientICN") %>%
  left_join(vsm, by = "PatientICN")

# Coalesce to keep MVI info. If NA, take the modal gender, birth date, and death date.
all_pts <-
  all_pts %>% transmute(
    PatientICN,
    Gender = coalesce(Gender_MVI, Gender),
    BirthDate = coalesce(BirthDate_MVI, BirthDate),
    DeathDate = coalesce(DeathDate_MVI, DeathDate),
    Race = coalesce(Race, vsm_Race),
    Ethnicity,
    RaceEth = if_else(Ethnicity == "HISPANIC", Ethnicity, Race),
    RaceEth = if_else(is.na(RaceEth), "OTHER", RaceEth),
  ) %>% write_parquet("parquet/allpts.parquet")

all_pts <- open_dataset("parquet/allpts.parquet")

# 3. Disposition Tracking
tracking <- tbl(con_cdw, in_schema('Dim', 'EDISTrackingCode')) %>%
  filter(SectionDisplayName != 'Patient Name Entered in Error') %>%
  select(EDISTrackingCodeSID, Sta3n, SectionDisplayName) %>%
  collect()

# 4. ED Visits
# Take all ED visits in the EDISLog that are in our cohort.
# With arrival date after 1-1-2011 and before 1-1-2025

ed_visits_raw <- tbl(con_vinci, in_schema('Src', 'EDIS_EDISLog')) %>% 
  select(EDISLogSID, PatientArrivalDateTime, PatientSID, Sta3n, InstitutionSID, PatientDepartureDateTime,
         PatientVisitReason, AssignedProviderSID, EDISTrackingAreaSID, DispositionEDISTrackingCodeSID,
         AcuityEDISTrackingCodeSID, EDISRoomBedSID) %>%
  filter(PatientArrivalDateTime >= as.POSIXct('2011-01-01'),
         PatientArrivalDateTime < as.POSIXct('2025-01-01')) %>% 
  inner_join(cw_sid %>% select(PatientICN, PatientSID), by= "PatientSID") %>% 
  collect() %>% 
  write_parquet("parquet/ed_visits_raw.parquet")

ed_visits_raw <- open_dataset("parquet/ed_visits_raw.parquet")

# Join patient information and tracking codes
# Calculate age at admission
ed_visits_vitals <- ed_visits_raw %>% 
  left_join(all_pts, by = "PatientICN") %>%
  collect() %>% 
  left_join(tracking, by = c("DispositionEDISTrackingCodeSID" = "EDISTrackingCodeSID", "Sta3n")) %>%
  rename(Disposition = SectionDisplayName) %>%
  left_join(tracking, by = c("AcuityEDISTrackingCodeSID" = "EDISTrackingCodeSID", "Sta3n")) %>%
  rename(Acuity = SectionDisplayName) %>%
  mutate(
    Age = as.numeric(difftime(as.Date(PatientArrivalDateTime), BirthDate, units = "days")) / 365.25) %>% 
  write_parquet("parquet/ed_visits_vitals.parquet")

# 5. Vitals
# Vitals data for first 4 hours of all ED visits aggregated in SQL.
# NOTE: See separate SQL script for vitals extraction

# Load vitals table (assumes it's been created separately)
vital_tbl <- tbl(con_vinci, in_schema('Dflt', 'Vitals')) %>% 
  arrange(EDISLogSID, VitalType, VitalSignTakenDateTime) %>%
  distinct(EDISLogSID, VitalType, .keep_all = TRUE) %>%
  collect() 

vital_tbl_summary <- vital_tbl %>%
  pivot_wider(id_cols = EDISLogSID, names_from = VitalType, values_from = VitalResultNumeric)
  
ed_visits_vitals <- open_dataset("parquet/ed_visits_vitals.parquet") %>% 
  inner_join(vital_tbl_summary, by = "EDISLogSID")

# 6. Add flag variable for admission

# Regex patterns for identifying admission types
regex_admit <- paste0(
  c('adm', 'amit', 'telemetry', 'tele ', 'tele$', 'icu', 
    'pcu', 'progressive', 'mod$', 'neuro', 'coronary',
    'cath','step', 'surg', 'inpat', 'chest pain unit',
    '^[0-9]', '^[a-z][0-9]', 'card', 'direct ', 'directly',
    'ward', 'to or$', 'operat', 'hospital bed', 'patient bed',
    'bed ready', 'spinal', '^or$', 'pacu', 'mental health annex', 'psych ed'),
  collapse = '|')

# Indicates likely non-acute care and/or discharge
regex_non_acute <- paste0(
  c('clinic', 'nurse', 'triage', 'pharma', 'primary', 'pcp', 'refer', 'urgent', 'tcu',
    'ciu', 'clc', 'cpc', 'hospice', 'outpat', 'dom', 'rehab', 'virt', 'nh', 'nursing',
    'snf', 'home', 'warrior', 'non acute', 'pct', 'pavilion'),
  collapse = '|')

# Indicates held observation
regex_obs <- paste0(
  c('obs', 'dou$', 'cdu', 'clinical decision unit', 'eou', 'obers', '23hr', 'hold', 'board'),
  collapse = '|')

regex_ed_obs <- paste0(
  c('^ed obs', ' ed obs', ' er obs', 'hold', 'board'),
  collapse = '|')

# Patient left without being discharged by attending
regex_left <- paste0(
  c('left', 'ama', 'against', 'elope', 'withdraw', 'absent', 'unknown', 'awaiting', 'cancel'),
  collapse = '|')

regex_transfer <- paste0(
  c('transfer', 'to er md'),
  collapse = '|')

# Load ED datasets
ed_visits_vitals <- ed_visits_vitals %>% collect()

# Manipulate disposition variable to create admit and died flags
ed_visits_vitals<- ed_visits_vitals %>%
  mutate(disp_name = trimws(str_replace_all(str_replace_all(tolower(Disposition), '[.]', ''), '[^a-z0-9]', ' ')),
         admit_raw = as.numeric(str_detect(disp_name, regex_admit)),
         ed_obs = as.numeric(str_detect(disp_name, regex_ed_obs)),
         obs = as.numeric(str_detect(disp_name, regex_obs)),
         left = as.numeric(str_detect(disp_name, regex_left)),
         error = as.numeric(str_detect(disp_name, 'error')),
         died = as.numeric(str_detect(disp_name, 'decease')),
         non_acute = as.numeric(str_detect(disp_name, regex_non_acute)),
         transfer = as.numeric(str_detect(disp_name, regex_transfer) & non_acute!=1 & admit_raw!= 1),
         transfer = ifelse(str_detect(disp_name, '911 transfer'), 1, transfer),
         unclear = as.numeric((admit_raw != 1 & str_detect(disp_name, 'ud triage|wait')) |
                                disp_name == '' | is.na(disp_name)),
         admit = ifelse(admit_raw == 1 | transfer == 1 | obs == 1, 1, 0),
         admit = ifelse(non_acute == 1, 0, admit))

write_parquet(ed_visits_vitals, 'parquet/ed_visits_vitals.parquet')
