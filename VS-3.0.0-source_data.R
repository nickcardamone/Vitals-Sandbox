## Vitals Sandbox
## 0.0 Source Cohort and Vitals Data
## Version 0.0.1. Add low pulse and fix vitals table
## Nick Cardamone
## Date: 5/15/2025
## Last updated: 7/18/2025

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

setwd('P:\\ORD_Schwartz_202412057D\\nick\\Vitals Sandbox\\R\\Vitals-Sandbox')

# Connect to databases (adjust as needed)
con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
con_cdw <- VINCI_DB(database = 'CDWWork')

#table_names <- tibble(name = dbListTables(con_vinci))

# 1. Patient Crosswalk
# PatientSID ED Visit -> PatientICN of this person from the CohortCrosswalk Table
# PatientICN -> all PatientSIDs assocaited with this individual
# Look up PatientSIDs in the Inpatient.Inpatient -> Inpatient.InpatientDiagnosis assocaited the inpatient visit. 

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

cw %>% select(PatientICN, PatientSID, Sta3n) %>% write_parquet("parquet/cw_sid.parquet")
cw %>% select(PatientICN) %>% distinct() %>% write_parquet("parquet/cw_icn.parquet")
cw %>% select(PatientICN, SCRSSN) %>% distinct() %>% write_parquet("parquet/cw_scrssn.parquet")


DBI::dbWriteTable(con_vinci, SQL("ORD_Schwartz_202412057D.Dflt.cw_sid"), cw_sid)
DBI::dbWriteTable(con_vinci, SQL("ORD_Schwartz_202412057D.Dflt.cw_icn"), cw_icn)
DBI::dbWriteTable(con_vinci, SQL("ORD_Schwartz_202412057D.Dflt.cw_scrssn"), cw_scrssn)


# load relevant patientsids, patienticns, and scrssn
cw_sid <- tbl(con_vinci, in_schema('Dflt', 'cw_sid'))
cw_icn <- tbl(con_vinci, in_schema('Dflt', 'cw_icn'))
#cw_scrssn <- tbl(con_vinci, in_schema('Dflt', 'cw_scrssn'))

# load relevant patientsids, patienticns, and scrssn
#cw_sid <- open_dataset("parquet/cw_sid.parquet") %>% collect()
#cw_icn <- open_dataset("parquet/cw_icn.parquet")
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
  arrange(PatientICN, desc(cnt), desc(Gender)) %>% #Arrange by person, by frequency of gender - if ties in freq, take M before F.
  distinct(PatientICN, .keep_all = TRUE)

# 2.2 Modal BirthDate per PatientICN
birth_tbl <- patients_tbl %>%
  group_by(PatientICN, BirthDate) %>%
  summarise(cnt = n(), .groups = "drop") %>%
  collect() %>% 
  arrange(PatientICN, desc(cnt), desc(BirthDate)) %>% #Arrange by person, by frequency of date - if ties in freq, take later birth date.
  distinct(PatientICN, .keep_all = TRUE)

# 2.3 Modal DeathDate per PatientICN
death_tbl <- patients %>%
  group_by(PatientICN, DeathDate) %>%
  summarise(cnt = n(), .groups = "drop") %>% # Take count of unique DeathDates per PatientICN. Remove grouping variables after summarization is complete. 
  collect() %>% 
  arrange(PatientICN, desc(cnt), desc(DeathDate)) %>% #Arrange by person, by frequency of date - if ties in freq, take later death date.
  distinct(PatientICN, .keep_all = TRUE) # Take distinct PatientICNs and keep all variables.

# 2.4 Ethnicity
ethnicity_tbl <- tbl(con_vinci, in_schema('Src', 'PatSub_PatientEthnicity')) %>% 
  transmute(PatientSID, 
            Ethnicity = if_else(Ethnicity == "HISPANIC OR LATINO", "HISPANIC", "NON-HISPANIC"),
            CollectionMethod) %>% 
  inner_join(cw_sid, by= "PatientSID") %>% 
  group_by(PatientICN, Ethnicity) %>%
  summarise(cnt = n(), 
            self_identified = sum(CollectionMethod == "SELF IDENTIFICATION", na.rm = T), 
            .groups = "drop") %>% # Take count of unique DeathDates per PatientICN. Remove grouping variables after summarization is complete. 
  collect() %>% 
  arrange(PatientICN, desc(self_identified), desc(cnt), desc(Ethnicity)) %>% 
  #Arrange by person, take highest count of self-identified ethnicity. If ties, take highest count of any ethnicity, if ties, take hispanic.
  distinct(PatientICN, .keep_all = TRUE) # Take distinct PatientICNs and keep all variables.

# 2.4 Race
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
            .groups = "drop") %>% # Take count of unique DeathDates per PatientICN. Remove grouping variables after summarization is complete. 
  collect() %>% 
  arrange(PatientICN, desc(self_identified), desc(cnt), desc(Race)) %>% 
  #Arrange by person, take highest count of self-identified race If ties, take highest count of any race, if ties, take White
  distinct(PatientICN, .keep_all = TRUE) # Take distinct PatientICNs and keep all variables.

# Supplement gender, birth date, and death date info with what's listed in the MVI
mvi <- tbl(con_vinci, in_schema('Src', 'SVeteran_SMVIPerson')) %>% 
  select(MVIPersonICN, Gender, BirthDateTime, DeathDateTime) %>% 
  inner_join(cw_icn, by = c("MVIPersonICN"="PatientICN")) %>% # Keeps records from the MVI that match PatientICNs in our cohort.
  mutate(PatientICN = MVIPersonICN,
         Gender_MVI = Gender, #rename variables to have source
         BirthDate_MVI = as.Date(BirthDateTime),
         DeathDate_MVI = as.Date(DeathDateTime)) %>% 
  select(PatientICN, Gender_MVI, BirthDate_MVI, DeathDate_MVI) %>% 
  collect()

# Supplement race information with what's listed Vital Status Master (pulled from CMS).
vsm <- tbl(con_cdw, in_schema('VitalStatus', 'Master')) %>% 
  select(SCRSSN, CMS_RACE_Label) %>% 
  collect() %>% 
  inner_join(cw_scrssn %>% collect(), by = "SCRSSN") %>% # Keeps records from the MVI that match PatientICNs in our cohort.
  transmute(PatientICN,
            vsm_Race = CMS_RACE_Label,
            vsm_Race = if_else(vsm_Race == "UNKNOWN", "OTHER", vsm_Race),
            vsm_Race = if_else(vsm_Race == "NORTH AMERICAN NATIVE", "AMERICAN INDIAN OR ALASKA NATIVE", vsm_Race),
            vsm_Race = if_else(vsm_Race == "BLACK", "BLACK OR AFRICAN AMERICAN", vsm_Race)) %>% 
  distinct() # there are multiple SCRSSN per PatientICN so take distinct rows.

# Join together all data sets onto the crosswalks (retains missing rows)
all_pts <- 
  cw_icn %>% 
  collect() %>% 
  left_join(gender_tbl, by = "PatientICN") %>% # Join gender table
  left_join(birth_tbl, by = "PatientICN") %>% # Join birth date table
  left_join(death_tbl, by = "PatientICN") %>%  # Join death table
  left_join(race_tbl, by = "PatientICN") %>% # Join race table
  left_join(ethnicity_tbl, by = "PatientICN") %>%  # Join ethnicity table
  left_join(mvi, by = "PatientICN") %>% # Join MVI Person table
  left_join(vsm, by = "PatientICN") #

# Coalesce to keep MVI info. If NA, take the modal gender, birth date, and death date.
# Coalesce to keep modal race info. If NA, take the VMS listed race.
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

all_pts <- open_dataset("parquet/allpts.parquet") %>% 
  filter(PatientICN != 1021757924) # Remove weird ICN where Gender was recorded as "2"


# Checking factor levels of each varaible
  # chk_gender = table(all_pts$Gender) %>% as.data.frame()
  # chk_BirthDate = table(all_pts$BirthDate) %>% as.data.frame()
  # chk_DeathDate = table(all_pts$DeathDate) %>% as.data.frame()

# 3. Disposition Tracking
tracking <- tbl(con_cdw, in_schema('Dim', 'EDISTrackingCode')) %>%
  filter(SectionDisplayName != 'Patient Name Entered in Error') %>% # Remove erroneous disposition names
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

# See Pull Vitals.sql and Pull Vitals (SQL Code).R

# No NAs
vital_tbl <- tbl(con_vinci, in_schema('Dflt', 'Vitals')) %>% 
  arrange(EDISLogSID, VitalType, VitalSignTakenDateTime) %>%
  distinct(EDISLogSID, VitalType, .keep_all = TRUE) %>%  # Take distinct rows of each VitalType per EDISLogSID and keep all variables.
  collect() 

vital_tbl_summary <- vital_tbl %>%
  pivot_wider(id_cols = EDISLogSID, names_from = VitalType, values_from = VitalResultNumeric)
  
ed_visits_vitals <- open_dataset("parquet/ed_visits_vitals.parquet") %>% 
  inner_join(vital_tbl_summary, by = "EDISLogSID")

# 8. Add flag variable for admission

# first, broadly identify potential admits "admit_raw"
regex_admit <- paste0(
  c('adm', 'amit', 'telemetry', 'tele ', 'tele$', 'icu', 
    'pcu', 'progressive', 'mod$', 'neuro', 'coronary',
    'cath','step', 'surg', 'inpat', 'chest pain unit',
    '^[0-9]', '^[a-z][0-9]', 'card', 'direct ', 'directly',
    'ward', 'to or$', 'operat', 'hospital bed', 'patient bed',
    'bed ready', 'spinal', '^or$', 'pacu', 'mental health annex', 'psych ed'),
  collapse = '|')

# indicates likely non-acute care and/or discharge, regardless of "admit_raw" classification
regex_non_acute <- paste0(
  c('clinic', 'nurse', 'triage', 'pharma', 'primary', 'pcp', 'refer', 'urgent', 'tcu',
    'ciu', 'clc', 'cpc', 'hospice', 'outpat', 'dom', 'rehab', 'virt', 'nh', 'nursing',
    'snf', 'home', 'warrior', 'non acute', 'pct', 'pavilion'),
  collapse = '|')

# indicates held observation, regardless of "admit_raw" classification
regex_obs <- paste0(
  c('obs', 'dou$', 'cdu', 'clinical decision unit', 'eou', 'obers', '23hr', 'hold', 'board'),
  collapse = '|')

regex_ed_obs <- paste0(
  c('^ed obs', ' ed obs', ' er obs', 'hold', 'board'),
  collapse = '|')

# will want to filter these out -- they left without being discharged by attending
regex_left <- paste0(
  c('left', 'ama', 'against', 'elope', 'withdraw', 'absent', 'unknown', 'awaiting', 'cancel'),
  collapse = '|')

regex_transfer <- paste0(
  c('transfer', 'to er md'),
  collapse = '|')

# Load ED datasets
ed_visits_vitals <- ed_visits_vitals %>% collect()

# Manipulate disposition variable to create admit and died.
ed_visits_vitals<- ed_visits_vitals %>%
  mutate(disp_name = trimws(str_replace_all(str_replace_all(tolower(Disposition), '[.]', ''), '[^a-z0-9]', ' ')), # lowercase, remove ".", then remove all that start with a-z0-9 (e.g. a2, b3, etc.), trim white space.
         admit_raw = as.numeric(str_detect(disp_name, regex_admit)), # 1 if any of the n-grams in regex_admit are detected.
         ed_obs = as.numeric(str_detect(disp_name, regex_ed_obs)), # 1 if any of the n-grams in regex_ed_obs are detected.
         obs = as.numeric(str_detect(disp_name, regex_obs)), # 1 if any of the n-grams in regex_obs are detected.
         left = as.numeric(str_detect(disp_name, regex_left)), # 1 if any of the n-grams in regex_left are detected.
         error = as.numeric(str_detect(disp_name, 'error')), # 1 if any of the n-grams in error are detected.
         died = as.numeric(str_detect(disp_name, 'decease')), # 1 if any of the n-grams in decease are detected.
         non_acute = as.numeric(str_detect(disp_name, regex_non_acute)), # 1 if any of the n-grams in regex_non_acute are detected.
         transfer = as.numeric(str_detect(disp_name, regex_transfer) & non_acute!=1 & admit_raw!= 1), # 1 if any of the n-grams in regex_transfer are detected, and none of the ngrams in non_acute and admit are detected.
         transfer = ifelse(str_detect(disp_name, '911 transfer'), 1, transfer),  #exception to rule
         unclear = as.numeric((admit_raw != 1 & str_detect(disp_name, 'ud triage|wait')) |
                                disp_name == '' | is.na(disp_name)),  # missing disposition
         admit = ifelse(admit_raw == 1 | transfer == 1 | obs == 1, 1, 0), # admit if admit, transfer, or observation.
         admit = ifelse(non_acute == 1, 0, admit)) # if non-acute, then change admit to 0, otherwise keep admit the same.

write_parquet(ed_visits_vitals, 'parquet/ed_visits_vitals.parquet')

#ed_visits <- open_dataset("parquet/ed_visits_vitals.parquet.parquet") %>% collect()










