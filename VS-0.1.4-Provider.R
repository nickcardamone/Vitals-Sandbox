## Vitals Sandbox
## 0.1 Provider Information
## Version 0.1.4: Removed the effective date clause for provider type and classification.
## Last updated: October 2025

## Objective: Identify physician and non-physician providers.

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

# Set working directory (MODIFY THIS PATH)
# setwd("[YOUR_PROJECT_DIRECTORY]")

# Connect to databases (MODIFY THESE CONNECTIONS)
con_vinci <- VINCI_DB(database = '[YOUR_VINCI_DATABASE]')
con_cdw <- VINCI_DB(database = 'CDWWork')

# Regex patterns to classify providers as physicians or not
regex_phys <- paste0(
  c('phsy', 'ph[iy][sc]', 'resident', 'zz', 'contractor', 'research',
    'chief', 'att', 'fellow', 'md', 'doctor', 'locum', 'provider',
    'no long', 'od', '[a-z]ist$', '[a-z]ist ', 'consult', 'acos',
    'clinician', 'fee'
  ),
  collapse = '|')

# Non-physicians we will include
regex_non_phys <- paste0(
  c('n ass[it]', 'np', 'pa c', 'nurse practitioner', 
    'nurse practiioner', 'nurse practicioner', 'nurse practioner '
  ),
  collapse = '|')

# Remove these from physician set
regex_phys_rm <- paste0(
  c('n ass[it]', 'psych',
    'pharm', 'nurs', 'np', 'pa c'
  ),
  collapse = '|')

# Remove these from non-physician set
regex_non_phys_rm <- paste0(
  c('psych', 'pharm', 'research',
   'att', 'fellow', 'md', 'doctor', 
    'no long', 'od', '[a-z]ist$',  'consult'
  ),
  collapse = '|')

# Extract visit + provider + time data:
ed_prov <- open_dataset("parquet/ed_visits_raw.parquet") %>%
  select(EDISLogSID, AssignedProviderSID, PatientArrivalDateTime) %>% 
  collect()

# Extract list of provider IDs seen in ED visit cohort
edprov_id <- ed_prov %>% 
  select(AssignedProviderSID) %>% 
  distinct() %>% 
  pull(AssignedProviderSID)

# The Staff.Staff table contains full list of VA providers (key: StaffSID) 
staff <- tbl(con_cdw, in_schema('Staff ', 'Staff')) %>%
  filter(StaffSID %in% edprov_id) %>%
  group_by(Sta3n, StaffSID, ProviderClass, PositionTitle, Degree) %>%
  mutate(n_title = n()) %>%
  arrange(desc(n_title)) %>% 
  ungroup() %>%
  collect() %>% 
  mutate(title = str_to_lower(PositionTitle),
         title = str_replace_all(title, '[.,()/-]', ' '),
         title = str_squish(title),
         physician = as.numeric(str_detect(title, regex_phys) & 
                                  str_detect(title, regex_phys_rm, negate = T)), 
         nonphysician = as.numeric(str_detect(title, regex_non_phys) & 
                                  str_detect(title, regex_non_phys_rm, negate = T)),
         resident = as.numeric(str_detect(title, 'resident')),
         degree_temp = str_to_lower(Degree),  
         degree_temp = str_replace_all(degree_temp, '[.,()/-]', ''),
         degree_temp = str_squish(degree_temp),
         degree_temp = ifelse(is.na(degree_temp), '', degree_temp),
         md = as.numeric(str_detect(degree_temp, 'md')),
         do = as.numeric(str_detect(degree_temp, 'do')),
         np = as.numeric(str_detect(degree_temp, 'np')),
         rn = as.numeric(str_detect(degree_temp, 'rn')),
         pa = as.numeric(str_detect(degree_temp, 'pa')),
         pa = if_else(pa == 1, 1, as.numeric(str_detect(title, 'physicians assistant'))),
         other = as.numeric(md+do+np+rn+pa == 0),
         physician = ifelse(md+do > 0 & str_detect(title, regex_phys_rm, negate = T), 1, physician),
         physician = ifelse(np+rn+pa > 0, 0, physician),
         nonphysician = ifelse(np+pa > 0 & str_detect(title, regex_non_phys_rm, negate = T), 1, nonphysician),
         nonphysician = ifelse(md+do+rn > 0, 0, nonphysician),
         physician = ifelse(title == '', 0, physician),
         nonphysician = ifelse(title == '', 0, nonphysician),
         nonphysician = ifelse(title == 'doctor of nursing practice' & np == 1, 1, nonphysician))

# The StaffSub.ProviderTypeAssignment table contains provider class assignments
staffsub <- tbl(con_cdw, in_schema('StaffSub', 'ProviderTypeAssignment')) %>%
  filter(StaffSID %in% edprov_id) %>%
  select(StaffSID, EffectiveDateTime, ProviderTypeSID) %>% 
  collect()

# Load Provider Type dimension
prov_type <- tbl(con_cdw, in_schema('Dim', 'ProviderType')) %>% 
  select(ProviderTypeSID, ProviderType, Classification) %>% 
  collect()

# Create indicators for provider type
ed_prov_type <- ed_prov %>% 
  left_join(staffsub, by = c("AssignedProviderSID" = "StaffSID")) %>% 
  left_join(prov_type, by = "ProviderTypeSID")

ed_prov_type <- ed_prov_type %>% 
  select(AssignedProviderSID, ProviderType, Classification) %>% 
  filter(AssignedProviderSID != -1) %>% 
  distinct() %>% 
  group_by(AssignedProviderSID) %>% 
  dplyr::summarise(allo_osto_physician = max(ifelse(ProviderType == 'Allopathic & Osteopathic Physicians', 1L, 0L), na.rm = T),
            internal_med = max(if_else(Classification == 'Internal Medicine', 1L, 0L), na.rm = T),
            hospitalist = max(if_else(Classification == 'Hospitalist', 1L, 0L), na.rm = T),
            emergency_med = max(if_else(Classification == 'Emergency Medicine', 1L, 0L), na.rm = T),
            family_med = max(if_else(Classification == 'Family Medicine', 1L, 0L), na.rm = T),
            gen_practice = max(if_else(Classification == 'General Practice', 1L, 0L), na.rm = T),
            classification = max(if_else(Classification %in% c('Internal Medicine', 
                                          'Emergency Medicine', 
                                          'Hospitalist', 
                                          'Family Medicine', 
                                          'General Practice'), 1L, 0L), na.rm = T))

# Join provider information and save
ed_prov_info <- ed_prov %>% 
  left_join(ed_prov_type, "AssignedProviderSID") %>% 
  left_join(staff, c("AssignedProviderSID" = "StaffSID")) %>% 
  select(EDISLogSID, 
         allo_osto_physician, 
         emergency_med, 
         internal_med,
         hospitalist,
         family_med,
         gen_practice,
         classification,
         n_title, 
         physician, 
         nonphysician, 
         resident, 
         degree_temp, md, do, np, rn, pa, other)

ed_prov_info[ed_prov_info == -Inf | is.na(ed_prov_info)] <- 0 

ed_prov_info %>% 
  write_parquet('parquet/ed_prov_info.parquet')

# Validation checks:
janitor::tabyl(ed_prov_info$allo_osto_physician)
janitor::tabyl(ed_prov_info$family_med)
janitor::tabyl(ed_prov_info$md)
