## Vitals Sandbox
## 0.1 Provider Information
## Version 0.1.3: Switched to pull provider information for all ED visits in our cohort.
## Version 0.1.4: Removed the effective date clause for providertype and classification.
## Version 3.1.1: Cleaned after Dan's quality analysis

## Nick Cardamone
## Date: 5/1/2025
## Last updated: 2/17/2026

## Objective: Identify physician and non-physician providers.

# --- Load Libraries ---
suppressPackageStartupMessages({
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
})

# Set working directory
#setwd("P://ORD_Schwartz_202412057D//nick//R//Vitals-Sandbox//")

con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D', server = "vhacdwrb02")
con_cdw <- VINCI_DB(database = 'CDWWork')

# use to classify providers as physicians or not
regex_phys <- paste0(
  c('phsy', 'ph[iy][sc]', 'resident', 'zz', 'contractor', 'research',
    'chief', 'att', 'fellow', 'md', 'doctor', 'locum', 'provider',
    'no long', 'od', '[a-z]ist$', '[a-z]ist ', 'consult', 'acos',
    'clinician', 'fee'
  ),
  collapse = '|')

# non-physicians we will include
regex_non_phys <- paste0(
  c('n ass[it]', 'np', 'pa c', 'nurse practitioner', 
    'nurse practiioner', 'nurse practicioner', 'nurse practioner '
  ),
  collapse = '|')

# remove these from physician set
regex_phys_rm <- paste0(
  c('n ass[it]', 'psych',
    'pharm', 'nurs', 'np', 'pa c'
  ),
  collapse = '|')

# remove these from non-physician set
regex_non_phys_rm <- paste0(
  c('psych', 'pharm', 'research',
   'att', 'fellow', 'md', 'doctor', 
    'no long', 'od', '[a-z]ist$',  'consult'
  ),
  collapse = '|')

# Function that helps identify which table certain variables reside in:
# find_tables_with("PositionTitle")

# Extract visit + provider + time data:
ed_prov <- open_dataset("parquet/ed_visits_raw.parquet") %>% 
select(EDISLogSID, AssignedProviderSID, PatientArrivalDateTime) %>% 
  collect()

# Extract list of provider IDs seen in ED visit cohort;
edprov_id <- ed_prov %>%
  select(AssignedProviderSID) %>% 
  distinct() %>% 
  pull(AssignedProviderSID)

# The Staff.Staff table contains full list of VA providers (key: StaffSID) 
staff <- tbl(con_cdw, in_schema('Staff ', 'Staff')) %>%
  filter(StaffSID %in% edprov_id) %>% #keep only staff seen in our data set
  group_by(Sta3n, StaffSID, ProviderClass, Degree) %>%
  mutate(n_title = n()) %>% # number of titles
  arrange(desc(n_title)) %>% 
  ungroup() %>%
  collect() %>% 
  mutate(title = str_to_lower(PositionTitle), # lowercase
         title = str_replace_all(title, '[.,()/-]', ' '), #remove "." "()" "," "/" and "-"
         title = str_squish(title), #remove all whitespace 
         physician = as.numeric(str_detect(title, regex_phys) & # 1 if any n-gram in regex_phys are present, 0 if any n-grams in regex_phys_rm are present.
                                  str_detect(title, regex_phys_rm, negate = T)), 
         nonphysician = as.numeric(str_detect(title, regex_non_phys) & # 1 if any n-gram in regex_non_phys are present, 0 if any n-grams in regex_phys are present.
                                  str_detect(title, regex_non_phys_rm, negate = T)),
         resident = as.numeric(str_detect(title, 'resident')), # 1 if "resident" is present
         degree_temp = str_to_lower(Degree),  
         degree_temp = str_replace_all(degree_temp, '[.,()/-]', ''),
         degree_temp = str_squish(degree_temp),
         degree_temp = ifelse(is.na(degree_temp), '', degree_temp), # change NA to blank
         md = as.numeric(str_detect(degree_temp, 'md')), # 1 if "md" is present
         do = as.numeric(str_detect(degree_temp, 'do')), # etc.
         np = as.numeric(str_detect(degree_temp, 'np')),
         rn = as.numeric(str_detect(degree_temp, 'rn')),
         pa = as.numeric(str_detect(degree_temp, 'pa')),
         pa = if_else(pa == 1, 1, as.numeric(str_detect(title, 'physicians assistant'))), # if pa == 1, then its 1, but if pa == 0 then do 1 if "physicians assistant is present").
         other = as.numeric(md+do+np+rn+pa == 0), # if there's a title not in any of the above (or if blank), then other = 1.
         physician = ifelse(md+do > 0 & str_detect(title, regex_phys_rm, negate = T), 1, physician), # if title is md or do and none of the n-grams in regex_phys_rm are detected, then physician = 1.
         physician = ifelse(np+rn+pa > 0, 0, physician), # if title includes any of np, rn, pa then 0.
         nonphysician = ifelse(np+pa > 0 & str_detect(title, regex_non_phys_rm, negate = T), 1, nonphysician), # if title is np, rn, or pa and none of the n-grams in regex_non_phys_rm are detected, then nonphysician = 0.
         nonphysician = ifelse(md+do+rn > 0, 0, nonphysician), # remove registered nurse, md, and do from non-physicians.
         physician = ifelse(title == '', 0, physician),
         nonphysician = ifelse(title == '', 0, nonphysician),
         nonphysician = ifelse(title == 'doctor of nursing practice' & np == 1, 1, nonphysician))

# The StaffSub.ProviderTypeAssignment table contains the dates that providers person class assignments become active and inactive.
staffsub <- tbl(con_cdw, in_schema('StaffSub', 'ProviderTypeAssignment')) %>%
  filter(StaffSID %in% edprov_id) %>% #keep only staff seen in our data set
  select(StaffSID, EffectiveDateTime, ProviderTypeSID) %>% 
  collect()

# Ready Provider Type Dim View
prov_type <- tbl(con_cdw, in_schema('Dim', 'ProviderType')) %>% 
  select(ProviderTypeSID, ProviderType, Classification) %>% 
  collect()

# Create indicators for provider type, effective the date of the ED visit.
ed_prov_type <- ed_prov %>% 
  left_join(staffsub, by = c("AssignedProviderSID" = "StaffSID")) %>% 
  left_join(prov_type, by = "ProviderTypeSID") #%>%
 # filter(PatientArrivalDateTime >= EffectiveDateTime) 

ed_prov_type <- ed_prov_type %>% select(AssignedProviderSID, ProviderType, Classification) %>% 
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


# Join the staff (degrees, titles, etc.) data set to the staff type dataset.
# Save visit-specific provider data to parquet.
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

# Confirm that data are clean:
janitor::tabyl(ed_prov_info$allo_osto_physician)
janitor::tabyl(ed_prov_info$family_med)
janitor::tabyl(ed_prov_info$md)


# Investigate multiple titles:

# The Staff.Staff table contains full list of VA providers (key: StaffSID) 
staff_chk <- tbl(con_cdw, in_schema('Staff ', 'Staff')) %>%
  select(StaffSID, PositionTitle) %>% distinct() %>%
  filter(StaffSID %in% edprov_id) %>% #keep only staff seen in our data set
  group_by(StaffSID) %>%
  mutate(n_title = n()) %>% # number of titles
  arrange(desc(n_title)) %>% 
  ungroup() %>%
  collect()








