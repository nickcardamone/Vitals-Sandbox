## Vitals Sandbox
## 0.3 Comorbidity
### 0.3.1: This version imports large SQL table of previous 2-years of DX from OMOP tables, compresses them and saves it to the R project directory.
###         ... This version also uses a new package for generating Elixhauser scores, multimorbidity, which can read and process ICD9/10 codes simultaneously.
## Nick Cardamone
## Date: 5/1/2025
## Last updated: 6/6/2025


## Objective: Extract variables for comorobidities

library(VINCI) # helper for accessing VINCI servers / databases
library(DBI) # Working with data in databases
library(dbplyr) # Working with data in databases
library(dplyr) # manipulate data
library(data.table) # working with big data
library(stringr) # string var manipulation
library(arrow) # parquet files 
library(tidyverse) # helper functions
library(lubridate) # date/time variables
library(janitor) # data cleaning
library(readxl) # read excel files
library(openxlsx) # read excel files
library(comorbidity) #
library(progressr)
library(future.apply)

# Connect to databases (adjust as needed)
con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
con_cdw <- VINCI_DB(database = 'CDWWork')

# Set working directory
setwd("P://ORD_Schwartz_202412057D//nick//R//Vitals-Sandbox//")

# Load ICD9 data
chk_dx9 <- tbl(con_vinci, in_schema('Dflt', 'Dx9')) %>% collect() # 495,816,522 rows

# Load ICD10 data
chk_dx10 <- tbl(con_vinci, in_schema('Dflt', 'Dx10')) %>% collect() # 945,271,207 rows

elixhauser_dx9 = comorbidity(x=chk_dx9, id = "EDISLogSID", code = "ICD9Code", map = "elixhauser_icd9_quan", tidy.codes = FALSE, assign0 = FALSE)
elixhauser_dx10 = comorbidity(x=chk_dx10, id = "EDISLogSID", code = "ICD10Code", map = "elixhauser_icd10_quan", tidy.codes = FALSE, assign0 = FALSE)

rm(chk_dx9)
rm(chk_dx10)
gc()

# Bind ICD9 Elixhauser and ICD10 Elixhauser together.
dx <- rbind(elixhauser_dx9, elixhauser_dx10) 

# Take distinct comorbidities.
dx <- dx %>% distinct()

setDT(dx)

# If a EDISLogSID has entries for ICD9 and ICD10 - take max of comorbidity (e.g. if ICD9 chf = 1 and ICD10 chf = 0, then we keep chf=1)
dx <- dx[, lapply( .SD, max, na.rm = T),
         by = EDISLogSID, .SDcols = chf:depre]

# Sum all comorbidities to comorb_sum.
dx <- dx[, `:=`(comorb_sum = rowSums(.SD, na.rm =T)), .SDcol = chf:depre] 

# Keep only visit and comorb_sum
dx %>% select(EDISLogSID, comorb_sum) %>% summary()

write_parquet(dx, 'parquet/dx2.parquet')
dx <- open_dataset('parquet/dx2.parquet') %>% filter(is.na())

analysis_cmb<- open_dataset("parquet/analysis_dataset_filtered.parquet") %>% head(10000) %>%
  collect()

analysis_cmb_5 <- analysis_cmb %>% tail(5)
analysis_cmb_5_with <- analysis_cmb %>% head(5)

analysis_cmb_5_dx <- rbind(analysis_cmb_5, analysis_cmb_5_with)


# Create crosswalk to add PatientICN:
cw_sid10 <- tbl(con_vinci, in_schema('Dflt', 'cw_sid')) %>%
  inner_join(analysis_cmb_5_dx, by = "PatientSID", copy = T) %>% collect()

icns10 = cw_sid10 %>% select(PatientICN) %>% distinct()

cw_icn10 <- tbl(con_vinci, in_schema('Dflt', 'cw_sid')) %>%
  inner_join(icns10, by = "PatientICN", copy = T) %>%
  collect()

chk_dx95 <- tbl(con_vinci, in_schema('Dflt', 'Dx9')) %>% filter(EDISLogSID %in% c("1000002904830", 
                                                                                 "1200000069948",
                                                                                 "1200000069951",
                                                                                 "1000001969709",
                                                                                 "1200004848463")) %>% collect() 
  
dim_icd9 <- tbl(con_cdw, in_schema('Dim', 'ICD9')) %>% select(ICD9SID, ICD9Code) %>% distinct() %>% collect()

dx9_inpat <- tbl(con_vinci, in_schema('Src', 'Inpat_InpatientDiagnosis')) %>% 
  select(InpatientDiagnosisSID, PatientSID, DischargeDateTime, ICD9SID, ICD10SID) %>%
  inner_join(cw_icn10, by = "PatientSID", copy = T) %>%
  inner_join(dim_icd9, by = "ICD9SID", copy = T) %>% 
  left_join(cw_sid10 %>% select(-PatientSID, -Sta3n), by = "PatientICN", copy = T) %>% 
  collect()













