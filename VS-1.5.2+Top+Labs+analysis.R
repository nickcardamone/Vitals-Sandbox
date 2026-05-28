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
library(knitr)
library(lubridate) # work with dates
library(parquetize)
library(table1)
library(AMR)
library(DOPE)
library(plyr)

con_vinci <- VINCI_DB(database = 'ORD_Schwartz_202412057D')
con_cdw <- VINCI_DB(database = 'CDWWork')

# Load source file with all medication orders for ED visits:

dat <- arrow::open_dataset("parquet/analysis_ds-9-26-2025.parquet") %>%
  collect()

analysis_ds_EDIS <- open_dataset("parquet/analysis_dataset_filtered.parquet") %>% select(EDISLogSID) %>% distinct()

# Extract top labs:
lab_edis_orders_cprs <- read_parquet("parquet/edis_orders_filt_item2.parquet") %>%
  filter(OrderService == "L") %>% 
  transmute(EDISLogSID = as.character(EDISLogSID), OrderableItemName) %>%
  inner_join(analysis_ds_EDIS %>% select(EDISLogSID) %>% collect(), by = "EDISLogSID") 

#test <- table(lab_edis_orders_cprs$OrderableItemName) %>% as.data.frame()

setDT(lab_edis_orders_cprs)
lab_edis_orders_cprs <- lab_edis_orders_cprs[, `:=`(
  BLOODCULTURE = if_else(OrderableItemName == "BLOOD CULTURE", 1, 0),
  LACTIC = if_else(OrderableItemName == "LACTIC ACID", 1, 0),
  MAGNESIUM = if_else(OrderableItemName == "MAGNESIUM", 1, 0),
  URINALYSIS = if_else(OrderableItemName == "URINALYSIS", 1, 0),
  CMP = if_else(OrderableItemName == "COMPREHENSIVE METABOLIC PANEL", 1, 0),
  BMP = if_else(OrderableItemName == "BASIC METABOLIC PANEL", 1, 0),
  CBC = if_else(OrderableItemName == "CBC", 1, 0),
  LIPASE = if_else(OrderableItemName == "LIPASE", 1, 0),
  CULTURE_SUSCEPT = if_else(OrderableItemName == "CULTURE & SUSCEPTIBILITY", 1, 0),
  CBCDIFF = if_else(OrderableItemName == "CBC & DIFF", 1, 0),
  MRSA = if_else(OrderableItemName == "MRSA SURVL NARES DNA", 1, 0),
  PTT = if_else(OrderableItemName == "PTT", 1, 0),
  AMYLASE= if_else(OrderableItemName == "AMYLASE", 1, 0)
)] 

lab_edis_orders_cprs %>% write_parquet("parquet/lab_edis_orders_cprs.parquet")


edis_orders_cprs_toplabs_sum <- open_dataset("parquet/lab_edis_orders_cprs.parquet") %>%
  group_by(EDISLogSID) %>%
  dplyr::summarize(
    any_BLOODCULTURE = max(BLOODCULTURE), 
    any_LACTIC = max(LACTIC), 
    any_MAGNESIUM = max(MAGNESIUM), 
    any_URINALYSIS = max(URINALYSIS), 
    any_CMP = max(CMP), 
    any_BMP = max(BMP), 
    any_CBC = max(CBC), 
    any_LIPASE = max(LIPASE), 
    any_CULTURE_SUSCEPT = max(CULTURE_SUSCEPT), 
    any_CBCDIFF = max(CBCDIFF), 
    any_MRSA = max(MRSA), 
    any_PTT = max(PTT), 
    any_AMYLASE = max(AMYLASE), 
    count_BLOODCULTURE = sum(BLOODCULTURE), 
    count_LACTIC = sum(LACTIC), 
    count_MAGNESIUM = sum(MAGNESIUM), 
    count_URINALYSIS = sum(URINALYSIS), 
    count_CMP = sum(CMP), 
    count_BMP = sum(BMP), 
    count_CBC = sum(CBC), 
    count_LIPASE = sum(LIPASE), 
    count_CULTURE_SUSCEPT = sum(CULTURE_SUSCEPT), 
    count_CBCDIFF = sum(CBCDIFF), 
    count_MRSA = sum(MRSA), 
    count_PTT = sum(PTT), 
    count_AMYLASE = sum(AMYLASE)
  ) 

edis_orders_cprs_toplabs_sum %>% write_parquet("parquet/edis_orders_cprs_toplabs_sum.parquet")

edis_orders_cprs_toplabs_sum <- read_parquet("parquet/edis_orders_cprs_toplabs_sum.parquet") %>% collect()


lab_dat <- dat %>%
  left_join(edis_orders_cprs_toplabs_sum, by = "EDISLogSID") %>%
  mutate(any_BLOODCULTURE = replace_na(any_BLOODCULTURE, 0),
         any_LACTIC = replace_na(any_LACTIC, 0),
         any_MAGNESIUM = replace_na(any_MAGNESIUM, 0),
         any_URINALYSIS = replace_na(any_URINALYSIS, 0),
         any_CMP = replace_na(any_CMP, 0),
         any_BMP = replace_na(any_BMP, 0),
         any_CBC = replace_na(any_CBC, 0),
         any_LIPASE = replace_na(any_LIPASE, 0),
         any_CULTURE_SUSCEPT = replace_na(any_CULTURE_SUSCEPT, 0),
         any_CBCDIFF = replace_na(any_CBCDIFF, 0),
         any_MRSA = replace_na(any_MRSA, 0),
         any_PTT = replace_na(any_PTT, 0),
         any_AMYLASE = replace_na(any_AMYLASE, 0),
         count_BLOODCULTURE = replace_na(count_BLOODCULTURE, 0),
         count_LACTIC = replace_na(count_LACTIC, 0),
         count_MAGNESIUM = replace_na(count_MAGNESIUM, 0),
         count_URINALYSIS = replace_na(count_URINALYSIS, 0),
         count_CMP = replace_na(count_CMP, 0),
         count_BMP = replace_na(count_BMP, 0),
         count_CBC = replace_na(count_CBC, 0),
         count_LIPASE = replace_na(count_LIPASE, 0),
         count_CULTURE_SUSCEPT = replace_na(count_CULTURE_SUSCEPT, 0),
         count_CBCDIFF = replace_na(count_CBCDIFF, 0),
         count_MRSA = replace_na(count_MRSA, 0),
         count_PTT = replace_na(count_PTT, 0),
         count_AMYLASE = replace_na(count_AMYLASE, 0)
  )
  


table1(~  any_BLOODCULTURE +
       any_LACTIC +
       any_MAGNESIUM +
       any_URINALYSIS +
       any_CMP +
       any_BMP +
       any_CBC +
       any_LIPASE +
       any_CULTURE_SUSCEPT +
       any_CBCDIFF +
       any_MRSA +
       any_PTT +
       any_AMYLASE+
       count_BLOODCULTURE +
       count_LACTIC +
       count_MAGNESIUM +
       count_URINALYSIS +
       count_CMP +
       count_BMP +
       count_CBC +
       count_LIPASE +
       count_CULTURE_SUSCEPT +
       count_CBCDIFF +
       count_MRSA +
       count_PTT +
       count_AMYLASE
       | as.factor(TEMPERATURE), data = lab_dat %>% filter(TEMPERATURE > 100.6 & TEMPERATURE < 101.4))




outcomes_bc = c(
  "any_BLOODCULTURE",
  "any_BLOODCULTURE_CS",
  "any_LACTIC",
  "any_URINALYSIS",
  "any_CBCDIFF",
  "any_CBC_plus_CBDIFF"
)

lab_dat <- lab_dat %>% 
  mutate(any_BLOODCULTURE_CS = if_else(any_BLOODCULTURE + any_CULTURE_SUSCEPT > 0, 1, 0),
         any_CBC_plus_CBDIFF = if_else(any_CBC + any_CBCDIFF > 0, 1, 0))

results_bloodculture <- compare_all(lab_dat %>% filter(TEMPERATURE > 100.6 & TEMPERATURE < 101.4), outcomes_bc, cutoff = 101)

results_urinalysis <- compare_all(lab_dat %>% filter(TEMPERATURE > 100.6 & TEMPERATURE < 101.4), "any_URINALYSIS", cutoff = 101)


