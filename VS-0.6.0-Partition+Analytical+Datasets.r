## Vitals Sandbox
## 0.6 Partition Analyitcal Datasets
## Nick Cardamone
## Date: 7/15/2025
## Last updated: 7/16/2025
# Partition Analyitcal Datasets

library(parquetize)
library(dplyr)
library(arrow)

setwd("P:/ORD_Schwartz_202412057D/nick/Vitals Sandbox/R/Vitals-Sandbox/")

# E.g. Keep 97.20 * 10 972.0 and rounded down it is equal to 972 & it is kept. 
# Remove: TEMP 97.22 * 10 972.2 rounded down it does not equal 972, & it is not kept.


analysis_ds <- open_dataset("parquet/analysis_dataset_filtered.parquet")

analysis_ds %>% 
  filter(TEMPERATURE >= 95 & TEMPERATURE <=103 & TEMPERATURE == floor(TEMPERATURE*10)/10) %>% 
  mutate(source = "Body Temperature") %>% 
  write_parquet('parquet/july28_temp.parquet')  

# Systolic Blood Pressure High
analysis_ds %>% 
  filter(SYSBP >= 150 & SYSBP <=220 & SYSBP == floor(SYSBP)) %>% 
  mutate(source = "Blood Pressure - High") %>% 
  write_parquet('parquet/july28_sysbp_high.parquet')  

# Systolic Blood Pressure Low
analysis_ds %>% 
  filter(SYSBP >= 60 & SYSBP <=110 & SYSBP == floor(SYSBP)) %>% 
  mutate(source = "Blood Pressure - Low") %>% 
  write_parquet('parquet/july28_sysbp_low.parquet')   

# Pulse - High
analysis_ds %>% 
  filter(PULSE >= 90 & PULSE <=170 & PULSE == floor(PULSE)) %>% 
  mutate(source = "Pulse - High") %>% 
  write_parquet('parquet/july28_pulse_high.parquet')  

# Pulse - Low
analysis_ds %>% 
  filter(PULSE >= 25 & PULSE <=65 & PULSE == floor(PULSE)) %>% 
  mutate(source = "Pulse - Low") %>% 
  write_parquet('parquet/july28_pulse_low.parquet') 

#Pulse Ox
analysis_ds %>% 
  filter(O2 >= 75 & O2 <=100 & O2 == floor(O2)) %>% 
  mutate(source = "Oxygen Saturation") %>% 
  write_parquet('parquet/july28_o2.parquet')  

# Combine into one big parquet file
parquetize::rbind_parquet(folder = "parquet", output_name = "july28_")

