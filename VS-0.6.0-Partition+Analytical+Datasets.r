## Vitals Sandbox
## 0.6 Partition Analytical Datasets
## Last updated: October 2025

## Objective: Partition analysis dataset by vital sign cutoffs for RDD analysis

library(parquetize)
library(dplyr)
library(arrow)

# Set working directory (MODIFY THIS PATH)
# setwd("[YOUR_PROJECT_DIRECTORY]")

analysis_ds <- open_dataset("parquet/analysis_dataset_filtered.parquet")

# Body Temperature: Keep readings at 0.1 degree precision (rounded to nearest 0.1)
# Filter to clinically relevant range (95-103°F)
analysis_ds %>% 
  filter(TEMPERATURE >= 95 & TEMPERATURE <=103 & TEMPERATURE == floor(TEMPERATURE*10)/10) %>% 
  mutate(source = "Body Temperature") %>% 
  write_parquet('parquet/july28_temp.parquet')  

# Systolic Blood Pressure - High
# Filter to clinically relevant range (150-220 mmHg), integer values only
analysis_ds %>% 
  filter(SYSBP >= 150 & SYSBP <=220 & SYSBP == floor(SYSBP)) %>% 
  mutate(source = "Blood Pressure - High") %>% 
  write_parquet('parquet/july28_sysbp_high.parquet')  

# Systolic Blood Pressure - Low
# Filter to clinically relevant range (60-110 mmHg), integer values only
analysis_ds %>% 
  filter(SYSBP >= 60 & SYSBP <=110 & SYSBP == floor(SYSBP)) %>% 
  mutate(source = "Blood Pressure - Low") %>% 
  write_parquet('parquet/july28_sysbp_low.parquet')   

# Pulse - High
# Filter to clinically relevant range (90-170 bpm), integer values only
analysis_ds %>% 
  filter(PULSE >= 90 & PULSE <=170 & PULSE == floor(PULSE)) %>% 
  mutate(source = "Pulse - High") %>% 
  write_parquet('parquet/july28_pulse_high.parquet')  

# Pulse - Low
# Filter to clinically relevant range (25-65 bpm), integer values only
analysis_ds %>% 
  filter(PULSE >= 25 & PULSE <=65 & PULSE == floor(PULSE)) %>% 
  mutate(source = "Pulse - Low") %>% 
  write_parquet('parquet/july28_pulse_low.parquet') 

# Pulse Oximetry (O2 saturation)
# Filter to clinically relevant range (75-100%), integer values only
analysis_ds %>% 
  filter(O2 >= 75 & O2 <=100 & O2 == floor(O2)) %>% 
  mutate(source = "Oxygen Saturation") %>% 
  write_parquet('parquet/july28_o2.parquet')  

# Combine all vital sign partitions into one dataset
parquetize::rbind_parquet(folder = "parquet", output_name = "july28_")
