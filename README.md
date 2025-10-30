# Vitals Sandbox: Regression Discontinuity Analysis of Vital Sign Thresholds in Emergency Department Care

## Project Overview

This project implements a regression discontinuity design (RDD) to analyze how clinical decision-making thresholds in vital signs affect emergency department (ED) outcomes. The primary analysis focuses on the 101°F fever threshold, examining whether this cutoff leads to discontinuous changes in:

- Diagnostic testing (labs, radiology)
- Treatment intensity (medications, admission rates)
- Patient outcomes (length of stay, mortality)

## Study Design

**Research Question**: Do clinical vital sign thresholds create discontinuities in care intensity and patient outcomes, independent of actual patient severity?

**Methods**: Regression Discontinuity Design (RDD)
- **Running Variable**: First body temperature reading in ED
- **Cutoff**: 101°F (standard fever threshold)
- **Bandwidth Selection**: Data-driven using RDHonest and rdrobust packages
- **Estimation**: Local linear regression with triangular kernel

## Project Structure

### Preprocessing Scripts (0.x series)

These scripts extract, clean, and prepare data for analysis:

1. **VS-0.0.1-Source+Data.r**
   - Extracts patient cohort from ED visits (2011-2025)
   - Creates crosswalks between patient identifiers
   - Compiles demographics (age, sex, race/ethnicity)
   - Extracts vital signs (first 4 hours of ED visit)
   - Creates admission flags based on disposition codes

2. **VS-0.1.4-Provider.R**
   - Identifies provider types (physicians vs. non-physicians)
   - Classifies specialty (emergency medicine, internal medicine, etc.)
   - Links providers to ED visits

3. **VS-0.2.4-Inpatient.R**
   - Calculates prior year inpatient utilization
   - Identifies inpatient admissions following ED visit
   - Computes length of stay metrics

4. **VS-0.3.2-Comorbidity.R**
   - Extracts ICD-9 and ICD-10 diagnosis codes
   - Calculates Elixhauser comorbidity index
   - Creates comorbidity burden score

5. **VS-0.4.1-Orders.R**
   - Extracts orders placed in first 8 hours of ED visit
   - Categorizes as: Lab (L), Medication (M), Radiology (R)
   - Counts orders by category

6. **VS-0.5.3-Analysis+Datasets.R**
   - Joins all preprocessing files
   - Applies exclusion criteria:
     - Age 20-99 years
     - Did not die in ED
     - Seen by eligible provider
     - Major ED facility
     - No AMA/left/error disposition
   - Creates analysis variables
   - Partitions by time (hour, weekday, month, year)

7. **VS-0.6.0-Partition+Analytical+Datasets.r**
   - Filters to clinically relevant vital sign ranges
   - Ensures appropriate precision (e.g., 0.1°F for temperature)
   - Creates separate datasets for each vital sign analysis

### Analysis Scripts (1.x series)

These scripts perform the statistical analyses:

8. **VS-1.8.0-Analyses+for+10-28-2025.R**
   - Comprehensive analysis script
   - Tests multiple outcomes:
     - Mortality (7, 14, 30, 60, 90, 365 days)
     - ICU admissions
     - Nursing home placement
     - Days at home (30, 60, 90 days)
   - Implements bandwidth sensitivity analyses
   - Performs subgroup analyses (age, race, comorbidity)

## Data Requirements

### Input Data Sources

This analysis requires access to:
- VA VINCI database (CDW and local research databases)
- EDIS (Emergency Department Information System) tables
- CPRS (Computerized Patient Record System) orders
- OMOP Common Data Model tables
- Patient demographics and vital status

### Key Variables

**Outcomes**:
- Lab orders (count)
- Medication orders (count)
- Radiology orders (count)
- Hospital admission (binary)
- Length of stay (continuous)
- Mortality (binary, at multiple time points)
- ICU admission (binary)
- Days at home (continuous)

**Covariates**:
- Age, sex, race/ethnicity
- Comorbidity burden (Elixhauser)
- Prior healthcare utilization
- Facility characteristics
- Time variables (hour, day, month, year)
- Provider characteristics

## Key Statistical Packages

### R Packages Required

```r
# Database connectivity
library(DBI)
library(dbplyr)
library(VINCI)

# Data manipulation
library(dplyr)
library(data.table)
library(arrow)
library(tidyverse)

# RDD analysis
library(RDHonest)      # Honest inference for RDD
library(rdrobust)      # Robust RDD estimation
library(rddensity)     # Density testing

# Visualization
library(ggplot2)
library(scales)

# Clinical coding
library(comorbidity)   # Elixhauser index calculation
```

## Usage

### Step 1: Set up database connections

Modify the database connection strings in each script:

```r
con_vinci <- VINCI_DB(database = '[YOUR_VINCI_DATABASE]')
con_cdw <- VINCI_DB(database = 'CDWWork')
```

### Step 2: Set working directory

Update the working directory path:

```r
setwd('[YOUR_PROJECT_DIRECTORY]')
```

### Step 3: Run preprocessing scripts in order

```r
source('VS-0.0.1-Source+Data.r')
source('VS-0.1.4-Provider.R')
source('VS-0.2.4-Inpatient.R')
source('VS-0.3.2-Comorbidity.R')
source('VS-0.4.1-Orders.R')
source('VS-0.5.3-Analysis+Datasets.R')
source('VS-0.6.0-Partition+Analytical+Datasets.r')
```

### Step 4: Run analysis scripts

```r
source('VS-1.8.0-Analyses+for+10-28-2025.R')
```

## Methodology Notes

### RDD Validity Assumptions

1. **Continuity of potential outcomes**: Patient characteristics should not change discontinuously at the cutoff
2. **No manipulation of running variable**: Temperature readings should not be systematically manipulated
3. **Stable treatment assignment**: The 101°F threshold should consistently trigger treatment changes

### Placebo Tests

We test assumption #1 by examining whether these variables change at the cutoff (they should not):
- Age
- Sex  
- Race/ethnicity
- Comorbidity burden
- Prior healthcare utilization

### Bandwidth Selection

We use two approaches:
1. **RDHonest**: Optimal bandwidth based on coverage error minimization
2. **rdrobust**: Mean squared error optimal bandwidth

Sensitivity analyses examine robustness to bandwidth choice.

## Output Files

Analysis scripts create the following outputs:

- `parquet/`: Intermediate datasets
- `rdplots*/`: RDD diagnostic plots
- `batch_*/`: Model results (CSV format)

## De-identification Notes

This code has been de-identified for public release:
- Patient identifiers removed
- Specific facility identifiers removed  
- Database connection strings generalized
- Personal file paths removed
- Specific dates generalized

## Citation

If you use this code, please cite:

[Publication details to be added]

## License

[License information to be added]

## Contact

For questions about methodology or implementation:
Contact Nicholas Cardamone nicholas.cardamone@va.gov

## Acknowledgments

This research was conducted using VA data. The views expressed are those of the authors and do not necessarily reflect the position or policy of the Department of Veterans Affairs or the United States government.

## Version History

- v1.0 (October 2025): Initial public release
  - De-identified code
  - Comprehensive documentation
  - Reproducible analysis pipeline
