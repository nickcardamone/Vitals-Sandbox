# Data Dictionary: Vitals Sandbox Project

## Patient-Level Variables

### Demographics

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `Age` | Numeric | Age at ED visit (years) | 20-99 |
| `Gender` | Factor | Patient sex | M, F |
| `RaceEth` | Factor | Race/Ethnicity | WHITE, BLACK OR AFRICAN AMERICAN, HISPANIC, ASIAN, AMERICAN INDIAN OR ALASKA NATIVE, OTHER |

### Clinical Characteristics

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `comorb_sum` | Integer | Elixhauser comorbidity count | 0-31 |
| `days_inpatient` | Integer | Days hospitalized in prior year | 0-365 |
| `visits` | Integer | Number of hospitalizations in prior year | 0+ |

## Visit-Level Variables

### ED Visit Characteristics

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `EDISLogSID` | String | ED visit identifier | Unique ID |
| `PatientArrivalDateTime` | DateTime | ED arrival timestamp | 2011-01-01 to 2025-01-01 |
| `PatientDepartureDateTime` | DateTime | ED departure timestamp | After arrival |
| `Sta3n` | String | REMOVED: Facility identifier | 
| `site` | Factor | De-identified facility code | Factor levels |
| `Disposition` | String | ED discharge disposition | Text description |
| `Acuity` | String | Emergency Severity Index (ESI) | 1-5 |
| `PatientVisitReason` | String | Chief complaint | Free text |

### Vital Signs (First Reading)

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `TEMPERATURE` | Numeric | Body temperature (°F) | 95.0-103.0 |
| `PULSE` | Integer | Heart rate (bpm) | 25-170 |
| `SYSBP` | Integer | Systolic blood pressure (mmHg) | 60-220 |
| `O2` | Integer | Oxygen saturation (%) | 75-100 |

### Provider Characteristics

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `AssignedProviderSID` | String | Provider identifier |
| `physician` | Binary | Physician provider | 0, 1 |
| `nonphysician` | Binary | Non-physician provider (NP/PA) | 0, 1 |
| `allo_osto_physician` | Binary | Allopathic/Osteopathic physician | 0, 1 |
| `emergency_med` | Binary | Emergency medicine specialty | 0, 1 |
| `internal_med` | Binary | Internal medicine specialty | 0, 1 |
| `hospitalist` | Binary | Hospitalist | 0, 1 |
| `family_med` | Binary | Family medicine | 0, 1 |

## Outcome Variables

### Care Intensity

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `count_L` | Integer | Number of lab orders (first 8 hours) | 0+ |
| `count_M` | Integer | Number of medication orders (first 8 hours) | 0+ |
| `count_R` | Integer | Number of radiology orders (first 8 hours) | 0+ |

### Specific Medications

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `count_acetaminophen` | Integer | Acetaminophen orders | 0+ |
| `count_ibuprofen` | Integer | Ibuprofen orders | 0+ |
| `count_ondansetron` | Integer | Ondansetron orders | 0+ |
| `count_prednisone` | Integer | Prednisone orders | 0+ |
| `count_ketorolac` | Integer | Ketorolac orders | 0+ |
| `any_abx` | Binary | Any antibiotic ordered | 0, 1 |
| `any_abxtop3` | Binary | Top 3 antibiotics (Cefepime, Vancomycin, Piperacillin/tazobactam) | 0, 1 |
| `any_bs1_ABX` | Binary | Broad-spectrum antibiotic | 0, 1 |

### Specific Lab Tests

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `any_BLOODCULTURE` | Binary | Blood culture ordered | 0, 1 |
| `any_CBC_plus_CBDIFF` | Binary | Complete blood count | 0, 1 |
| `any_CMP` | Binary | Comprehensive metabolic panel | 0, 1 |
| `any_BMP` | Binary | Basic metabolic panel | 0, 1 |
| `any_LACTIC` | Binary | Lactic acid ordered | 0, 1 |
| `any_URINALYSIS` | Binary | Urinalysis ordered | 0, 1 |

### Imaging

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `count_CT` | Integer | CT scan orders | 0+ |
| `count_MRI` | Integer | MRI orders | 0+ |
| `count_XRAY` | Integer | X-ray orders | 0+ |
| `any_CT_MRI` | Binary | Any CT or MRI ordered | 0, 1 |

### Disposition and Admission

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `admit` | Binary | Admitted to hospital | 0, 1 |
| `discharge_24` | Binary | Discharged within 24 hours (if admitted) | 0, 1 |
| `discharge_36` | Binary | Discharged within 36 hours (if admitted) | 0, 1 |
| `discharge_48` | Binary | Discharged within 48 hours (if admitted) | 0, 1 |
| `inpat_days` | Numeric | Total inpatient days (if admitted) | 0+ |

### Post-Discharge Outcomes

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `dead7` | Binary | Died within 7 days | 0, 1 |
| `dead14` | Binary | Died within 14 days | 0, 1 |
| `dead30` | Binary | Died within 30 days | 0, 1 |
| `dead60` | Binary | Died within 60 days | 0, 1 |
| `dead90` | Binary | Died within 90 days | 0, 1 |
| `dead365` | Binary | Died within 365 days | 0, 1 |

### ICU Admissions

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `icu_any_30` | Binary | Any ICU admission within 30 days | 0, 1 |
| `icu_any_60` | Binary | Any ICU admission within 60 days | 0, 1 |
| `icu_any_90` | Binary | Any ICU admission within 90 days | 0, 1 |
| `icu_medical_30` | Binary | Medical ICU admission within 30 days | 0, 1 |
| `icu_medical_60` | Binary | Medical ICU admission within 60 days | 0, 1 |
| `icu_medical_90` | Binary | Medical ICU admission within 90 days | 0, 1 |

### Long-term Care

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `nh_stay_30` | Binary | Nursing home stay within 30 days | 0, 1 |
| `nh_stay_60` | Binary | Nursing home stay within 60 days | 0, 1 |
| `nh_stay_90` | Binary | Nursing home stay within 90 days | 0, 1 |
| `days_home_30` | Numeric | Days at home (not in facility) within 30 days | 0-30 |
| `days_home_60` | Numeric | Days at home (not in facility) within 60 days | 0-60 |
| `days_home_90` | Numeric | Days at home (not in facility) within 90 days | 0-90 |

### C. difficile Outcomes

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `dx_diff90` | Binary | C. diff diagnosis within 90 days | 0, 1 |
| `dx_diff180` | Binary | C. diff diagnosis within 180 days | 0, 1 |
| `dx_diff365` | Binary | C. diff diagnosis within 365 days | 0, 1 |
| `lab_diff90` | Binary | C. diff test within 90 days | 0, 1 |
| `lab_diff180` | Binary | C. diff test within 180 days | 0, 1 |
| `lab_diff365` | Binary | C. diff test within 365 days | 0, 1 |

## Derived Variables

### Time Variables

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `hour` | Factor | Hour of ED arrival | 0-23 |
| `weekday` | Factor | Day of week | Mon-Sun |
| `month` | Factor | Month of arrival | 1-12 |
| `year` | Factor | Year of arrival | 2011-2025 |

### Demographic Indicators

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `female` | Binary | Female sex | 0, 1 |
| `non_white` | Binary | Non-White race | 0, 1 |
| `age_group` | Factor | 5-year age bins | 20, 25, 30, ..., 95 |

### Cohort Indicators

| Variable | Type | Description | Values/Range |
|----------|------|-------------|--------------|
| `sob_cohort` | Binary | Shortness of breath chief complaint | 0, 1 |
| `source` | String | Vital sign source | "Body Temperature", "Pulse - High", etc. |

## Exclusion Flags (Intermediate Variables)

| Variable | Type | Description |
|----------|------|-------------|
| `admit_raw` | Binary | Raw admission flag from disposition |
| `died` | Binary | Died in ED |
| `left` | Binary | Left without being seen/AMA |
| `error` | Binary | Error/entered in error disposition |
| `no_provider` | Binary | No assigned provider |

## Notes

- All patient identifiers (ICN, SID, SSN) have been REMOVED for de-identification
- Specific facility identifiers (Sta3n) have been REMOVED
- Date variables are retained only as year, month, day-of-week, hour
- All dates are relative to index ED visit
- Missing values are coded as NA in R
- Binary variables: 0 = No/False, 1 = Yes/True

## Comorbidity Components (Elixhauser)

The `comorb_sum` variable is the sum of these binary indicators:
- chf (Congestive heart failure)
- carit (Cardiac arrhythmias)
- valv (Valvular disease)
- pcd (Pulmonary circulation disorders)
- pvd (Peripheral vascular disorders)
- hypunc (Hypertension, uncomplicated)
- hypc (Hypertension, complicated)
- para (Paralysis)
- ond (Other neurological disorders)
- cpd (Chronic pulmonary disease)
- diabunc (Diabetes, uncomplicated)
- diabc (Diabetes, complicated)
- hypothy (Hypothyroidism)
- rf (Renal failure)
- ld (Liver disease)
- pud (Peptic ulcer disease)
- aids (AIDS/HIV)
- lymph (Lymphoma)
- metacanc (Metastatic cancer)
- solidtum (Solid tumor without metastasis)
- rheumd (Rheumatoid arthritis/collagen vascular diseases)
- coag (Coagulopathy)
- obes (Obesity)
- wloss (Weight loss)
- fed (Fluid and electrolyte disorders)
- blane (Blood loss anemia)
- dane (Deficiency anemia)
- alcohol (Alcohol abuse)
- drug (Drug abuse)
- psycho (Psychoses)
- depre (Depression)
