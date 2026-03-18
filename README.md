# Dataset Documentation

This is the paper we are looking at: https://www.nature.com/articles/s41558-025-02303-3

## TO FIX

- the temp_obs df has multiple observations per city in Portland
- the erf database has multiple temperaturse and is strange, for places like Detroit

##

This repository contains datasets used for the analysis of the UHI paper. Each dataset is documented below with its source and processing notes.

---

## `erfs_fixed.csv` 

- **Source**: [Gasparrini et al., 2015, *The Lancet*](https://www.thelancet.com/journals/lancet/article/PIIS0140-6736(14)62114-0/fulltext)  
- **Details**:  
  - The `erfs_fixed.csv` was generated manually using the web tool from the M–T curve figures in the paper.  

---

## `mmt.csv`

- **Source**: [Gasparrini et al., 2015, *The Lancet*](https://www.thelancet.com/journals/lancet/article/PIIS0140-6736(14)62114-0/fulltext)
- **Details**:
  - The `mmt.csv` was downloaded from the paper's supplementary section.

---

## `Rencentered_to_MMT` 

- **Source**: [Gasparrini et al., 2015, *The Lancet*](https://www.thelancet.com/journals/lancet/article/PIIS0140-6736(14)62114-0/fulltext)  
- **Details**:  
  - The datasets saved in this folder were extracted by Python codes from the M–T curves figures in the paper.  

---

## `Rencentered_PNG` 

- **Source**: [Gasparrini et al., 2015, *The Lancet*](https://www.thelancet.com/journals/lancet/article/PIIS0140-6736(14)62114-0/fulltext)  
- **Details**:  
  - The PNGs in this folder are the figures from the `Rencentered_to_MMT` dataset, which are expected to match the M–T curve figures in the paper.  

---

## `Python_Codes_ERFS` 

- **Details**:  
  -  The Python code files in this folder were used to extract and calibrate the datasets saved in the Rencentered_to_MMT folder.  

---

## `daily_2022.csv`

- **Source**: PRISM historical temperature dataset  
- **Provided by**: Zach  
- **Details**:  
  -  This dataset was not utilized in the current pipelines.

---

## `ghsl_UHii_1015.xlsx`

- **Source**: Dataset provided by Nik  
- **Content**: Historical temperature data and counterfactual temperatures without UHI effects  

---

## `main_updated.r`
- **Details**:  
  -  This R file is primarily used to calculate each city's net attributed deaths by hot and cool without CI, and plot the results.

---

## `49_cities_mortaility_with_CI.r`
- **Details**:  
  -  This R file is primarily used to calculate 49 cities' net attributed deaths with CI, and plot the results.

---

## `weekly_mortality_23.xlsx`
- **Source**: CDC weekly mortality 2023
- **Content**: The StCoFIPS column represents the state-county FIPS codes, which can be used to merge with the temp data. Keep in mind that these data are in mmwr week (Sunday-Saturday epidemiologic weeks).
- **Provided by**: Quinn Adams

