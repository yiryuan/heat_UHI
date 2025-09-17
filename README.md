# Dataset Documentation

This repository contains datasets used for the UHI paper analysis. Each dataset is documented below with its source and processing notes.

# ToDo

- [] Update the historical temperature timeseries using `heatmetrics`
- [] update UHI to Nik's

---

## `erfs.csv` and `total_deaths.csv`

- **Source**: [Gasparrini et al., 2015, *The Lancet*](https://www.thelancet.com/journals/lancet/article/PIIS0140-6736(14)62114-0/fulltext)  
- **Details**:  
  - The `temp` and `rr` columns were generated using the webtool from the M–T curve figure in the paper.  
  - All other columns are taken directly from the tables in the paper.  
  - The Gasparrini paper does not contain results for New Orleans. To address this, results from Baton Rouge or Shreveport (both in the same state) were substituted.  
  - Dallas and Fort Worth are being combined as a single city to obtain complete M–T results.

---

## `daily_2022.csv`

- **Source**: PRISM historical temperature dataset  
- **Provided by**: Zach  

---

## `ghsl_UHii`

- **Source**: Dataset provided by Nik  
- **Content**: Historical temperature data and counterfactual temperatures without UHI effects  
- **Status**: Preliminary results; final dataset expected within ~2 weeks  

---

