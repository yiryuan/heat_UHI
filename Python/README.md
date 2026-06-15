# ERF extraction and MMT re-centering pipeline

This folder contains the reproducible Python pipeline used to extract and re-center temperature-relative risk (RR) exposure-response functions (ERFs) from the Gasparrini et al. 2015 supplement.

## Quick start

From this folder:

```bash
python -m pip install -r requirements.txt
python run_pipeline.py
```

This runs the full study-city ERF workflow:

1. reads the study-city SVG manifest;
2. extracts temperature-RR coordinates from each SVG panel;
3. re-centers each extracted curve to its location-specific minimum mortality temperature (MMT);
4. writes city-level outputs and a combined final output table.

## Pipeline inputs

The pipeline starts from the SVG files and manifest in:

```text
content/
```

Key files:

```text
content/svg_manifest.csv
content/mmt_lookup.csv
content/all_cities_svg/
```

`content/svg_manifest.csv` maps each SVG file to the corresponding study city and Gasparrini location.

`content/mmt_lookup.csv` provides the MMT values used for re-centering.

`content/all_cities_svg/` contains the study-city SVG panels exported from Figure S1 of the Gasparrini 2015 supplement.

Figure S1 contains exposure-response relationships for 384 locations. This folder contains the U.S. study-city subset used for this UHI project.

## Expected outputs

Running:

```bash
python run_pipeline.py
```

creates:

```text
out/extracted_coordinates/
out/recentered_coordinates/
out/recentered_png/
out/logs/pipeline_log.csv
out/final/erf_recentered_study_cities.csv
```

The main final output is:

```text
out/final/erf_recentered_study_cities.csv
```

## Important note

The PDF-to-SVG splitting step was performed as preprocessing. The SVG files in `content/` are provided as pipeline inputs.

The extracted coordinates are digitized approximations from the published Gasparrini Figure S1 panels, not the original model output from Gasparrini et al.

## Code organization

```text
run_pipeline.py
src/extract_erfs.py
src/recenter_erfs.py
notebooks/Extracting_Erfs_from_Paper.ipynb
notebooks/Recenter_Erfs_By_MMT.ipynb
```

The reproducible command-line workflow should be run with:

```bash
python run_pipeline.py
```

The notebooks are kept for interactive review and documentation.
