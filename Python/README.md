# Python Code for ERF Extraction and Re-centering

This directory contains Python code and outputs used to digitize and re-center exposure-response functions (ERFs) from the Gasparrini 2015 supplement for the UHI mortality analysis.

## Subfolders

```text
Python/
├── Python_Codes_ERFS/
├── Recentered_PNG/
└── Recentered_to_MMT/
```

## Workflow

1. `Python_Codes_ERFS/` contains the extraction workflow.
   - SVG panels are stored in `Python_Codes_ERFS/content/all_cities_svg/`.
   - `Extracting_Erfs_from_Paper.ipynb` extracts approximate temperature-RR coordinates from each SVG.
   - `content/svg_manifest.csv` documents the source city/location for each SVG.

2. `Recenter_Erfs_By_MMT.ipynb` re-centers the extracted curves to each city/location-specific MMT.

3. `Recentered_PNG/` contains re-created or diagnostic PNG figures used to visually check extraction quality.

4. `Recentered_to_MMT/` contains the re-centered CSV outputs used in downstream UHI mortality calculations.

## Notes

The extracted ERF coordinates are digitized approximations from published figure panels, not original model estimates from Gasparrini et al.
