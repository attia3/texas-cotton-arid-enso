# Generated outputs

Model outputs are written below this directory and ignored by Git because a full run produces many large raster and NetCDF files.

Expected products include:

- NOAA station catalogs and station weather CSV files
- cached nClimGrid-Daily and gridMET files
- phase-specific weather and ARID rasters
- annual relative-yield and relative-yield-loss rasters
- bias-correction diagnostics
- ENSO composites
- manuscript figures and summary tables

## Revised relative-yield departure products

The core workflow writes `relative_yield_YYYY.tif` and `relative_yield_loss_YYYY.tif` into the same `relative_yield_loss/` directory under the chosen run directory. The [Figure 6 script](../scripts/make_relative_yield_departures.R) reads only the former and writes:

- `relative_yield_departures/all_year_mean_relative_yield.tif`
- `relative_yield_departures/el_nino_minus_all_year_mean.tif`
- `relative_yield_departures/la_nina_minus_all_year_mean.tif`
- `manuscript_figures/figure_6_enso_relative_yield_departures.png`

Positive departures mean higher modeled relative yield than the 1975–2025 mean. They do not imply greater yield loss.

For a public archival release, store large reproducibility products in a versioned research-data repository and link its DOI from the main README rather than committing the binaries to Git.
