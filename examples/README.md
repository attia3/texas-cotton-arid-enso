# Location-level ARID example

Use `locations_template.csv` as a starting point for the standalone ARID calculator. Its weather file paths are examples; the weather files are not bundled. Copy the template to `inputs/locations.csv` and replace the paths with inputs available on your machine.

Run the calculator from the repository root so that relative paths in the CSV resolve correctly:

```bash
Rscript scripts/compute_arid_batch.R inputs/locations.csv outputs/arid_locations
```

A blank `weather_format` lets the calculator infer the format from the file extension. Set it to `noaa_daily` for a NOAA daily CSV. The optional `AWC`, `DDC`, `RCN`, `RZD`, and `WUC` columns override the built-in parameter defaults.

This example runs the location-level calculator; it is not the statewide cotton-grid workflow described in the [main README](../README.md).
