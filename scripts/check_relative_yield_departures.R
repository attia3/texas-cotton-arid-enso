# Base-R smoke test for annual raster selection and reported ENSO groups.
source("scripts/make_relative_yield_departures.R")

enso <- read.csv("inputs/enso_years_1975_2025.csv", stringsAsFactors = FALSE)
years <- 1975:2025
groups <- departure_groups(enso, rev(years))
stopifnot(identical(groups$all_years, years),
          length(groups$el_nino) == 10L,
          length(groups$la_nina) == 11L,
          length(setdiff(groups$all_years, c(groups$el_nino, groups$la_nina))) == 30L,
          !length(intersect(groups$el_nino, groups$la_nina)))
stopifnot(inherits(try(departure_groups(enso, years[-1L]), silent = TRUE), "try-error"))
stopifnot(inherits(try(departure_groups(rbind(enso, enso[1L, ]), years), silent = TRUE), "try-error"))

message("Checked ENSO grouping and rejection of incomplete annual inputs.")
