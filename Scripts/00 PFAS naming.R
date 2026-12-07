



# 00_PFAS_Naming_Configuration.R

# This initial configuration code is for PFAS compound naming. 
# Column names get cleaned right at the start of the script. 

# Nothing here reads or writes files.

# ---- 1.0 Column-naming convention ------------------------------------------------
# Cleaner shared by the results table and the MDL table (script 03).
# Result columns look like "4:2FTS Results" -> "X4.2FTS_Results".
# The leading "X" (added by make.names) is KEPT on purpose: names such as
# "4.2FTS" are not valid R names and cannot be used on the left side of a
# model formula, but "X4.2FTS" can.
clean_names <- function(x) {
  x |>
    trimws() |>
    gsub(" ", "_", x = _) |>
    gsub("[-:]", ".", x = _) |>
    make.names()
}

# ---- 2.0 PFAS compounds and functional groups ------------------------------------
# Single source of PFAS naming conventions. 
# script 03 will sums these into group columns, script 04 will model them, 
# script 05 colours plots by them.
pfas_groups <- list(
  PFCA         = c("PFBA", "PFPeA", "PFHxA", "PFHpA", "PFOA",
                   "PFNA", "PFDA", "PFUnA", "PFDoA", "PFTrDA", "PFTeDA"),
  PFSA         = c("PFBS", "PFPeS", "PFHxS", "PFHpS", "PFOS",
                   "PFNS", "PFDS", "PFDoS"),
  FTSA         = c("X4.2FTS", "X6.2FTS", "X8.2FTS"),
  Sulfonamides = c("PFOSA", "NMeFOSA", "NEtFOSA", "NMeFOSE", "NEtFOSE"),
  FOSAA        = c("NMeFOSAA", "NEtFOSAA"),
  PFECA        = c("HFPO.DA", "ADONA", "PFMPA", "PFMBA", "NFDHA"),
  PFESA        = c("X9Cl.PF3ONS", "X11Cl.PF3OUdS", "PFEESA"),
  FTCA         = c("X3.3_FTCA", "X5.3_FTCA", "X7.3_FTCA"))

pfas_individual <- unlist(pfas_groups, use.names = FALSE)   # the 40 measured compounds
hi <- c(PFHxS = 10, PFNA = 10, HFPO.DA = 10, PFBS = 2000)
# Massachusetts PFAS6, the sum of six compounds in ng/L
pfas6 <- c("PFOS", "PFOA", "PFHxS", "PFNA", "PFHpA", "PFDA")

# Cumulative aquatic toxicity (CAT): LC50 per compound (ng/L)
cat_lc50 <- c(PFOS    = 2810216.081626062,
              NEtFOSA = 75088292.1827645,
              PFOA    = 209698914.94811544,
              PFHxA   = 561997415.4378223,
              HFPO.DA = 1253596112.021733,
              PFBA    = 2009266004.2849307)

pfas_compounds  <- c("PFAS40", "HI", "PFAS6", "CAT", pfas_individual, names(pfas_groups))  # every response variable
# Display units: concentrations are ng/L; the two toxicity indices are not
pfas_units <- c(HI = "unitless", CAT = "toxicity (\u00d710\u2076)")
unit_of    <- function(x) unname(dplyr::coalesce(pfas_units[x], "ng/L"))

# Family lookup used to colour/group plots in script 05 (built from pfas_groups
# so plots always agree with the group sums that were modeled)
pfas_family_lookup <- dplyr::bind_rows(
  tibble::tibble(compound = c("PFAS40", "PFAS6", names(pfas_groups)), family = "Summary total"),
  tibble::tibble(compound = c("HI", "CAT"),                           family = "Toxicity index"),
  tibble::tibble(family   = rep(names(pfas_groups), lengths(pfas_groups)),
                 compound = pfas_individual))

stopifnot(length(pfas_individual) == 40, !anyDuplicated(pfas_compounds))
stopifnot((all(names(hi) %in% pfas_individual)))


# Readable covariate names for figures.  _bas = upstream basin, _rca = local (reach) catchment,
# _rip = riparian zone, _rip_bas = riparian zone across the upstream basin, _s = standardized (dropped from labels)
covariate_labels <- c(
  npdes_count_bas_s          = "NPDES discharges (upstream basin)",
  npdes_count_rca_s          = "NPDES discharges (local catchment)",
  impervious_2025_bas_s      = "Impervious surface (upstream basin)",
  impervious_2025_rca_s      = "Impervious surface (local catchment)",
  pct_crops_2025_bas_s       = "Cropland (upstream basin)",
  pct_crops_2025_rca_s       = "Cropland (local catchment)",
  pct_pasture_hay_2025_bas_s = "Pasture/hay (upstream basin)",
  pct_pasture_hay_2025_rca_s = "Pasture/hay (local catchment)",
  bfi_bas_s                  = "Baseflow index (upstream basin)",
  bfi_rca_s                  = "Baseflow index (local catchment)",
  om_bas_s                   = "Soil organic matter (upstream basin)",
  om_rca_s                   = "Soil organic matter (local catchment)",
  om_rip_s                   = "Soil organic matter (riparian zone)",
  om_rip_bas_s               = "Soil organic matter (riparian, upstream basin)",
  clay_pct_bas_s             = "Soil clay (upstream basin)",
  clay_pct_rca_s             = "Soil clay (local catchment)",
  clay_pct_rip_s             = "Soil clay (riparian zone)",
  clay_pct_rip_bas_s         = "Soil clay (riparian, upstream basin)",
  ksat_bas_s                 = "Soil permeability, Ksat (upstream basin)",
  ksat_rca_s                 = "Soil permeability, Ksat (local catchment)",
  ksat_rip_s                 = "Soil permeability, Ksat (riparian zone)",
  ksat_rip_bas_s             = "Soil permeability, Ksat (riparian, upstream basin)",
  pop_density_2025_bas_s     = "Population density (upstream basin)",
  pop_density_2025_rca_s     = "Population density (local catchment)",
  is_lentic                  = "Lentic reach (lake, pond or wetland)"
)
# Accepts a single name or a "a + b + c" model string; unknown names go through unchanged into the final figures
pretty_cov <- function(x) vapply(x, function(s) {
  parts <- strsplit(s, " + ", fixed = TRUE)[[1]]
  lab   <- unname(covariate_labels[parts]); lab[is.na(lab)] <- parts[is.na(lab)]
  paste(lab, collapse = " + ")
}, character(1), USE.NAMES = FALSE)

