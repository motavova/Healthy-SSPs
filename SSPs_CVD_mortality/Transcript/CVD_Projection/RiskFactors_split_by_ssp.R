# =============================================================================
# Author: Martina Otavova
# Created: 17/12/2026
#
# Splits the projected risk factor file into one file per SSP, so that each
# file is below GitHub's 100 MB file limit (the full file is about 136 MB).
#
# Input:  Data/ihme_risk_factors.rds   all SSPs, 1990-2100
#         (copy of SSPs_IHME_risk_factors/Results/Final_17102026/
#          ihme_risk_factors_1990_2100.rds)
# Output: Data/ihme_risk_factors_SSP1.rds ... ihme_risk_factors_SSP5.rds
#
# Run this again after any update of the risk factor projections, then run
# CVD_projections.R, which reads the five SSP files.
# =============================================================================

.libPaths(c("/home/otavova/R/library"))
suppressPackageStartupMessages(library(dplyr))

input_dir <- "/home/otavova/Healthy-SSPs/SSPs_CVD_mortality/Data"
ssps <- paste0("SSP", 1:5)

risk_factors <- readRDS(file.path(input_dir, "ihme_risk_factors.rds"))
stopifnot(setequal(unique(risk_factors$scenario), ssps))

# Write one file per SSP
for (s in ssps) {
  part <- risk_factors %>% filter(scenario == s)
  f <- file.path(input_dir, paste0("ihme_risk_factors_", s, ".rds"))
  saveRDS(part, f)
  cat(sprintf("%s: %s rows, %.1f MB\n", basename(f), format(nrow(part), big.mark = ","), file.size(f) / 1e6))
  if (file.size(f) >= 100e6) stop(basename(f), " is 100 MB or more: too large for GitHub")
}

# Check: the five files together are identical to the full file
recombined <- bind_rows(lapply(ssps, function(s) readRDS(file.path(input_dir, paste0("ihme_risk_factors_", s, ".rds")))))
key <- c("scenario", "iso3", "sex", "age", "year")
same <- isTRUE(all.equal(as.data.frame(arrange(risk_factors, across(all_of(key)))),
                         as.data.frame(arrange(recombined,   across(all_of(key)))),
                         check.attributes = FALSE))
if (!same) stop("The five SSP files do not add up to the full risk factor file")
cat("Check passed: the five SSP files together equal Data/ihme_risk_factors.rds\n")
