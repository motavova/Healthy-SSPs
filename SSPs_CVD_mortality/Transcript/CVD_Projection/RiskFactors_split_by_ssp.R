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

.libPaths(c("/home/otavova/R/library"))                    # use the project's R package library
suppressPackageStartupMessages(library(dplyr))             # load dplyr (filter, arrange, bind_rows) without start-up messages

input_dir <- "/home/otavova/Healthy-SSPs/SSPs_CVD_mortality/Data"  # folder with the full risk factor file; the SSP files are written here too
ssps <- paste0("SSP", 1:5)                                 # the five scenario names: "SSP1", ..., "SSP5"

risk_factors <- readRDS(file.path(input_dir, "ihme_risk_factors.rds"))  # read the full risk factor file (all SSPs, 1990-2100)
stopifnot(setequal(unique(risk_factors$scenario), ssps))   # stop if the file does not contain exactly SSP1-SSP5

# Write one file per SSP
for (s in ssps) {                                          # loop over the five SSPs
  part <- risk_factors %>% filter(scenario == s)           # keep only the rows of this SSP
  f <- file.path(input_dir, paste0("ihme_risk_factors_", s, ".rds"))  # output file name, e.g. Data/ihme_risk_factors_SSP1.rds
  saveRDS(part, f)                                         # save this SSP's rows to its own file
  cat(sprintf("%s: %s rows, %.1f MB\n", basename(f), format(nrow(part), big.mark = ","), file.size(f) / 1e6))  # print file name, number of rows and size
  if (file.size(f) >= 100e6) stop(basename(f), " is 100 MB or more: too large for GitHub")  # stop if the file would be rejected by GitHub
}

# Check: the five files together are identical to the full file
recombined <- bind_rows(lapply(ssps, function(s) readRDS(file.path(input_dir, paste0("ihme_risk_factors_", s, ".rds")))))  # read the five saved files back and stack them into one table
key <- c("scenario", "iso3", "sex", "age", "year")         # columns that identify a row (one row per SSP x country x sex x age x year)
same <- isTRUE(all.equal(as.data.frame(arrange(risk_factors, across(all_of(key)))),   # full file, sorted by the key columns
                         as.data.frame(arrange(recombined,   across(all_of(key)))),   # recombined files, sorted the same way
                         check.attributes = FALSE))        # compare values only, so a different row order or row names do not count as a difference
if (!same) stop("The five SSP files do not add up to the full risk factor file")  # stop if any value differs or rows are missing
cat("Check passed: the five SSP files together equal Data/ihme_risk_factors.rds\n")  # confirm that the split is complete and correct
