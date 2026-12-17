# =============================================================================
# Author: Martina Otavova
# Updated: 17/12/2026
#
# Projects cardiovascular (CVD) mortality to 2100 under the five Shared
# Socioeconomic Pathways (SSP1-SSP5) for 188 countries, by sex and 5-year
# age group.
#
# Model: one linear mixed-effects model per age group for the log CVD share
# of all-cause deaths, fitted on observed data 1990-2023 (2020-2022 excluded).
# Covariates: education, urbanisation, GDP, total fertility rate (TFR),
# metabolic and behavioural risk factors, sex and a natural spline on year;
# random effects for UN M49 sub-region and country. All 188 countries are
# fitted in one model. Projected shares are capped at 0.85.
#
# CVD deaths = projected CVD share x projected all-cause deaths.
#
# Inputs (Data/):
#   cardio.rds                   observed CVD and all-cause deaths, 1990-2023
#   pop.rds                      population by SSP
#   edu_gdp_urban.rds            education, GDP and urbanisation by SSP
#   tfr.rds                      total fertility rate by SSP (history from UN WPP 2024)
#   ihme_risk_factors_SSP1-5.rds projected risk factors, one file per SSP
#                                (from ihme_risk_factors.rds by RiskFactors_split_by_ssp.R)
#   ProjDeaths_2025_shifted.rds  projected all-cause deaths by SSP (Samir KC)
#
# Outputs (Results/FinalOutput/):
#   proj_spline.rds        projected CVD shares and deaths, 5-year grid 2030-2100
#   proj_share_annual.rds  projected CVD shares, every year 2024-2100
#   obs_and_proj.rds       observed 1990-2023 and projected series combined
#
# =============================================================================

.libPaths(c("/home/otavova/R/library"))  # point R at the project-specific package library

required_packages <- c("dplyr", "tidyr", "zoo", "lme4", "lmerTest", "countrycode")  # splines ships with base R, no install needed
missing_packages <- setdiff(required_packages, rownames(installed.packages()))       # figure out which of those aren't installed yet
if (length(missing_packages) > 0) install.packages(missing_packages)                   # download and install anything missing

library(dplyr)       # data wrangling (mutate, filter, joins, group_by, etc.)
library(tidyr)        # tidying helpers (not directly used below but loaded for the pipeline)
library(zoo)           # na.approx() for linear interpolation of missing population values
library(lme4)            # lmer() mixed-effects model fitting
library(lmerTest)         # adds p-values/df to lmer models (loaded for downstream inspection)
library(countrycode)       # ISO3 <-> UN region/subregion lookups
library(splines)             # ns() natural cubic spline basis for the year trend

# -----------------------------------------------------------------------------
# 1) PATHWAYS AND CONSTANTS
# -----------------------------------------------------------------------------

input_dir  <- "/home/otavova/Healthy-SSPs/SSPs_CVD_mortality/Data"                # where all source .rds/.rda/.csv files live
output_dir <- "/home/otavova/Healthy-SSPs/SSPs_CVD_mortality/Results/FinalOutput" # final production output: proj_spline.rds + obs_and_proj.rds + proj_share_annual.rds

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)  # create output_dir if it doesn't exist yet (silently)

eps <- 1e-12                                    # small constant used to keep ratios/rates away from exactly 0
covid_years <- c(2020, 2021, 2022)               # years excluded from model fitting (COVID-distorted mortality)
spline_df <- 3                                    # degrees of freedom for the natural spline on year
spline_term <- paste0("ns(year_c, df = ", spline_df, ")")  # build the spline formula term as a string, e.g. "ns(year_c, df = 3)"

risk_factor_cols <- c( "smoking", "fpg", "sbp", "ldl", "sodium", "albuminuria", "ckd5")

# The SSP input data differ slightly between scenarios in the most recent
# historical years (mainly 2015-2023), so the historical covariates (education,
# urbanisation, GDP, TFR) and risk factors are always taken from SSP2 -- for
# fitting and for the 2023 starting point of the projections (as in the risk
# factor projections, SSPs_IHME_risk_factors/Transcript/Final_17102026/).
reference_scenario <- "SSP2"  # candidate risk-factor covariates, availability varies by age group

# edu is NA for ages 0-4, 5-9, and 10-14 (no meaningful "years of education
# attained" statistic exists that young) -- not required globally; each age
# group's own required-column list and model formula add edu_z back in only
# when the age is 15+ (see chapters 4/5 below).
age_young <- c("0-4", "5-9", "10-14")

base_required_cols <- c(              # columns that must be non-NA for a row to be usable when FITTING the model
  "log_ratio_cardio", "death", "allcause_death",
  "gdp", "urban", "tfr",
  "sex", "iso3", "region", "pop"
)

proj_base_required_cols <- c(         # columns that must be non-NA for a row to be usable when PROJECTING
  "pop", "gdp", "urban", "tfr",
  "allcause_deaths_projdeaths", "region"   # swapped from "mx_allcause" -- see header
)

standardize_value <- function(x, mean_x, sd_x) {   # z-score using externally supplied mean/sd (per age group, so train and projection share one scale)
  ifelse(is.na(sd_x) | sd_x == 0, NA_real_, (x - mean_x) / sd_x)   # NA where the covariate has no variation (e.g. a risk factor absent at that age)
}

# Region random effect: UN M49 sub-regions (changed from the World Bank
# regions on 21/10/2026), the same grouping as in the risk factor models
# (SSPs_IHME_risk_factors/Transcript/Final_17102026/00_functions.R); Taiwan,
# which has no M49 entry, is assigned to Eastern Asia. 17 sub-regions among
# the 188 projected countries. World Bank regions remain available for
# regional reporting (Transcript/WorldBankClassification.R).
make_un_subregion <- function(iso3) {
  region <- countrycode(iso3, origin = "iso3c", destination = "un.regionsub.name", warn = FALSE)
  if_else(iso3 == "TWN", "Eastern Asia", region)
}

# -----------------------------------------------------------------------------
# 2) UPLOAD DATA
# -----------------------------------------------------------------------------
cardio <- readRDS(file.path(input_dir, "cardio.rds"))  # observed CVD & all-cause deaths by country/age/sex/year (WPP-based)

pop <- readRDS(file.path(input_dir, "pop.rds")) %>%   # population by scenario/country/age/sex/year (already interpolated across years upstream)
  group_by(scenario, iso3, age, sex) %>%                      # interpolate any remaining gaps within each country/age/sex/scenario series
  arrange(year, .by_group = TRUE) %>%                          # make sure years are in order before interpolating
  mutate(
    pop = ifelse(pop == 0, NA_real_, pop),    # treat a literal 0 population as missing, not a real value
    pop = na.approx(pop, na.rm = FALSE),        # linearly interpolate across the missing (NA) years
    pop = ifelse(is.na(pop), 0.001, pop)          # anything still NA (e.g. leading/trailing gaps) gets a tiny floor instead of NA
  ) %>%
  ungroup()                                          # drop the grouping, back to a plain data frame

covariates <- readRDS(file.path(input_dir, "edu_gdp_urban.rds"))  # education/urbanization/GDP by scenario/country/age/sex/year


tfr <- readRDS(file.path(input_dir, "tfr.rds")) %>% select(-name)  # total fertility rate by scenario/country/year; drop the country-name column, iso3 is enough

mx_proj <- readRDS(file.path(input_dir, "ProjDeaths_2025_shifted.rds")) %>%  # SWAPPED from ltable_mx.rds -- crude death COUNTS, already year-shifted +5
  mutate(iso3 = as.character(iso3), age = as.character(age)) %>%
  transmute(scenario, iso3, age, sex, year,
           allcause_deaths_projdeaths = deaths * 1000 / 5)   # thousands -> head count, 5-year-period total -> annual


# Risk factor projections are stored as one file per SSP (each below GitHub's
# 100 MB limit; made by RiskFactors_split_by_ssp.R). Read all five and combine.
rf_files <- file.path(input_dir, paste0("ihme_risk_factors_SSP", 1:5, ".rds"))
missing_rf <- rf_files[!file.exists(rf_files)]
if (length(missing_rf) > 0) stop("Missing risk factor file(s): ", paste(basename(missing_rf), collapse = ", "),
                                 ". Run Transcript/CVD_Projection/RiskFactors_split_by_ssp.R first.")
risk_factors <- bind_rows(lapply(rf_files, readRDS)) %>%
  arrange(iso3, sex, age, scenario, year)                                      # same row order as the full file
stopifnot(setequal(unique(risk_factors$scenario), paste0("SSP", 1:5)))
risk_factors <- risk_factors %>%
  select(iso3, age, sex, year, scenario, all_of(risk_factor_cols))            # keep only the identifying columns + the 8 candidate risk factors


rf_hist <- risk_factors %>%          # the historical (observed-period) slice of risk factors, used when fitting the model
  filter(scenario == reference_scenario) %>%      # historical risk factors (identical across scenarios in the risk factor file)
  select(-scenario)                     # scenario is no longer needed once we've filtered to one

# -----------------------------------------------------------------------------
# 3) MODIFY DATA FOR FITTING THE MODEL
# -----------------------------------------------------------------------------

obs_base <- cardio %>%                                                     # start from observed CVD/all-cause deaths
  mutate(scenario = reference_scenario) %>%                                  # historical covariates taken from the SSP2 history
  left_join(covariates, by = c("scenario", "iso3", "age", "sex", "year")) %>%  # attach education/urbanization/GDP
  left_join(tfr, by = c("scenario", "iso3", "year")) %>%                       # attach total fertility rate
  left_join(rf_hist, by = c("iso3", "age", "sex", "year")) %>%                  # attach historical risk factors (bmi, smoking, etc.)
  mutate(
    pop = pmax(pop, 0.001),                                    # floor population at a tiny positive value to avoid division/log issues
    gdp = pmax(gdp, 1),                                          # floor GDP at 1 so log(gdp) below is always defined
    year_c = year - 1990,                                          # center year at 1990 for numerical stability in the model
    region = make_un_subregion(iso3),                                # derive UN subregion from ISO3 for the random-effects grouping
    ratio_cardio = death / allcause_death,                             # share of all-cause deaths that are cardiovascular
    ratio_cardio = pmin(pmax(ratio_cardio, eps), 1 - eps),               # clamp the ratio strictly inside (0, 1) so log() is defined
    log_ratio_cardio = log(ratio_cardio)                                   # the actual outcome variable the model predicts
  ) %>%
  filter(!year %in% covid_years)     # drop COVID years, their mortality patterns would distort the fitted trend

obs_complete <- obs_base %>%                                          # restrict to rows with everything the model needs
  filter(complete.cases(across(all_of(base_required_cols)))) %>%       # drop any row missing a required covariate/outcome
  mutate(
    sex = factor(sex),          # convert to factor for use as a categorical fixed effect
    iso3 = factor(iso3),          # convert to factor; its levels define which countries the model "knows"
    region = factor(region),        # convert to factor; used for the nested random effect
    log_gdp = log(gdp)                # log-transform GDP (already floored at 1 above, so this is always finite)
  )

# Standardisation parameters are computed SEPARATELY FOR EACH AGE GROUP (each
# age group is fitted as its own model), so a z-score of 1 is one SD of that
# covariate within the age group -- e.g. kidney prevalence among children
# varies on a scale ~10,000 times smaller than among adults.
std_full <- obs_complete %>%
  group_by(age) %>%                                                                            # compute mean/sd of every covariate across the FULL fitting sample
  summarise(                                                                                              # these standardization parameters get reused for projection too, so train/projection share one scale
    edu_mean = mean(edu, na.rm = TRUE), edu_sd = sd(edu, na.rm = TRUE),
    urban_mean = mean(urban, na.rm = TRUE), urban_sd = sd(urban, na.rm = TRUE),
    log_gdp_mean = mean(log_gdp, na.rm = TRUE), log_gdp_sd = sd(log_gdp, na.rm = TRUE),
    tfr_mean = mean(tfr, na.rm = TRUE), tfr_sd = sd(tfr, na.rm = TRUE),
    smoking_mean = mean(smoking, na.rm = TRUE), smoking_sd = sd(smoking, na.rm = TRUE),
    fpg_mean = mean(fpg, na.rm = TRUE), fpg_sd = sd(fpg, na.rm = TRUE),
    sbp_mean = mean(sbp, na.rm = TRUE), sbp_sd = sd(sbp, na.rm = TRUE),
    ldl_mean = mean(ldl, na.rm = TRUE), ldl_sd = sd(ldl, na.rm = TRUE),
    sodium_mean = mean(sodium, na.rm = TRUE), sodium_sd = sd(sodium, na.rm = TRUE),
    albuminuria_mean = mean(albuminuria, na.rm = TRUE), albuminuria_sd = sd(albuminuria, na.rm = TRUE),
    ckd5_mean = mean(ckd5, na.rm = TRUE), ckd5_sd = sd(ckd5, na.rm = TRUE),
    .groups = "drop"
  )

obs_model_full <- obs_complete %>%
  left_join(std_full, by = "age") %>%                                                                  # per-age mean/sd                                                                  # add the standardized (z-scored) version of every covariate
  mutate(
    edu_z = standardize_value(edu, edu_mean, edu_sd),
    urban_z = standardize_value(urban, urban_mean, urban_sd),
    gdp_z = standardize_value(log_gdp, log_gdp_mean, log_gdp_sd),
    tfr_z = standardize_value(tfr, tfr_mean, tfr_sd),
    smoking_z = standardize_value(smoking, smoking_mean, smoking_sd),
    fpg_z = standardize_value(fpg, fpg_mean, fpg_sd),
    sbp_z = standardize_value(sbp, sbp_mean, sbp_sd),
    ldl_z = standardize_value(ldl, ldl_mean, ldl_sd),
    sodium_z = standardize_value(sodium, sodium_mean, sodium_sd),
    albuminuria_z = standardize_value(albuminuria, albuminuria_mean, albuminuria_sd),
    ckd5_z = standardize_value(ckd5, ckd5_mean, ckd5_sd)
  )

# -----------------------------------------------------------------------------
# 4) FIT THE MODEL
# -----------------------------------------------------------------------------
fit_age_model <- function(obs_age, age_label) {   # fit one age group's mixed model + carry forward its last residual per country/sex
  age_rfs <- risk_factor_cols[vapply(                # which of the 8 candidate risk factors actually have data for this age
    obs_age %>% select(all_of(risk_factor_cols)),
    function(column) any(!is.na(column)),
    logical(1)
  )]

  is_adult <- !(age_label %in% age_young)                            # edu_z only enters the model/completeness check for ages 15+
  required_cols <- c(base_required_cols, age_rfs, if (is_adult) "edu")  # this age's full set of required (non-NA) columns
  obs_age <- obs_age %>% filter(complete.cases(across(all_of(required_cols))))  # rows usable for fitting this age's model

  if (nrow(obs_age) == 0) {                    # if nothing survives the completeness filter, skip fitting entirely
    return(tibble(model = list(NULL), age_rfs = list(character()), resid = list(tibble())))
  }

  age_rfs_z <- if (length(age_rfs) > 0) paste0(age_rfs, "_z") else character()  # guard against the empty-vector paste0() pitfall (paste0(character(0), "_z") yields a stray "_z", not character(0))
  formula_terms <- c(                             # assemble the right-hand side of the model formula
    if (is_adult) "edu_z", "urban_z", "gdp_z", "tfr_z",
    age_rfs_z,
    "urban_z:gdp_z", "sex", spline_term
  )
  model_formula <- as.formula(paste(                # build the full lmer formula, fixed + random effects
    "log_ratio_cardio ~", paste(formula_terms, collapse = " + "),
    "+ (1 | region / iso3) + (0 + year_c | iso3)"     # country nested in region intercept, plus per-country year slope
  ))

  fitted_model <- lmer(                    # fit the mixed-effects model for this age group
    model_formula,
    data = obs_age,
    REML = FALSE,                            # use ML (not REML) so nested models remain comparable
    control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))  # more robust optimizer settings for convergence
  )

  residuals_by_group <- obs_age %>%                       # each country/sex's most recent residual, to carry forward into projections
    mutate(
      fitted_lmer = predict(fitted_model, newdata = obs_age,       # in-sample fitted values including random effects up to country level
                            re.form = ~ (1 | region / iso3), allow.new.levels = TRUE),
      resid_lmer = log_ratio_cardio - fitted_lmer                    # residual = observed minus fitted, on the log-ratio scale
    ) %>%
    group_by(iso3, sex) %>%                                     # one residual trajectory per country x sex
    arrange(year, .by_group = TRUE) %>%                           # order by year so "last" below is the most recent
    summarise(last_resid = last(resid_lmer), last_train_year = max(year), .groups = "drop") %>%
    mutate(age = age_label)      # tag with the age group (this is a nested tibble, not the top-level group_modify output)

  tibble(model = list(fitted_model), age_rfs = list(age_rfs), resid = list(residuals_by_group))
}

models_by_age <- obs_model_full %>%     # fit one mixed model per age group, since available risk factors differ by age
  group_by(age) %>%                       # split the data by age group
  group_modify(~ fit_age_model(.x, unique(.y$age))) %>%   # .x = this age's slice, .y$age = its label
  ungroup()   # drop the grouping, models_by_age is now one row per age group

# -----------------------------------------------------------------------------
# 5) RUN PROJECTIONS
# -----------------------------------------------------------------------------

proj_iso3 <- unique(obs_complete$iso3)   # only project for countries that had usable data when fitting

proj_frame_base <- pop %>%                                    # start from interpolated population (annual, not just every 5 years)
  filter(year > 2023, iso3 %in% proj_iso3) %>%                   # future years only, restricted to countries in the fitting sample
  mutate(
    pop = pop * 1000,             # pop.rds stores population in thousands; convert to actual head-count units
    pop = pmax(pop, 0.001)          # floor again after rescaling, just in case
  ) %>%
  left_join(covariates, by = c("scenario", "iso3", "age", "sex", "year")) %>%   # attach projected education/urbanization/GDP
  left_join(tfr, by = c("scenario", "iso3", "year")) %>%                        # attach projected fertility rate
  left_join(mx_proj, by = c("scenario", "iso3", "age", "sex", "year")) %>%       # attach ProjDeaths_2025_shifted's crude all-cause death counts (only present every 5 years, on its own grid)
  left_join(risk_factors, by = c("scenario", "iso3", "age", "sex", "year")) %>%   # attach projected risk factors, all 5 SSPs
  left_join(std_full, by = "age") %>%                                              # per-age mean/sd from the fitting sample
  mutate(
    gdp = pmax(gdp, 1),                                          # floor GDP again so log_gdp below is always defined
    on_mx_grid = !is.na(allcause_deaths_projdeaths),                 # TRUE only for years actually present in ProjDeaths_2025_shifted's 5-year grid (before the zero-check below)
    allcause_deaths_projdeaths = ifelse(allcause_deaths_projdeaths == 0, NA_real_, allcause_deaths_projdeaths),  # treat a literal 0 as missing, not real (defensive -- shouldn't occur, the source year==2100 artifact was already dropped before shifting)
    year_c = year - 1990,                                              # same centering used when fitting
    region = make_un_subregion(iso3),                                    # same region derivation used when fitting
    log_gdp = log(gdp),                                                    # same log-GDP transform used when fitting
    edu_z = standardize_value(edu, edu_mean, edu_sd),          # standardize using the SAME mean/sd as the fitting sample
    urban_z = standardize_value(urban, urban_mean, urban_sd),
    gdp_z = standardize_value(log_gdp, log_gdp_mean, log_gdp_sd),
    tfr_z = standardize_value(tfr, tfr_mean, tfr_sd),
    smoking_z = standardize_value(smoking, smoking_mean, smoking_sd),
    fpg_z = standardize_value(fpg, fpg_mean, fpg_sd),
    sbp_z = standardize_value(sbp, sbp_mean, sbp_sd),
    ldl_z = standardize_value(ldl, ldl_mean, ldl_sd),
    sodium_z = standardize_value(sodium, sodium_mean, sodium_sd),
    albuminuria_z = standardize_value(albuminuria, albuminuria_mean, albuminuria_sd),
    ckd5_z = standardize_value(ckd5, ckd5_mean, ckd5_sd)
  )

proj_spline <- proj_frame_base %>%      # generate the actual projected cardiovascular death counts
  group_by(age) %>%                       # process one age group at a time, matching that age's fitted model
  group_modify(~ {                          # .x = this age's projection rows, .y = the age-group key
    age_label <- unique(.y$age)                # this iteration's age label
    model_row <- models_by_age %>% filter(age == age_label)   # look up the model fitted for this age group

    if (nrow(model_row) == 0L || is.null(model_row$model[[1]])) {  # if no model was fit for this age (e.g. no data), skip it
      return(tibble())
    }

    age_rfs <- model_row$age_rfs[[1]]                                          # risk factors this age's model actually uses
    is_adult <- !(age_label %in% age_young)                                    # edu wasn't a predictor for this age's model if it's young -- don't require it here either
    required_cols <- setdiff(c(proj_base_required_cols, age_rfs, if (is_adult) "edu"), "allcause_deaths_projdeaths")  # completeness check excludes allcause_deaths_projdeaths on purpose, so years without the 5-year deaths grid aren't dropped entirely

    proj_age <- .x %>%
      filter(complete.cases(across(all_of(required_cols)))) %>%   # keep only rows with all OTHER required covariates present
      mutate(
        sex = factor(sex, levels = levels(obs_complete$sex)),        # align factor levels with the ones the model was trained on
        iso3 = factor(iso3, levels = levels(obs_complete$iso3)),        # unseen countries become NA rather than new factor levels
        region = factor(region, levels = levels(obs_complete$region))
      ) %>%
      filter(!is.na(sex), !is.na(iso3), !is.na(region))    # drop anything that fell outside the trained factor levels

    if (nrow(proj_age) == 0L) {    # nothing left to project for this age group
      return(tibble())
    }

    fitted_model <- model_row$model[[1]]     # the lmer model fitted for this age group
    proj_age <- proj_age %>%
      mutate(
        pred_log_m_cardio_base = predict(       # model's baseline prediction (fixed effects + region/country intercepts)
          fitted_model,
          newdata = proj_age,
          re.form = ~ (1 | region / iso3),          # deliberately excludes the per-country year-slope random effect here
          allow.new.levels = TRUE                     # allow country/region levels the model hasn't seen without erroring
        )
      )

    residuals_by_group <- model_row$resid[[1]]     # per-country/sex last observed residual + last observed year, from step 4

    proj_age %>%
      left_join(residuals_by_group, by = c("iso3", "sex")) %>%    # attach each country/sex's carried-forward residual
      mutate(
        last_resid = coalesce(last_resid, 0),                 # countries with no fitted residual (new/unseen) get zero offset
        last_train_year = coalesce(last_train_year, 2023L),      # and default to anchoring at the last historical year
        years_ahead = year - last_train_year,                      # how far this projection year is from the anchor year
        resid_damped = last_resid * exp(-0.05 * years_ahead),         # exponentially decay the carried-forward residual over time
        pred_log_ratio = pred_log_m_cardio_base + resid_damped,         # final predicted log cardio-share, baseline + decayed residual
        pred_ratio_cardio = pmin(pmax(exp(pred_log_ratio), eps), 0.85),   # back-transform and clamp the share into a plausible (eps, 0.85) range
        pred_allcause_deaths = allcause_deaths_projdeaths,                   # taken DIRECTLY from ProjDeaths_2025_shifted -- no mx x pop
        pred_cardio_deaths = pred_ratio_cardio * pred_allcause_deaths,        # inherits that same NA when all-cause deaths are unknown
        pred_allcause_deaths = ifelse(on_mx_grid, coalesce(pred_allcause_deaths, 0), pred_allcause_deaths),  # on-grid + literal-0 means 0 deaths, not a missing row; off-grid years stay NA and get dropped below, unchanged from before
        pred_cardio_deaths = ifelse(on_mx_grid, coalesce(pred_cardio_deaths, 0), pred_cardio_deaths)
      ) %>%
      select(scenario, iso3, sex, year, pop, pred_ratio_cardio, pred_cardio_deaths, pred_allcause_deaths)  # keep only the columns needed downstream
  }) %>%
  ungroup()   # drop the grouping, proj_spline is now one row per scenario/country/sex/age/year


# Annual CVD share (2024-2100) for every country/age/sex, kept BEFORE the
# complete-cases filter below: the share is projected every year, but
# all-cause deaths (and so deaths) exist only on ProjDeaths' 5-year grid, so
# the off-grid years are dropped from proj_spline. Saved as
# proj_share_annual.rds in chapter 6.
proj_share_annual <- proj_spline %>%
  filter(!is.na(pred_ratio_cardio)) %>%
  select(scenario, iso3, age, sex, year, pop, pred_ratio_cardio)

proj_spline <- proj_spline[complete.cases(proj_spline),]   # drop rows still missing anything (e.g. an unresolved covariate) -- the allcause_deaths_projdeaths-driven gap is now filled with 0 above, so it no longer causes rows to be dropped

head(proj_spline)   # quick sanity check of the final projection frame

# -----------------------------------------------------------------------------
# 6) SAVE OUTCOME PROJECTION IN RESULTS
# -----------------------------------------------------------------------------
saveRDS(proj_spline, file.path(output_dir, "proj_spline.rds"))   # persist the final projection to disk

proj_share_annual <- proj_share_annual %>%       # annual CVD share 2024-2100, all 188 countries, by age and sex
  mutate(iso3 = as.character(iso3), sex = as.character(sex), pred_ratio_cardio = as.numeric(pred_ratio_cardio))
saveRDS(proj_share_annual, file.path(output_dir, "proj_share_annual.rds"))

# -----------------------------------------------------------------------------
# 7) SAVE COMBINED OBSERVED + PROJECTED SERIES
# -----------------------------------------------------------------------------

observed_series <- cardio %>%                                       # raw historical data (1990-2023), independent of the model's completeness filters
  mutate(
    scenario = "historical",             # historical years are pre-SSP-divergence, so tag them as their own pseudo-scenario
    iso3 = as.character(iso3),           # match the type used in the projected block below
    sex = as.character(sex),               # match the type used in the projected block below
    cardio_deaths = death,                   # rename to the shared output column name
    allcause_deaths = allcause_death,          # rename to the shared output column name
    cardio_share = share                         # cardio.rds already carries the observed cardio/all-cause share
  ) %>%
  select(scenario, iso3, age, sex, year, pop, cardio_deaths, allcause_deaths, cardio_share)

projected_series <- proj_spline %>%                                  # model-based projections (2024-2100)
  mutate(
    iso3 = as.character(iso3),         # proj_spline's iso3 is a factor; match observed_series's character type
    sex = as.character(sex),             # proj_spline's sex is a factor; match observed_series's character type
    cardio_deaths = pred_cardio_deaths,      # rename to the shared output column name
    allcause_deaths = pred_allcause_deaths,    # rename to the shared output column name
    cardio_share = pred_ratio_cardio             # rename to the shared output column name
  ) %>%
  select(scenario, iso3, age, sex, year, pop, cardio_deaths, allcause_deaths, cardio_share)

obs_and_proj <- bind_rows(observed_series, projected_series)   # stack historical rows on top of projected rows into one long table

saveRDS(obs_and_proj, file.path(output_dir, "obs_and_proj.rds"))   # persist the combined observed + projected series to disk

cat("\nDone. Countries projected:", n_distinct(proj_spline$iso3), "| output written to:", output_dir, "\n")
