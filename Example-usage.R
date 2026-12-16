# ====================================================================
# Supported combinations (paper, dataset)  -- 23 keys / 9 sources
# --------------------------------------------------------------------
# Willwerscheid et al. 2024 - wOBA (ebnm)
#   get_data("Willwerscheid", "wOBA_normal" | "wOBA_unimodal" | "wOBA_npmle")
# Koenker et al. (REBayes; needs Rmosek)
#   get_data("Koenker", "Norberg" | "Flies")
# Narasimhan et al. 2020 (deconvolveR)
#   get_data("Narasimhan", "Surgery" | "Shakespeare")
# Gu & Koenker - Bayesball (REBayes)
#   get_data("Gu", "baseball")
# Baek & Park 2022 - species richness (zero-truncated Poisson)
#   get_data("Baek", "brainvessel" | "hardcandy" | "deathnotice" |
#                    "traffic" | "microbial" | "shakespeare")
# Jana et al. - hockey (Poisson minimum distance)
#   get_data("Jana", "hockey_npmle" | "hockey_hellinger" | "hockey_chisquare")
# You 2026 - Project STAR (AER; REBayes for the NPMLE)
#   get_data("You", "STAR_gaussian" | "STAR_npmle")
# Wang et al. 2024 - neural-g (neuralG, reticulate, torch)
#   get_data("Wang", "arizona" | "framingham")
# Dicker & Zhao 2016 - Golub leukemia (golubEsets, REBayes)
#   get_data("DickerZhao", "golub_all" | "golub_aml")
# ====================================================================

remotes::install_github("kchen1031/EBC-Check")
library(ebcalibration)

bundle <- get_data("Willwerscheid", "wOBA_normal")
bundle$theory   # which results of the paper cover this case
bundle$notes    # data and model caveats

## The refitted test: fit_prior is rerun on every reference dataset.
result <- eb_calibration_check(
  X_obs              = bundle$X_obs,
  fit_prior          = bundle$fit_prior,
  likelihood_sampler = bundle$likelihood_sampler,
  feature_transform  = bundle$feature_transform,
  B = 199, K = 5, cores = 10, seed = 123
)
print(result)
plot(result)

## The hockey data are scraped from hockey-reference.com. To reuse a saved
## copy instead (columns Player, goals_2017_18, goals_2018_19):
## options(ebcalibration.hockey_dat = readRDS("hockey.rds"))
