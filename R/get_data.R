#' Get a dataset with its refitting routine, samplers and feature transform
#'
#' Returns everything [eb_calibration_check()] needs to run the refitted test
#' on one dataset and empirical Bayes method from the literature. The fitting
#' routine is returned as `fit_prior`, a function that refits the prior to any
#' dataset of the same size, so that every reference dataset is refitted the
#' same way as the observed one (Algorithm 1).
#'
#' @section Unit-specific nuisance values:
#' Known per-unit values (standard errors, exposures, trial counts, strata) are
#' held fixed by position: the i-th unit of every dataset, observed or
#' simulated, uses the i-th observed value. The samplers therefore require
#' `length(theta) == length(X_obs)` (or `nrow`). Where such values exist, the
#' feature transform appends them to the data, so that the energy distance
#' compares the augmented vectors \eqn{(X_i, \nu_i)} (Supplement, Remark S4).
#'
#' @section Theory:
#' Element `theory` states which results of the paper cover the case.
#' Theorem 2 (consistency) covers every case whose routine converges under the
#' model and under the alternative. Theorem 1 (validity) is verified only for
#' parametric Z-estimators at interior points and for the grid NPMLE with all
#' true weights positive; for the general NPMLE and neural-g, the size of the
#' test is supported by simulation only.
#'
#' @param paper Character string identifying the paper (see Details).
#' @param dataset Character string identifying the dataset within the paper.
#'
#' @return A list with elements
#' \describe{
#'   \item{data}{The observed data.}
#'   \item{X_obs}{Observed data on the natural scale (vector or matrix).}
#'   \item{fit_prior}{`function(x)`: refits the prior to `x` and returns a prior
#'     sampler `function(n)`, or a list with `prior_sampler` and
#'     `likelihood_sampler` when the likelihood has estimated parameters.}
#'   \item{likelihood_sampler}{`function(theta)`: one observation per latent
#'     value, on the natural scale, under the likelihood fitted to `X_obs`.}
#'   \item{feature_transform}{`function(x)`: scale on which the energy
#'     distance is computed.}
#'   \item{prior_sampler, G_hat}{The prior fitted to `X_obs` (for plots and
#'     inspection; the test itself uses `fit_prior`).}
#'   \item{theory}{Which of the paper's results apply.}
#'   \item{notes}{Data and model caveats.}
#' }
#'
#' @details Supported combinations:
#' \preformatted{
#'   get_data("Willwerscheid", "wOBA_normal" | "wOBA_unimodal" | "wOBA_npmle")
#'   get_data("Koenker", "Norberg" | "Flies")
#'   get_data("Narasimhan", "Surgery" | "Shakespeare")
#'   get_data("Gu", "baseball")
#'   get_data("Baek", "brainvessel" | "hardcandy" | "deathnotice" | "traffic" |
#'                    "microbial" | "shakespeare")
#'   get_data("Jana", "hockey_npmle" | "hockey_hellinger" | "hockey_chisquare")
#'   get_data("You", "STAR_gaussian" | "STAR_npmle")
#'   get_data("Wang", "arizona" | "framingham")
#'   get_data("DickerZhao", "golub_all" | "golub_aml")
#' }
#'
#' @examples
#' \dontrun{
#' b <- get_data("Willwerscheid", "wOBA_normal")
#' res <- eb_calibration_check(
#'   X_obs              = b$X_obs,
#'   fit_prior          = b$fit_prior,
#'   likelihood_sampler = b$likelihood_sampler,
#'   feature_transform  = b$feature_transform,
#'   B = 199, seed = 1)
#' print(res)
#' b$theory
#' }
#'
#' @export
get_data <- function(paper, dataset) {

  key <- paste0(tolower(trimws(paper)), "_", tolower(trimws(dataset)))

  # ------------------------------------------------------------------
  # Willwerscheid et al. 2024 - wOBA (ebnm)
  #   x_i | theta_i ~ N(theta_i, s_i^2), theta_i ~ G, s_i known.
  #   normal / unimodal: ebnm(..., mode = "estimate"); npmle: ebnm npmle.
  # ------------------------------------------------------------------
  if (key %in% c("willwerscheid_woba_normal", "willwerscheid_woba_unimodal",
                 "willwerscheid_woba_npmle")) {
    .need("ebnm")
    wOBA   <- .load_data("wOBA", "ebnm")
    family <- sub("^willwerscheid_woba_", "", key)
    return(.bundle(
      data = wOBA, X_obs = wOBA$x,
      fit_prior          = .fit_ebnm(wOBA$s, family),
      likelihood_sampler = .lik_normal(wOBA$s),
      feature_transform  = .feat_append(log_s = log(wOBA$s)),
      theory = switch(family, normal = .TH$lemmaZ_hetero,
                      unimodal = .TH$grid_boundary, npmle = .TH$npmle),
      notes = "s_i are held fixed by position and appended to the features."))
  }

  # ------------------------------------------------------------------
  # Koenker et al. - Norberg life insurance (REBayes::Pmix)
  #   Death_i | theta_i ~ Poisson(theta_i * e_i), theta_i ~ G,
  #   e_i = Exposure_i / 344.
  # ------------------------------------------------------------------
  if (key == "koenker_norberg") {
    .need("REBayes")
    Norberg <- .load_data("Norberg", "REBayes")
    e_obs   <- Norberg$Exposure / 344
    return(.bundle(
      data = Norberg, X_obs = Norberg$Death,
      fit_prior          = .fit_pmix(e_obs),
      likelihood_sampler = .lik_pois_exposure(e_obs),
      feature_transform  = .feat_norberg(e_obs),
      theory = paste(.TH$npmle, .TH$discrete),
      notes = c("Exposure enters Pmix as 'exposure'. (The previous version passed it as 'v', which is the support grid.)",
                "Exposures are held fixed by position; features are (log exposure, log1p count).")))
  }

  # ------------------------------------------------------------------
  # Koenker & Gu (2017) - Medfly survival (REBayes::Weibullmix)
  #   T_i | v_i ~ Weibull(shape alpha_s, scale exp(-v_i / alpha_s)),
  #   v_i ~ G_s, separately for each sex s, with the shapes fixed at the
  #   values of Koenker & Gu (2017, JSS, medfly example):
  #   alpha = 2.793 (female = 0), 2.909 (female = 1). The units are the
  #   1,203,646 flies (rows of `flies` weighted by `num`); sex is held fixed
  #   by position.
  # ------------------------------------------------------------------
  if (key == "koenker_flies") {
    .need("REBayes")
    flies <- .load_data("flies", "REBayes")
    agg   <- stats::aggregate(num ~ age + female, data = flies, FUN = sum)
    t_obs <- rep(agg$age, agg$num)
    sex   <- rep(agg$female, agg$num)
    alpha <- c("0" = 2.793, "1" = 2.909)
    return(.bundle(
      data = flies, X_obs = t_obs,
      fit_prior          = .fit_weibull_sex(sex, alpha),
      likelihood_sampler = .lik_weibull_days(sex, alpha),
      ## (age, sex) coded on one line: ages are below 200, so age + 1000 * female
      ## is a one-to-one map of the pair, and the 1-D energy distance (sorting,
      ## O(n log n)) applies to n = 1.2 million.
      feature_transform  = .feat_age_sex(sex),
      theory = .TH$npmle,
      notes = c("alpha is not identified jointly with a nonparametric G (the profile likelihood increases without bound as each Weibull component concentrates), so it is fixed at Koenker & Gu's values.",
                "Ages are day midpoints k + 0.5 (k >= 1); simulated ages are recorded as floor(T) + 0.5, with deaths before day 1 counted in day 1. Check this against Carey et al. (1992).",
                "Weibullmix uses the density at the recorded midpoint, an approximation to the interval-grouped likelihood.")))
  }

  # ------------------------------------------------------------------
  # Narasimhan et al. 2020 - Surgery (deconvolveR, Binomial)
  #   s_i | theta_i ~ Binomial(n_i, theta_i), theta_i ~ G.
  # ------------------------------------------------------------------
  if (key == "narasimhan_surgery") {
    .need("deconvolveR")
    surg <- .load_data("surg", "deconvolveR")
    return(.bundle(
      data = surg, X_obs = surg$s,
      fit_prior          = .fit_deconv_binom(surg$n, tau = seq(0.01, 0.99, length.out = 200)),
      likelihood_sampler = .lik_binom(surg$n),
      feature_transform  = .feat_binom(surg$n),
      theory = paste(.TH$penalized, .TH$discrete),
      notes = "n_i held fixed by position; features are (asin sqrt(s/n), log n)."))
  }

  # ------------------------------------------------------------------
  # Narasimhan et al. 2020 - Shakespeare (deconvolveR, Poisson)
  #   Units are the distinct words used 1 to 100 times; x_i | theta_i ~
  #   Poisson(theta_i) restricted to 1 <= x_i <= 100.
  # ------------------------------------------------------------------
  if (key == "narasimhan_shakespeare") {
    .need("deconvolveR")
    bard  <- .load_data("bardWordCount", "deconvolveR")
    x_obs <- rep(seq_along(bard), times = bard)
    return(.bundle(
      data = bard, X_obs = x_obs,
      fit_prior          = .fit_deconv_pois(tau = exp(seq(-4, 4.5, 0.025)), n_max = length(bard)),
      likelihood_sampler = .lik_pois_trunc(1, length(bard)),
      feature_transform  = sqrt,
      theory = paste(.TH$penalized, .TH$discrete),
      notes = c("Simulated counts are restricted to 1..100, as the data are (words used more than 100 times are not in bardWordCount).",
                "deconv's Poisson likelihood is truncated at 0 but not at 100, so the fit is not exactly consistent for this sampling scheme (Proposition 3); the effect is confined to theta near or above 100.")))
  }

  # ------------------------------------------------------------------
  # Gu & Koenker - Bayesball, joint (mu, theta) NPMLE (REBayes::WGLVmix)
  #   muhat_j ~ N(mu_j, theta_j v2_j), S_j ~ theta_j chi2_{m_j - 1}/(m_j - 1).
  #   WGLVmix depends on the data only through (muhat_j, S_j, m_j, sum w), so
  #   a dataset (muhat*, S*) is refitted by rescaling each player's observed
  #   residual pattern to have weighted mean muhat*_j and weighted SS S*_j.
  # ------------------------------------------------------------------
  if (key == "gu_baseball") {
    .need("REBayes")
    bball <- .load_data("bball", "REBayes")
    bb <- bball[bball$AB > 10 & bball$pitcher == 0, , drop = FALSE]
    hs <- table(bb$id)
    bb <- bb[bb$id %in% names(hs)[hs >= 3], , drop = FALSE]
    y  <- asin(sqrt((bb$H + 0.25) / (bb$AB + 0.5)))
    w  <- 4 * bb$AB                                  # 1 / nu^2
    st <- .player_stats(y, bb$id, w)
    keep <- st$S > 0
    if (any(!keep)) {
      bb <- bb[bb$id %in% st$id[keep], , drop = FALSE]
      y  <- asin(sqrt((bb$H + 0.25) / (bb$AB + 0.5))); w <- 4 * bb$AB
      st <- .player_stats(y, bb$id, w)
    }
    X_obs <- cbind(muhat = st$muhat, S = st$S)
    return(.bundle(
      data = data.frame(id = st$id, muhat = st$muhat, S = st$S, m = st$m),
      X_obs = X_obs,
      fit_prior          = .fit_wglv(st, y, bb$id, w),
      likelihood_sampler = .lik_bball(st$v2, st$r),
      feature_transform  = .feat_bball(st$v2, st$r),
      theory = .TH$npmle,
      notes = c(sprintf("%d players with S = 0 dropped.", sum(!keep)),
                "Per-player v2 = 1/sum(w) and r = (m - 1)/2 are held fixed by position and appended to the features.")))
  }

  # ------------------------------------------------------------------
  # Baek & Park 2022 - species richness (zero-truncated Poisson NPMLE)
  # ------------------------------------------------------------------
  if (startsWith(key, "baek_")) {
    ds  <- sub("^baek_", "", key)
    reg <- .species_registry(ds)
    x_obs <- rep(reg$counts, times = reg$freqs)
    hi  <- if (ds == "shakespeare") max(reg$counts) else Inf
    return(.bundle(
      data = data.frame(count = reg$counts, freq = reg$freqs), X_obs = x_obs,
      fit_prior          = .fit_ztpois(),
      likelihood_sampler = .lik_pois_trunc(1, hi),
      feature_transform  = sqrt,
      theory = paste(.TH$grid_boundary, .TH$discrete),
      notes = c(if (is.finite(hi)) "Shakespeare counts are restricted to 1..100 (as in bardWordCount); the fitted likelihood is truncated at 0 only." else NULL,
                sprintf("n = %d units; the true number of species is stored as true_c.", length(x_obs))),
      extra = list(true_c = reg$true_c)))
  }

  # ------------------------------------------------------------------
  # Jana et al. - NHL goals, Poisson minimum-distance estimators
  #   y_i | theta_i ~ Poisson(theta_i), G fitted to 2017-18 goals.
  # ------------------------------------------------------------------
  if (key %in% c("jana_hockey_npmle", "jana_hockey_hellinger", "jana_hockey_chisquare")) {
    dat    <- .hockey_data()
    method <- sub("^jana_hockey_", "", key)
    return(.bundle(
      data = dat, X_obs = dat$goals_2017_18,
      fit_prior          = .fit_pois_mindist(method),
      likelihood_sampler = function(theta) stats::rpois(length(theta), theta),
      feature_transform  = sqrt,
      theory = paste(.TH$grid_boundary, .TH$discrete,
                     "All three divergences are Fisher consistent (zero at the true marginal)."),
      notes = "Pass a saved data frame with options(ebcalibration.hockey_dat = dat) to avoid re-scraping hockey-reference.com."))
  }

  # ------------------------------------------------------------------
  # You (2026) - Project STAR, independent subgroups
  #   theta_hat_ig | theta_ig ~ N(theta_ig, sigma2_ig), theta_ig ~ G_g,
  #   one prior per stratum g. Strata and sigma2 are held fixed by position.
  # ------------------------------------------------------------------
  if (key %in% c("you_star_gaussian", "you_star_npmle")) {
    .need("AER")
    if (key == "you_star_npmle") .need("REBayes")
    est <- .star_estimates()
    gaussian <- key == "you_star_gaussian"
    return(.bundle(
      data = est, X_obs = est$theta_hat,
      fit_prior          = if (gaussian) .fit_star_normal(est$stratum, est$sigma2)
      else .fit_star_npmle(est$stratum, est$sigma2),
      likelihood_sampler = .lik_normal(sqrt(est$sigma2)),
      feature_transform  = .feat_append(log_sigma2 = log(est$sigma2)),
      theory = if (gaussian) .TH$lemmaZ_hetero else .TH$npmle,
      notes = c("Each unit keeps its own stratum and sigma2 in every simulated dataset. (The previous version drew both at random, which does not match how the prior is refitted.)",
                "sigma2 is estimated from the two arms of each school-stratum cell (at least 2 pupils per arm) and treated as known.")))
  }

  # ------------------------------------------------------------------
  # Wang et al. 2024 (neural-g) - Arizona Medicare CABG length of stay
  #   y_i | lambda_i ~ Poisson(lambda_i), lambda_i ~ G.
  # ------------------------------------------------------------------
  if (key == "wang_arizona") {
    .need("COUNT"); .need("neuralG"); .need("reticulate")
    .py_require_torch()
    azdrg112 <- .load_data("azdrg112", "COUNT")
    return(.bundle(
      data = azdrg112, X_obs = as.numeric(azdrg112$los),
      fit_prior          = .fit_neuralg_pois(),
      likelihood_sampler = function(theta) stats::rpois(length(theta), theta),
      feature_transform  = function(x) x,
      theory = paste(.TH$neural, .TH$discrete),
      notes = c("neuralG spells the Poisson family 'Possion'.",
                "Each refit trains the network again (8,000 iterations); B = 199 refits take hours.",
                "torch is seeded from R's RNG at each refit, so seed = ... in eb_calibration_check makes the test reproducible on one machine.")))
  }

  # ------------------------------------------------------------------
  # Wang et al. 2024 (neural-g) - Framingham systolic blood pressure
  #   y_ij = mu_i + eta_ij, eta ~ N(0, sigma^2), j = 1, 2; mu_i ~ G.
  #   Both replicates are simulated, and sigma^2 = var(y_i1 - y_i2)/2 is
  #   re-estimated in every refit.
  # ------------------------------------------------------------------
  if (key == "wang_framingham") {
    .need("neuralG"); .need("reticulate")
    .py_require_torch()
    framingham <- .load_data("framingham", "ebcalibration")
    X_obs <- cbind(SBP21 = framingham$SBP21, SBP22 = framingham$SBP22)
    return(.bundle(
      data = framingham, X_obs = X_obs,
      fit_prior          = .fit_neuralg_framingham(),
      likelihood_sampler = NULL,              # taken from the fit to X_obs
      feature_transform  = function(x) cbind(mean = (x[, 1] + x[, 2]) / 2, diff = x[, 1] - x[, 2]),
      theory = paste(.TH$neural, "sigma^2 is estimated from the replicates and re-estimated in each refit."),
      notes = c("Features are the replicate mean and difference, so the normal-error assumption is checked too.",
                "gpu_ind = -1 runs on the CPU (the previous version passed gpu_id, which neural_g does not accept).")))
  }

  # ------------------------------------------------------------------
  # Dicker & Zhao 2016 - Golub leukemia class means (REBayes::GLmix)
  #   xbar_i | mu_i ~ N(mu_i, 1/n_k), mu_i ~ G, genes standardized.
  # ------------------------------------------------------------------
  if (key %in% c("dickerzhao_golub_all", "dickerzhao_golub_aml")) {
    .need("REBayes")
    gm   <- .golub_class_means(if (key == "dickerzhao_golub_all") "ALL" else "AML")
    sd_k <- 1 / sqrt(gm$n_k)
    return(.bundle(
      data = data.frame(xbar = gm$xbar), X_obs = gm$xbar,
      fit_prior          = .fit_glmix(sd_k),
      likelihood_sampler = .lik_normal(rep(sd_k, length(gm$xbar))),
      feature_transform  = function(x) x,
      theory = .TH$npmle,
      notes = c("Genes are divided by their overall sd across all 38 samples, so the within-class variance 1/n_k is approximate.",
                "Genes are correlated; the theory assumes independent units.")))
  }

  stop(sprintf("Unknown paper/dataset combination: '%s' / '%s'.\n", paper, dataset),
       "See ?get_data for the supported combinations.", call. = FALSE)
}


# ==============================================================================
# Internal helpers. Closures are built by these factories, so that they carry
# only the nuisance values they need (never X_obs), and socket-cluster workers
# on Windows find them in the package namespace.
# ==============================================================================

.TH <- list(
  lemmaZ_hetero = "Theorem 1 applies: normal-prior MLE at an interior point is a Z-estimator (Lemma 2); known per-unit values are handled as in Supplement Remark S4.",
  penalized     = "Theorem 1 plausibly applies: the penalized spline g-model is a parametric Z-estimator (penalty o(n^1/2)), but this is not written out.",
  npmle         = "Theorem 1 not established: general NPMLE, (A2) open; the test's size is supported by simulation only. Theorem 2 (consistency) applies.",
  grid_boundary = "Theorem 1 not established: grid mixture whose fitted weights are mostly zero (boundary points); size supported by simulation only. Theorem 2 applies.",
  neural        = "Theorem 1 not established: neither (A1) nor (A2) is known for neural-g; size supported by simulation only.",
  discrete      = "Assumption (P) is stated for Lebesgue densities; this likelihood is discrete."
)

.need <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Please install the '", pkg, "' package.", call. = FALSE)
}

.load_data <- function(name, package) {
  e <- new.env()
  utils::data(list = name, package = package, envir = e)
  get(name, envir = e)
}

## Assemble the bundle; fit the prior to X_obs once for inspection.
.bundle <- function(data, X_obs, fit_prior, likelihood_sampler, feature_transform,
                    theory, notes = character(), extra = list()) {
  fit   <- fit_prior(X_obs)
  prior <- if (is.function(fit)) fit else fit$prior_sampler
  if (is.null(likelihood_sampler)) likelihood_sampler <- fit$likelihood_sampler
  c(list(data = data, X_obs = X_obs, fit_prior = fit_prior,
         likelihood_sampler = likelihood_sampler,
         feature_transform = feature_transform,
         prior_sampler = prior, G_hat = attr(prior, "G_hat"),
         theory = theory, notes = notes), extra)
}

## Sampler from a discrete prior; the prior is attached as attr "G_hat".
.disc_sampler <- function(support, weights, G_hat = NULL) {
  w <- pmax(as.numeric(weights), 0); w <- w / sum(w)
  keep <- w > 0; support <- support[keep]; w <- w[keep]
  f <- function(n) support[sample.int(length(support), n, replace = TRUE, prob = w)]
  attr(f, "G_hat") <- if (is.null(G_hat)) list(support = support, weights = w) else G_hat
  f
}

.check_len <- function(n, n_obs) {
  if (n != n_obs)
    stop("This bundle holds per-unit values by position: expected ", n_obs,
         " units, got ", n, ".", call. = FALSE)
}

## Append fixed per-unit values to the (vector) data.
.feat_append <- function(...) {
  nu <- cbind(...)
  function(x) cbind(x = as.numeric(x), nu)
}

.lik_normal <- function(s) {
  force(s)
  function(theta) { .check_len(length(theta), length(s)); stats::rnorm(length(theta), theta, s) }
}

## ---- ebnm -------------------------------------------------------------------
.fit_ebnm <- function(s, family) {
  force(s); force(family)
  function(x) {
    fit <- if (family == "npmle") ebnm::ebnm(x = x, s = s, prior_family = "npmle")
    else ebnm::ebnm(x = x, s = s, prior_family = family, mode = "estimate")
    .g_sampler(fit$fitted_g)
  }
}
.g_sampler <- function(g) {
  f <- function(n) {
    idx <- sample.int(length(g$pi), size = n, replace = TRUE, prob = g$pi)
    if (!is.null(g$mean) && !is.null(g$sd)) stats::rnorm(n, g$mean[idx], g$sd[idx])
    else if (!is.null(g$a) && !is.null(g$b)) stats::runif(n, g$a[idx], g$b[idx])
    else stop("Unsupported fitted_g structure.")
  }
  attr(f, "G_hat") <- g
  f
}

## ---- Norberg (Poisson with exposure) ---------------------------------------
.fit_pmix <- function(e) {
  force(e)
  function(x) { f <- REBayes::Pmix(x, exposure = e); .disc_sampler(f$x, f$y) }
}
.lik_pois_exposure <- function(e) {
  force(e)
  function(theta) { .check_len(length(theta), length(e)); stats::rpois(length(theta), theta * e) }
}
.feat_norberg <- function(e) {
  force(e)
  function(x) cbind(logE = log(pmax(e, 1e-12)), rate = log1p(as.numeric(x)))
}

## ---- Medflies (Weibull frailty, one prior per sex) -------------------------
.fit_weibull_sex <- function(sex, alpha) {
  force(sex); force(alpha)
  function(x) {
    draw <- list(); G <- list()
    for (g in names(alpha)) {
      tab <- table(x[sex == as.numeric(g)])
      a <- as.numeric(names(tab)); w <- as.numeric(tab) / sum(tab)
      f <- REBayes::Weibullmix(a, alpha = alpha[[g]], weights = w)
      draw[[g]] <- .disc_sampler(f$x, f$y)
      G[[g]] <- list(support = f$x, weights = f$y / sum(f$y), alpha = alpha[[g]])
    }
    .stratum_sampler(sex, draw, G)
  }
}
.feat_age_sex <- function(sex) {
  force(sex)
  function(x) as.numeric(x) + 1000 * sex
}
.lik_weibull_days <- function(sex, alpha) {
  force(sex); force(alpha)
  function(v) {
    .check_len(length(v), length(sex))
    al <- alpha[as.character(sex)]
    t  <- stats::rweibull(length(v), shape = al, scale = exp(-v / al))
    pmax(floor(t), 1) + 0.5
  }
}

## ---- deconvolveR ----------------------------------------------------------
.fit_deconv_binom <- function(n_trials, tau) {
  force(n_trials); force(tau)
  function(x) {
    f <- deconvolveR::deconv(tau = tau, X = cbind(n_trials, x), family = "Binomial")
    .disc_sampler(tau, f$stats[, "g"])
  }
}
.lik_binom <- function(n_trials) {
  force(n_trials)
  function(theta) { .check_len(length(theta), length(n_trials)); stats::rbinom(length(theta), n_trials, theta) }
}
.feat_binom <- function(n_trials) {
  force(n_trials)
  function(x) cbind(vst = asin(sqrt(as.numeric(x) / n_trials)), log_n = log(n_trials))
}
.fit_deconv_pois <- function(tau, n_max) {
  force(tau); force(n_max)
  function(x) {
    y <- tabulate(x, nbins = n_max)
    f <- deconvolveR::deconv(tau = tau, y = y, n = n_max, family = "Poisson", c0 = 2)
    .disc_sampler(tau, f$stats[, "g"])
  }
}
## Poisson restricted to lo <= x <= hi, by inverting the cdf on that range.
.lik_pois_trunc <- function(lo, hi) {
  force(lo); force(hi)
  function(theta) {
    n <- length(theta)
    p_lo <- stats::ppois(lo - 1, theta)
    p_hi <- if (is.finite(hi)) stats::ppois(hi, theta) else rep(1, n)
    x <- stats::qpois(stats::runif(n, p_lo, p_hi), theta)
    pmin(pmax(x, lo), hi)
  }
}

## ---- Bayesball ------------------------------------------------------------
.player_stats <- function(y, id, w) {
  ids  <- sort(unique(id))
  f    <- factor(id, levels = ids)
  wsum <- tapply(w, f, sum)
  mu   <- tapply(w * y, f, sum) / wsum
  m    <- tapply(y, f, length)
  S    <- tapply(w * (y - mu[as.integer(f)])^2, f, sum) / (m - 1)
  data.frame(id = ids, muhat = as.numeric(mu), S = as.numeric(S), m = as.numeric(m),
             v2 = as.numeric(1 / wsum), r = as.numeric((m - 1) / 2))
}
.fit_wglv <- function(st, y, id, w) {
  j <- match(id, st$id)
  ## Residual pattern with weighted mean 0 and weighted SS 1 per player.
  e  <- (y - st$muhat[j]) / sqrt(st$S[j] * (st$m[j] - 1))
  mm <- st$m[j]
  rm(y)
  function(x) {
    ystar <- x[j, 1] + sqrt(x[j, 2] * (mm - 1)) * e
    f <- REBayes::WGLVmix(y = ystar, id = id, w = w, u = 100, v = 120)
    G <- expand.grid(mu = f$u, theta = f$v)
    G$w <- as.vector(f$fuv); G <- G[G$w > 1e-10, ]; G$w <- G$w / sum(G$w)
    s <- function(n) {
      idx <- sample.int(nrow(G), n, replace = TRUE, prob = G$w)
      cbind(mu = G$mu[idx], theta = G$theta[idx])
    }
    attr(s, "G_hat") <- G
    s
  }
}
.lik_bball <- function(v2, r) {
  force(v2); force(r)
  function(th) {
    .check_len(nrow(th), length(v2))
    cbind(muhat = stats::rnorm(nrow(th), th[, 1], sqrt(th[, 2] * v2)),
          S     = stats::rgamma(nrow(th), shape = r, scale = th[, 2] / r))
  }
}
.feat_bball <- function(v2, r) {
  force(v2); force(r)
  function(x) cbind(muhat = x[, 1], logS = log(x[, 2]), log_v2 = log(v2), r = r)
}

## ---- Species richness -----------------------------------------------------
.species_registry <- function(ds) {
  reg <- list(
    brainvessel = list(counts = 1:14, freqs = c(4,15,31,39,55,54,49,47,31,16,9,8,4,3), true_c = 366),
    hardcandy   = list(counts = 1:20, freqs = c(54,49,62,44,25,26,15,15,10,10,10,10,3,3,5,5,4,1,2,1), true_c = 456),
    deathnotice = list(counts = 1:9, freqs = c(267,271,185,111,61,27,8,3,1), true_c = 1096),
    traffic     = list(counts = 1:7, freqs = c(1317,239,42,14,4,4,1), true_c = 9461),
    microbial   = list(counts = c(1,2,3,4,5,6,7,9,11,13,14,16,21,27,32,43),
                       freqs = c(381,65,23,18,4,5,3,1,4,3,2,1,1,1,1,1), true_c = NA))
  if (ds == "shakespeare") {
    .need("deconvolveR")
    bard <- .load_data("bardWordCount", "deconvolveR")
    return(list(counts = seq_along(bard), freqs = as.numeric(bard), true_c = NA))
  }
  if (!ds %in% names(reg))
    stop("Unknown species dataset: '", ds, "'. Options: ",
         paste(c(names(reg), "shakespeare"), collapse = ", "), call. = FALSE)
  reg[[ds]]
}
.fit_ztpois <- function(n_grid = 100) {
  force(n_grid)
  function(x) {
    f <- .fit_ztpois_mixture(x, n_grid = n_grid)
    .disc_sampler(f$grid, f$w)
  }
}
.fit_ztpois_mixture <- function(x, n_grid = 100, max_iter = 2000, tol = 1e-9) {
  ## EM on the distinct counts weighted by their frequencies (the same
  ## iterates as EM over the individual observations, much faster).
  x   <- as.numeric(x)
  u   <- sort(unique(x)); cnt <- tabulate(match(x, u)); prop <- cnt / sum(cnt)
  lam_max <- max(2 * max(x), 5)
  grid <- exp(seq(log(0.05), log(lam_max), length.out = n_grid))
  logA <- outer(u, grid, function(xi, lam) stats::dpois(xi, lam, log = TRUE) - log1p(-exp(-lam)))
  w <- rep(1 / n_grid, n_grid)
  for (iter in seq_len(max_iter)) {
    lp <- sweep(logA, 2, log(w + 1e-300), "+")
    P  <- exp(lp - apply(lp, 1, max)); P <- P / rowSums(P)
    w_new <- colSums(P * prop); w_new <- w_new / sum(w_new)
    if (max(abs(w_new - w)) < tol) { w <- w_new; break }
    w <- w_new
  }
  keep <- w > 1e-6
  list(grid = grid[keep], w = w[keep] / sum(w[keep]))
}

## ---- Hockey ---------------------------------------------------------------
.hockey_data <- function() {
  dat <- getOption("ebcalibration.hockey_dat")
  if (!is.null(dat)) return(dat)
  .need("rvest"); .need("dplyr")
  `%>%` <- dplyr::`%>%`
  clean <- function(url, goal_name) {
    df <- rvest::html_table(rvest::read_html(url), fill = TRUE)[[1]]
    df %>%
      dplyr::select(Player = 2, Team = 4, GP = 6, G = 7) %>%
      dplyr::filter(Player != "Player", !is.na(Player), Player != "") %>%
      dplyr::mutate(GP = suppressWarnings(as.numeric(GP)), G = suppressWarnings(as.numeric(G))) %>%
      dplyr::filter(!is.na(GP), !is.na(G)) %>%
      dplyr::group_by(Player) %>%
      dplyr::filter(if (any(Team == "TOT")) Team == "TOT" else TRUE) %>%
      dplyr::slice(1) %>% dplyr::ungroup() %>%
      dplyr::select(Player, G) %>%
      dplyr::rename(!!goal_name := G)
  }
  d18 <- clean("https://www.hockey-reference.com/leagues/NHL_2018_skaters.html", "goals_2017_18")
  d19 <- clean("https://www.hockey-reference.com/leagues/NHL_2019_skaters.html", "goals_2018_19")
  as.data.frame(dplyr::inner_join(d18, d19, by = "Player"))
}
.fit_pois_mindist <- function(method) {
  force(method)
  function(x) { f <- .poisson_mindist(x, method = method); .disc_sampler(f$support, f$weights) }
}
## Minimizes sum_y div(p_emp(y), f_G(y)) over G on a grid:
## "npmle" = KL (EM), "hellinger" / "chisquare" = multiplicative updates.
.poisson_mindist <- function(y, n_grid = 300, method = "npmle", max_iter = 5000, tol = 1e-10) {
  y_vals <- sort(unique(y)); p_emp <- tabulate(match(y, y_vals)) / length(y)
  h <- max(2 * max(y_vals), 10); grid <- seq(h / n_grid, h, length.out = n_grid)
  A <- outer(y_vals, grid, stats::dpois); w <- rep(1 / n_grid, n_grid)
  for (iter in seq_len(max_iter)) {
    f_mix <- pmax(as.vector(A %*% w), 1e-300)
    w_new <- switch(method,
                    npmle     = w * as.vector(t(A) %*% (p_emp / f_mix)),
                    hellinger = w * as.vector(t(A) %*% sqrt(p_emp / f_mix)),
                    chisquare = w * sqrt(as.vector(t(A) %*% (p_emp^2 / f_mix^2))))
    w_new <- pmax(w_new, 0); s <- sum(w_new); if (s < 1e-300) break
    w_new <- w_new / s
    if (max(abs(w_new - w)) < tol) { w <- w_new; break }
    w <- w_new
  }
  keep <- w > 1e-8
  list(support = grid[keep], weights = w[keep] / sum(w[keep]))
}

## ---- Project STAR ---------------------------------------------------------
.star_estimates <- function() {
  STAR <- .load_data("STAR", "AER")
  keep <- !is.na(STAR$readk) & !is.na(STAR$stark) & !is.na(STAR$lunchk) &
    !is.na(STAR$ethnicity) & !is.na(STAR$schoolidk)
  star <- STAR[keep, ]
  nonwhite <- as.character(star$ethnicity) != "cauc"
  freelnch <- as.character(star$lunchk) == "free"
  star$stratum <- ifelse(nonwhite & freelnch, 1L, ifelse(nonwhite & !freelnch, 2L,
                                                         ifelse(!nonwhite & freelnch, 3L, 4L)))
  star$D <- as.integer(as.character(star$stark) == "small")
  rows <- list()
  for (sch in unique(star$schoolidk)) {
    sub <- star[star$schoolidk == sch, ]
    for (g in 1:4) {
      sg <- sub[sub$stratum == g, ]
      y1 <- sg$readk[sg$D == 1]; y0 <- sg$readk[sg$D == 0]
      if (length(y1) < 2 || length(y0) < 2) next
      rows[[length(rows) + 1L]] <- data.frame(
        school = sch, stratum = g, theta_hat = mean(y1) - mean(y0),
        sigma2 = stats::var(y1) / length(y1) + stats::var(y0) / length(y0))
    }
  }
  do.call(rbind, rows)
}
## One prior per stratum; unit i draws from the prior of its own stratum.
.stratum_sampler <- function(strata, draw, G_hat) {
  force(strata); force(draw)
  f <- function(n) {
    .check_len(n, length(strata))
    theta <- numeric(n)
    for (g in sort(unique(strata))) { i <- which(strata == g); theta[i] <- draw[[as.character(g)]](length(i)) }
    theta
  }
  attr(f, "G_hat") <- G_hat
  f
}
.fit_star_normal <- function(strata, sigma2) {
  force(strata); force(sigma2)
  function(x) {
    draw <- list(); G <- list()
    for (g in sort(unique(strata))) {
      i <- strata == g; yg <- x[i]; s2 <- sigma2[i]
      nll  <- function(p) { tv <- s2 + exp(p[2]); 0.5 * sum(log(tv) + (yg - p[1])^2 / tv) }
      init <- c(mean(yg), log(max(stats::var(yg) - mean(s2), 1)))
      p <- stats::optim(init, nll, method = "Nelder-Mead",
                        control = list(maxit = 2000, reltol = 1e-10))$par
      local({ m <- p[1]; v <- exp(p[2])
      draw[[as.character(g)]] <<- function(n) stats::rnorm(n, m, sqrt(v))
      G[[as.character(g)]] <<- c(tau = m, V = v) })
    }
    .stratum_sampler(strata, draw, G)
  }
}
.fit_star_npmle <- function(strata, sigma2) {
  force(strata); force(sigma2)
  function(x) {
    draw <- list(); G <- list()
    for (g in sort(unique(strata))) {
      i <- strata == g
      f <- REBayes::GLmix(x = x[i], sigma = sqrt(sigma2[i]))
      draw[[as.character(g)]] <- .disc_sampler(f$x, f$y)
      G[[as.character(g)]] <- list(support = f$x, weights = f$y)
    }
    .stratum_sampler(strata, draw, G)
  }
}

## ---- neural-g -------------------------------------------------------------
.py_require_torch <- function() {
  if (exists("py_require", envir = asNamespace("reticulate"), inherits = FALSE))
    reticulate::py_require(c("torch", "torchvision"))
  invisible(NULL)
}
.torch_seed <- function() {
  s <- sample.int(.Machine$integer.max, 1)
  reticulate::py_run_string(sprintf("import torch; torch.manual_seed(%d)", s))
  invisible(s)
}
.fit_neuralg_pois <- function() {
  function(x) {
    .torch_seed()
    f <- neuralG::neural_g(Y = x, n = length(x), dist = "Possion", param = 0,
                           n_grid = 100, num_it = 8000, lr = 0.0003, lrdecay = 1,
                           lr_power = 0.2, c = 0.6, verb = 0, gpu_ind = -1)
    .disc_sampler(f$support, f$prob)
  }
}
.fit_neuralg_framingham <- function() {
  function(x) {
    s2   <- 0.5 * stats::var(x[, 1] - x[, 2])        # single-measurement error variance
    yavg <- (x[, 1] + x[, 2]) / 2
    mu_y <- mean(yavg); sd_y <- stats::sd(yavg)
    z    <- (yavg - mu_y) / sd_y
    .torch_seed()
    f <- neuralG::neural_g(Y = z, n = length(z), dist = "Gaussian",
                           param = sqrt(s2 / 2) / sd_y, n_grid = 100, num_it = 8000,
                           lr = 0.0003, lrdecay = 1, lr_power = 0.2, c = 0.6,
                           verb = 0, gpu_ind = -1)
    w <- f$prob; w[!is.finite(w)] <- 0
    if (sum(w) <= 0) stop("neural-g returned all-zero weights.", call. = FALSE)
    list(prior_sampler      = .disc_sampler(f$support * sd_y + mu_y, w),
         likelihood_sampler = .lik_two_reps(sqrt(s2)))
  }
}
.lik_two_reps <- function(sd) {
  force(sd)
  function(mu) cbind(SBP21 = mu + stats::rnorm(length(mu), 0, sd),
                     SBP22 = mu + stats::rnorm(length(mu), 0, sd))
}

## ---- Golub (Dicker & Zhao) ------------------------------------------------
.golub_class_means <- function(group = c("ALL", "AML")) {
  group <- match.arg(group)
  .need("golubEsets"); .need("Biobase")
  es  <- .load_data("Golub_Train", "golubEsets")        # 7129 genes x 38 subjects
  Xg  <- Biobase::exprs(es)
  lab <- as.character(Biobase::pData(es)$ALL.AML)
  s   <- apply(Xg, 1L, stats::sd); s[s == 0] <- 1
  Xs  <- Xg / s
  in_k <- lab == group
  list(xbar = as.numeric(rowMeans(Xs[, in_k, drop = FALSE])), n_k = sum(in_k))
}
.fit_glmix <- function(sd) {
  force(sd)
  function(x) { f <- REBayes::GLmix(x = x, sigma = sd); .disc_sampler(f$x, f$y) }
}
