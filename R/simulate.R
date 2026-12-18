#' Simulate subject-level covariates
#'
#' Draws the subject-level design that stays constant across all electrodes of
#' a simulated scalp: a binary `group` (0/1, e.g. control/patient), a binary
#' `sex` (0/1), a continuous `age`, and a per-subject random intercept `u`.
#' Because every covariate is drawn once per subject, the resulting data are
#' subject-constant by construction - exactly the structure the TFCE pipeline
#' requires.
#'
#' @param n_subjects Number of subjects.
#' @param mu_age,sd_age Mean and SD of the continuous age covariate.
#' @param theta SD of the per-subject random intercept.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A data frame with one row per subject and columns `subject`,
#'   `group`, `sex`, `age`, `u`.
#'
#' @family simulation
#'
#' @examples
#' simulate_subject_covariates(5, seed = 1)
#'
#' @export
simulate_subject_covariates <- function(n_subjects, mu_age = 60, sd_age = 5,
                                        theta = 0.5, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  data.frame(subject = seq_len(n_subjects),
             group = stats::rbinom(n_subjects, 1, 0.5),
             sex   = stats::rbinom(n_subjects, 1, 0.5),
             age   = stats::rnorm(n_subjects, mean = mu_age, sd = sd_age),
             u     = stats::rnorm(n_subjects, mean = 0, sd = theta),
             stringsAsFactors = FALSE)
}

#' Simulate one electrode's response
#'
#' Draws one electrode's worth of synthetic data from a chosen GAMLSS family,
#' encoding group / sex / age covariate effects (plus an optional group x sex
#' interaction) on the linear predictor. For real-valued families the linear
#' predictor is the mean directly; for positive families it enters through a
#' log link (`mu = exp(eta)`).
#'
#' @param subjects Data frame from [simulate_subject_covariates()].
#' @param family GAMLSS family code (`"NO"`, `"LO"`, `"TF"`, `"GA"`, `"IGAMMA"`,
#'   `"IG"`, `"LOGNO"`).
#' @param beta0 Intercept of the linear predictor.
#' @param beta_group,beta_sex,beta_age,beta_group_sex True covariate effects
#'   on the linear predictor (0 = no effect).
#' @param mu_age Age centring value; ages are standardised around it before
#'   entering the linear predictor.
#' @param sigma,nu GAMLSS scale/shape parameters (currently fixed per family;
#'   reserved for future use).
#'
#' @return A data frame with one row per subject and columns `response`,
#'   `group`, `sex`, `age` (standardised), `subject`.
#'
#' @family simulation
#'
#' @examples
#' subj <- simulate_subject_covariates(20, seed = 1)
#' head(simulate_electrode(subj, family = "NO", beta_group = 0.8))
#'
#' @export
simulate_electrode <- function(subjects, family,
                               beta0 = 0, beta_group = 0, beta_sex = 0,
                               beta_age = 0, beta_group_sex = 0,
                               mu_age = 45, sigma = 1, nu = NULL) {
  group <- subjects$group
  sex   <- subjects$sex
  age   <- (round(subjects$age) - mu_age) / stats::sd(round(subjects$age))
  n     <- nrow(subjects)

  eta <- beta0 + beta_group * group + beta_sex * sex +
    beta_age * age + beta_group_sex * (group * sex)

  mu_vector <- switch(family,
    "NO" = eta, "LO" = eta, "TF" = eta,
    "GA" = exp(eta), "IGAMMA" = exp(eta),
    "IG" = exp(eta), "LOGNO" = exp(eta),
    stop("Unknown family in simulate_electrode(): ", family))

  response <- switch(family,
    "NO"     = gamlss.dist::rNO(n, mu = mu_vector, sigma = 1),
    "LO"     = gamlss.dist::rLO(n, mu = mu_vector, sigma = 0.55),
    "TF"     = gamlss.dist::rTF(n, mu = mu_vector, sigma = 1, nu = 3),
    "GA"     = gamlss.dist::rGA(n, mu = mu_vector, sigma = 1),
    "IGAMMA" = gamlss.dist::rIGAMMA(n, mu = mu_vector, sigma = 0.4),
    "IG"     = gamlss.dist::rIG(n, mu = mu_vector, sigma = 1.5),
    "LOGNO"  = gamlss.dist::rLOGNO2(n, mu = mu_vector, sigma = 1.3))

  data.frame(response = response, group = group, sex = sex,
             age = age, subject = subjects$subject)
}

#' Simulate a full synthetic scalp dataset (with topology)
#'
#' Convenience generator for examples and tests. It builds a long-format scalp
#' dataset over `n_electrodes` electrodes (each drawn from `family`, with a
#' `group` main effect on the first `n_signal` electrodes), and returns a ready
#' electrode topology (`NNmatrix`, `A`) built from randomly placed 3-D positions
#' so no `.ced` file is required. The output plugs directly into
#' [run_gamlss_tfce()] and [run_hierarchical_tfce()].
#'
#' The subject-level design is drawn once and shared across electrodes, so the
#' data are subject-constant as the TFCE pipeline requires. Besides the group
#' effect on the signal electrodes, every electrode carries fixed `sex` (0.3)
#' and `age` (0.2) effects, so the equation `"group + sex + age"` is a
#' sensible model for the simulated data.
#'
#' @param n_subjects Number of subjects.
#' @param n_electrodes Number of electrodes.
#' @param n_signal Number of leading electrodes carrying a true group effect.
#' @param family GAMLSS family used to generate every electrode.
#' @param delta True effect magnitude on signal electrodes.
#' @param response_name Name of the response column (default `"y"`).
#' @param radius Neighbour radius (mm) for the topology.
#' @param seed Optional integer seed for reproducibility.
#'
#' @return A list with:
#'   \describe{
#'     \item{data}{Long-format data frame with columns `subject`, `electrode`,
#'       the response (named `response_name`), `group`, `sex`, `age`.}
#'     \item{NNmatrix}{Two-column neighbour-pair matrix (see
#'       [build_nn_matrix()]).}
#'     \item{A}{Electrode area weights (see [compute_electrode_areas()]).}
#'     \item{positions}{The random 3-D electrode positions used for the
#'       topology.}
#'     \item{electrodes}{Integer vector of electrode IDs, `1:n_electrodes`.}
#'     \item{truth}{Logical vector marking which electrodes carry a true
#'       group effect.}
#'   }
#'
#' @family simulation
#'
#' @examples
#' sim <- simulate_scalp_dataset(n_subjects = 20, n_electrodes = 8, seed = 1)
#' head(sim$data)
#' sim$truth
#'
#' @export
simulate_scalp_dataset <- function(n_subjects = 30, n_electrodes = 16,
                                    n_signal = 4, family = "NO", delta = 0.9,
                                    response_name = "y", radius = 40,
                                    seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  subjects <- simulate_subject_covariates(n_subjects, mu_age = 60, sd_age = 5,
                                          theta = 0.3, seed = seed)

  truth <- c(rep(TRUE, min(n_signal, n_electrodes)),
             rep(FALSE, max(0, n_electrodes - n_signal)))

  elist <- vector("list", n_electrodes)
  for (e in seq_len(n_electrodes)) {
    if (!is.null(seed)) set.seed(seed + e)
    betas <- if (truth[e]) {
      list(beta_group = delta, beta_sex = 0.3, beta_age = 0.2, beta_group_sex = 0)
    } else {
      list(beta_group = 0, beta_sex = 0.3, beta_age = 0.2, beta_group_sex = 0)
    }
    ed <- simulate_electrode(subjects, family = family,
                             beta_group = betas$beta_group,
                             beta_sex = betas$beta_sex,
                             beta_age = betas$beta_age,
                             beta_group_sex = betas$beta_group_sex)
    ed$electrode <- e
    elist[[e]] <- ed
  }

  scalp <- do.call(rbind, elist)
  names(scalp)[names(scalp) == "response"] <- response_name
  scalp$group     <- factor(scalp$group, levels = c(0, 1))
  scalp$sex       <- factor(scalp$sex, levels = c(0, 1))
  scalp$subject   <- factor(scalp$subject)
  scalp$electrode <- as.integer(scalp$electrode)

  # Random 3-D positions on a rough sphere, then a real neighbour matrix.
  if (!is.null(seed)) set.seed(seed + 1000L)
  positions <- data.frame(
    Number = seq_len(n_electrodes),
    labels = paste0("E", seq_len(n_electrodes)),
    theta = 0, radius = 0,
    X = stats::rnorm(n_electrodes, 0, 30),
    Y = stats::rnorm(n_electrodes, 0, 30),
    Z = stats::rnorm(n_electrodes, 0, 30))

  NNmatrix <- build_nn_matrix(positions, radius = radius)
  A        <- compute_electrode_areas(positions)

  list(data = scalp, NNmatrix = NNmatrix, A = A,
       positions = positions, electrodes = seq_len(n_electrodes), truth = truth)
}
