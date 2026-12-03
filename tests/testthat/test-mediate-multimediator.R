context("several mediators considered jointly")

## ----------------------------------------------------------------------------
## Helpers
## ----------------------------------------------------------------------------

jm_meds <- c("m1", "m2", "m3")

# Three correlated mediators that all respond to treatment. Their residual
# standard deviations differ (1, 3 and 0.3), so that using a wrong scale for
# one of them changes the results. The outcomes depend on all three, and the
# variance of the combined mediator effect is about twice as large with the
# correlation between mediators as without it.
jm_sim <- function(n = 2000, seed = 1) {
  set.seed(seed)
  d <- data.frame(treat = rbinom(n, 1, 0.5), x = rnorm(n))
  R <- matrix(c(1, 0.7, -0.5,  0.7, 1, -0.3,  -0.5, -0.3, 1), 3)
  e <- MASS::mvrnorm(n, rep(0, 3), R)
  u1 <- -0.6 * d$treat + 0.3 * d$x + e[, 1]
  u2 <- -0.4 * d$treat + 0.2 * d$x + e[, 2]
  u3 <-  0.5 * d$treat - 0.1 * d$x + e[, 3]
  d$m1 <- u1
  d$m2 <- 3 * u2
  d$m3 <- 0.3 * u3
  lp <- 0.8 * u1 + 0.7 * u2 - 0.6 * u3 + 0.3 * d$x
  d$y <- 0.3 * d$treat + lp + 0.4 * d$treat * d$m1 + rnorm(n)
  d$yb <- rbinom(n, 1, plogis(-0.3 + 0.3 * d$treat + lp))
  d$yc <- rpois(n, exp(-0.5 + 0.2 * d$treat + 0.3 * lp))
  t.event <- rexp(n, 0.08 * exp(-0.3 * d$treat + lp))
  d$time <- pmin(t.event, 6)
  d$event <- as.numeric(t.event <= 6)
  d
}

jm_effects <- function(r11, r10, r01, r00) {
  unname(c(d0 = r01 - r00, d1 = r11 - r10, z0 = r10 - r00, z1 = r11 - r01,
           tau = r11 - r00))
}

jm_est <- function(out) {
  unname(c(out$d0, out$d1, out$z0, out$z1, out$tau.coef))
}

jm_mediate <- function(model.m, model.y, mediator = jm_meds, sims = 10, ...) {
  mediate(model.m, model.y, treat = "treat", mediator = mediator, sims = sims,
          boot = TRUE, ...)
}

# mediate() computes its point estimates from a single mediator draw per
# observation. `jm_point' averages the estimates of a few runs to reduce that
# simulation noise (`est'); the first run is kept for checks of the object
# itself (`out').
jm_point <- function(model.m, model.y, runs = 4, ...) {
  outs <- lapply(seq_len(runs), function(i) {
    jm_mediate(model.m, model.y, sims = 5, ...)
  })
  list(out = outs[[1]], est = rowMeans(sapply(outs, jm_est)))
}

jm_sigma <- function(model.m) {
  crossprod(residuals(model.m)) / model.m$df.residual
}

# Residual covariance with the correlation between mediators removed
jm_sigma_indep <- function(model.m) {
  S <- jm_sigma(model.m)
  S[row(S) != col(S)] <- 0
  S
}

# Reference effects, computed without simulation and without code from
# mediate(). `eta' returns the linear predictor of the outcome model for new
# data and `linkinv' maps it to the mean outcome. If the linear predictor is
# linear in the mediators, the mediators enter only through one normal variable
# with standard deviation sqrt(b' Sigma b), which is integrated out on a grid.
jm_ref <- function(model.m, eta, linkinv, data, mediators = jm_meds,
                   Sigma = jm_sigma(model.m)) {
  Sigma <- Sigma[mediators, mediators, drop = FALSE]
  z <- seq(-8, 8, length.out = 801)
  w <- dnorm(z) / sum(dnorm(z))
  zero <- data
  zero[, mediators] <- 0
  mean.y <- function(a, a.m) {
    nd <- transform(zero, treat = a)
    eta0 <- eta(nd)
    # Slope of the linear predictor in each mediator at treatment level `a'
    b <- sapply(mediators, function(m) {
      nd1 <- nd[1, ]
      nd1[, m] <- 1
      eta(nd1) - eta0[1]
    })
    mu <- predict(model.m, transform(data, treat = a.m))[, mediators, drop = FALSE]
    loc <- eta0 + drop(mu %*% b)
    s <- sqrt(drop(b %*% Sigma %*% b))
    mean(linkinv(outer(loc, s * z, "+")) %*% w)
  }
  jm_effects(mean.y(1, 1), mean.y(1, 0), mean.y(0, 1), mean.y(0, 0))
}

jm_eta <- function(fit, type = "link") {
  function(nd) as.numeric(predict(fit, nd, type = type))
}

# Cox model: event risk by `time' is 1 - exp(-exp(eta)), with eta the log
# cumulative hazard taken from survfit()
jm_eta_cox <- function(fit, time) {
  function(nd) {
    s <- survival::survfit(fit, newdata = nd, se.fit = FALSE)
    log(-log(as.numeric(summary(s, times = time, extend = TRUE)$surv)))
  }
}
jm_cloglog_inv <- function(eta) 1 - exp(-exp(eta))

# Largest difference allowed between jm_point() and the reference for outcomes
# on the probability or count scale. Over 40 seeds the largest deviation was
# 0.002 (binary outcomes), 0.004 (count outcome) and 0.004 (Cox models), while
# ignoring the correlation between mediators shifts the reference by about 0.02.
jm_tol <- 0.01

# Checks that are shared by the nonlinear outcome models: mediate() agrees with
# the reference, and does not agree with the result that independent mediator
# draws would give.
expect_joint_match <- function(res, ref, ref.indep, label) {
  expect_lt(max(abs(res$est - ref)), jm_tol, label = label)
  expect_gt(max(abs(ref - ref.indep)), 1.5 * jm_tol, label = label)
  expect_gt(max(abs(res$est - ref.indep)), jm_tol, label = label)
  out <- res$out
  expect_s3_class(out, "mediate")
  expect_equal(unname(out$d1 + out$z0), unname(out$tau.coef), label = label)
  expect_equal(unname(out$d0 + out$z1), unname(out$tau.coef), label = label)
}

## ----------------------------------------------------------------------------
## Tests
## ----------------------------------------------------------------------------

test_that("joint mediators: linear outcome equals the product of coefficients", {
  d <- jm_sim()
  model.m <- lm(cbind(m1, m2, m3) ~ treat + x, data = d)
  model.y <- lm(y ~ treat + m1 + m2 + m3 + x, data = d)

  set.seed(101)
  expect_warning(out <- jm_mediate(model.m, model.y), NA)
  expect_s3_class(out, "mediate")
  expect_false(out$INT)

  # Without interactions the mediator draws cancel, so the results are exact:
  # joint ACME = sum over mediators of (treatment -> mediator) x (mediator ->
  # outcome), ADE = treatment coefficient of the outcome model
  a <- coef(model.m)["treat", jm_meds]
  b <- coef(model.y)[jm_meds]
  acme <- sum(a * b)
  ade <- coef(model.y)[["treat"]]
  expect_equal(jm_est(out), c(acme, acme, ade, ade, acme + ade), tolerance = 1e-8)
  expect_equal(unname(out$n0), acme / (acme + ade), tolerance = 1e-8)
  expect_equal(unname(out$d.avg), acme, tolerance = 1e-8)

  # The joint effect is not the effect through any single mediator
  expect_gt(min(abs(acme - a * b)), 0.1)

  # Two mediators that are not adjacent in the data
  two <- c("m1", "m3")
  model.m2 <- lm(cbind(m1, m3) ~ treat + x, data = d)
  model.y2 <- lm(y ~ treat + m1 + m3 + x, data = d)
  set.seed(101)
  out2 <- jm_mediate(model.m2, model.y2, mediator = two)
  acme2 <- sum(coef(model.m2)["treat", two] * coef(model.y2)[two])
  expect_equal(unname(out2$d0), acme2, tolerance = 1e-8)
  expect_equal(unname(out2$z0), coef(model.y2)[["treat"]], tolerance = 1e-8)

  # Treatment-mediator interaction for one of the mediators: the ACME stays
  # exact and differs between treatment levels by interaction x (treatment ->
  # mediator); the ADE depends on the mediator draws
  model.y.int <- lm(y ~ treat * m1 + m2 + m3 + x, data = d)
  set.seed(101)
  expect_warning(res.int <- jm_point(model.m, model.y.int), NA)
  out.int <- res.int$out
  expect_true(out.int$INT)
  b.int <- coef(model.y.int)[jm_meds]
  shift <- coef(model.y.int)[["treat:m1"]] * a[["m1"]]
  expect_equal(unname(out.int$d0), sum(a * b.int), tolerance = 1e-8)
  expect_equal(unname(out.int$d1), sum(a * b.int) + shift, tolerance = 1e-8)
  expect_gt(abs(shift), 0.1)
  ref.int <- jm_ref(model.m, jm_eta(model.y.int, "response"), identity, d)
  # (largest deviation over 40 seeds: 0.009)
  expect_lt(max(abs(res.int$est - ref.int)), 0.03)
  expect_equal(unname(out.int$d1 + out.int$z0), unname(out.int$tau.coef))
  expect_equal(unname(out.int$d0 + out.int$z1), unname(out.int$tau.coef))
  expect_equal(unname(test.TMint(out.int)$statistic), unname(out.int$d1 - out.int$d0))
})

test_that("joint mediators: glm outcomes match exact integration", {
  d <- jm_sim()
  model.m <- lm(cbind(m1, m2, m3) ~ treat + x, data = d)
  S <- jm_sigma(model.m)
  S.indep <- jm_sigma_indep(model.m)
  # The mediators are strongly correlated in these data
  expect_gt(min(abs(cov2cor(S)[upper.tri(S)])), 0.25)

  fits <- list(
    "logit" = glm(yb ~ treat + m1 + m2 + m3 + x, data = d, family = binomial),
    "logit, treatment-mediator interaction" =
      glm(yb ~ treat * m2 + m1 + m3 + x, data = d, family = binomial),
    "probit" = glm(yb ~ treat + m1 + m2 + m3 + x, data = d,
                   family = binomial(link = "probit")),
    "poisson" = glm(yc ~ treat + m1 + m2 + m3 + x, data = d, family = poisson)
  )
  refs <- list()
  for (nm in names(fits)) {
    model.y <- fits[[nm]]
    linkinv <- family(model.y)$linkinv
    set.seed(101)
    expect_warning(res <- jm_point(model.m, model.y), NA, label = nm)
    refs[[nm]] <- jm_ref(model.m, jm_eta(model.y), linkinv, d)
    ref.indep <- jm_ref(model.m, jm_eta(model.y), linkinv, d, Sigma = S.indep)
    expect_joint_match(res, refs[[nm]], ref.indep, label = nm)
    expect_identical(res$out$INT, grepl("interaction", nm), label = nm)
  }

  # The grid integration in jm_ref() agrees with the closed forms that exist
  # for the probit and log links
  closed <- function(model.y, mean.y) {
    b <- coef(model.y)[jm_meds]
    s2 <- drop(b %*% S %*% b)
    r <- function(a, a.m) {
      nd <- transform(d, treat = a)
      nd[, jm_meds] <- predict(model.m, transform(d, treat = a.m))
      mean(mean.y(predict(model.y, nd, type = "link"), s2))
    }
    jm_effects(r(1, 1), r(1, 0), r(0, 1), r(0, 0))
  }
  expect_equal(refs[["probit"]],
               closed(fits[["probit"]], function(eta, s2) pnorm(eta / sqrt(1 + s2))),
               tolerance = 1e-6)
  expect_equal(refs[["poisson"]],
               closed(fits[["poisson"]], function(eta, s2) exp(eta + s2 / 2)),
               tolerance = 1e-6)

  # Effects conditional on a covariate value
  model.y <- fits[["logit"]]
  set.seed(102)
  res.x <- jm_point(model.m, model.y, covariates = list(x = -2))
  ref.x <- jm_ref(model.m, jm_eta(model.y), plogis, transform(d, x = -2))
  expect_lt(max(abs(res.x$est - ref.x)), jm_tol)
  expect_gt(max(abs(ref.x - refs[["logit"]])), 2 * jm_tol)
})

test_that("joint mediators: coxph outcome matches exact integration", {
  skip_if_not_installed("survival")
  library(survival)
  d <- jm_sim()
  model.m <- lm(cbind(m1, m2, m3) ~ treat + x, data = d)
  S.indep <- jm_sigma_indep(model.m)

  fits <- list(
    "cox" = coxph(Surv(time, event) ~ treat + m1 + m2 + m3 + x, data = d),
    "cox, treatment-mediator interaction" =
      coxph(Surv(time, event) ~ treat * m1 + m2 + m3 + x, data = d)
  )
  for (nm in names(fits)) {
    model.y <- fits[[nm]]
    set.seed(101)
    expect_warning(res <- jm_point(model.m, model.y, outcome = "time",
                                   eval.time = 5), NA, label = nm)
    ref <- jm_ref(model.m, jm_eta_cox(model.y, 5), jm_cloglog_inv, d)
    ref.indep <- jm_ref(model.m, jm_eta_cox(model.y, 5), jm_cloglog_inv, d,
                        Sigma = S.indep)
    expect_joint_match(res, ref, ref.indep, label = nm)
    expect_identical(res$out$INT, grepl("interaction", nm), label = nm)
  }
})

test_that("joint mediators: equivalent specifications give equal results", {
  d <- jm_sim()
  model.m <- lm(cbind(m1, m2, m3) ~ treat + x, data = d)
  model.y <- glm(yb ~ treat + m1 + m2 + m3 + x, data = d, family = binomial)
  set.seed(101)
  out <- jm_mediate(model.m, model.y, sims = 20)
  same <- function(other) {
    expect_equal(jm_est(other), jm_est(out), tolerance = 1e-6)
    expect_equal(unname(other$d0.ci), unname(out$d0.ci), tolerance = 1e-6)
    expect_equal(unname(other$tau.ci), unname(out$tau.ci), tolerance = 1e-6)
  }

  # Order of the names in `mediator'
  set.seed(101)
  same(jm_mediate(model.m, model.y, mediator = c("m3", "m1", "m2"), sims = 20))

  # Order of the terms in the outcome model
  model.y.o <- glm(yb ~ m3 + x + m2 + treat + m1, data = d, family = binomial)
  set.seed(101)
  same(jm_mediate(model.m, model.y.o, sims = 20))

  # Order of the responses in the mediator model: other draws, same effects
  model.m.o <- lm(cbind(m3, m1, m2) ~ treat + x, data = d)
  set.seed(101)
  out.o <- jm_mediate(model.m.o, model.y, sims = 20)
  expect_lt(max(abs(jm_est(out.o) - jm_est(out))), 2 * jm_tol)

  # Factor-coded treatment
  d.f <- d
  d.f$treat <- factor(ifelse(d$treat == 1, "trt", "ctl"), levels = c("ctl", "trt"))
  model.m.f <- lm(cbind(m1, m2, m3) ~ treat + x, data = d.f)
  model.y.f <- glm(yb ~ treat + m1 + m2 + m3 + x, data = d.f, family = binomial)
  set.seed(101)
  same(jm_mediate(model.m.f, model.y.f, sims = 20, control.value = "ctl",
                  treat.value = "trt"))

  # Unit weights
  d$w <- 1
  model.m.w <- lm(cbind(m1, m2, m3) ~ treat + x, data = d, weights = w)
  model.y.w <- glm(yb ~ treat + m1 + m2 + m3 + x, data = d, family = binomial,
                   weights = w)
  set.seed(101)
  same(jm_mediate(model.m.w, model.y.w, sims = 20))

  # BCa intervals are computed from the same replicates
  set.seed(101)
  out.b <- jm_mediate(model.m, model.y, sims = 20, boot.ci.type = "bca")
  expect_equal(jm_est(out.b), jm_est(out))
  expect_true(all(out.b$d0.ci[1] < out.b$d0, out.b$d0 < out.b$d0.ci[2]))

  # summary() and its print method work on the result
  expect_output(print(summary(out)), "ACME")
})

test_that("joint mediators: bootstrap spread matches an independent bootstrap", {
  d <- jm_sim(1000)
  model.m <- lm(cbind(m1, m2, m3) ~ treat + x, data = d)
  model.y <- lm(y ~ treat + m1 + m2 + m3 + x, data = d)
  set.seed(101)
  out <- jm_mediate(model.m, model.y, sims = 300)
  expect_length(out$d0.sims, 300)
  expect_true(all(out$d0.ci[1] < out$d0, out$d0 < out$d0.ci[2]))

  # Refit both models on resampled rows. For a linear outcome the joint ACME is
  # the product of coefficients and the ADE the treatment coefficient. The
  # spread of the ACME comes mostly from the mediator model and that of the ADE
  # only from the outcome model, so both refits are checked.
  set.seed(301)
  boot <- replicate(300, {
    b <- d[sample.int(nrow(d), replace = TRUE), ]
    a.b <- coef(lm(cbind(m1, m2, m3) ~ treat + x, data = b))["treat", jm_meds]
    y.b <- coef(lm(y ~ treat + m1 + m2 + m3 + x, data = b))
    c(acme = sum(a.b * y.b[jm_meds]), ade = y.b[["treat"]])
  })
  ratio.acme <- sd(out$d0.sims) / sd(boot["acme", ])
  ratio.ade <- sd(out$z0.sims) / sd(boot["ade", ])
  expect_gt(ratio.acme, 0.8)
  expect_lt(ratio.acme, 1.25)
  expect_gt(ratio.ade, 0.8)
  expect_lt(ratio.ade, 1.25)
})

test_that("joint mediators: unsupported use stops with an error", {
  d <- jm_sim(300)
  model.m <- lm(cbind(m1, m2, m3) ~ treat + x, data = d)
  model.y <- glm(yb ~ treat + m1 + m2 + m3 + x, data = d, family = binomial)

  # The quasi-Bayesian approximation is not available
  expect_error(suppressWarnings(
    mediate(model.m, model.y, treat = "treat", mediator = jm_meds, sims = 5)))

  # Every mediator must be in the outcome model
  model.y2 <- glm(yb ~ treat + m1 + m2 + x, data = d, family = binomial)
  expect_error(jm_mediate(model.m, model.y2, sims = 5))

  # Every mediator must be a response of the mediator model
  model.y3 <- glm(yb ~ treat + m1 + m2 + x, data = d, family = binomial)
  expect_error(jm_mediate(model.m, model.y3, mediator = c("m1", "m2", "x"), sims = 5))
})
