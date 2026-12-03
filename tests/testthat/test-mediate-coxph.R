context("coxph outcome models")

## ----------------------------------------------------------------------------
## Helpers
## ----------------------------------------------------------------------------

sim_cox <- function(n = 1000, seed = 1) {
  set.seed(seed)
  d <- data.frame(treat = rbinom(n, 1, 0.5), x = rnorm(n))
  d$med <- -0.5 * d$treat + 0.3 * d$x + rnorm(n)
  d$bin <- rbinom(n, 1, plogis(0.3 - d$treat + 0.3 * d$x))
  t.event <- rexp(n, 0.1 * exp(-0.2 * d$treat + 0.7 * d$med +
                                 0.4 * d$treat * d$med + 0.5 * d$x + 0.8 * d$bin))
  d$time <- pmin(t.event, 5)
  d$event <- as.numeric(t.event <= 5)
  d
}

# Event risk by `time' from survfit(), independent of the code in mediate()
cox_risk <- function(fit, newdata, time) {
  s <- survival::survfit(fit, newdata = newdata, se.fit = FALSE)
  1 - as.numeric(summary(s, times = time, extend = TRUE)$surv)
}

effects <- function(r11, r10, r01, r00) {
  c(d0 = r01 - r00, d1 = r11 - r10, z0 = r10 - r00, z1 = r11 - r01,
    tau = r11 - r00)
}

est <- function(out) {
  unname(c(out$d0, out$d1, out$z0, out$z1, out$tau.coef))
}

cox_mediate <- function(model.m, model.y, mediator = "med", sims = 20, ...) {
  mediate(model.m, model.y, treat = "treat", mediator = mediator, sims = sims,
          boot = TRUE, outcome = "time", eval.time = 3, ...)
}

# Largest difference allowed between mediate() and the reference calculation.
# Effects in these data range from about 0.03 to 0.18 in absolute value.
tol <- 0.01

## ----------------------------------------------------------------------------
## Tests
## ----------------------------------------------------------------------------

test_that("coxph outcome: unsupported inputs are rejected", {
  skip_if_not_installed("survival")
  library(survival)
  d <- sim_cox(300)
  model.m <- lm(med ~ treat + x, data = d)
  model.y <- coxph(Surv(time, event) ~ treat + med + x, data = d)
  run <- function(model.y, ...) {
    mediate(model.m, model.y, treat = "treat", mediator = "med", sims = 5, ...)
  }

  expect_error(run(model.y, eval.time = 3), "'boot' must be 'TRUE'")
  expect_error(run(model.y, boot = TRUE, eval.time = 3), "`outcome' must be supplied")
  for (bad in list(NULL, 0, -1, 50, c(1, 2), "3")) {
    expect_error(run(model.y, boot = TRUE, outcome = "time", eval.time = bad),
                 "eval.time")
  }

  model.s <- coxph(Surv(time, event) ~ treat + med + strata(x > 0), data = d)
  expect_error(run(model.s, boot = TRUE, outcome = "time", eval.time = 3),
               "strata")

  d$start <- 0
  model.ss <- coxph(Surv(start, time, event) ~ treat + med + x, data = d)
  expect_error(run(model.ss, boot = TRUE, outcome = "time", eval.time = 3),
               "unsupported censoring type")

  d$S <- Surv(d$time, d$event)
  model.pre <- coxph(S ~ treat + med + x, data = d)
  expect_error(run(model.pre, boot = TRUE, outcome = "time", eval.time = 3),
               "Surv' used directly")
})

test_that("coxph outcome: effects match g-computation from survfit()", {
  skip_if_not_installed("survival")
  library(survival)
  d <- sim_cox()
  model.m <- lm(med ~ treat + x, data = d)
  # Treatment-mediator interaction, so that d0 != d1 and z0 != z1
  model.y <- coxph(Surv(time, event) ~ treat * med + x, data = d)

  set.seed(101)
  expect_warning(out <- cox_mediate(model.m, model.y), NA)
  expect_s3_class(out, "mediate")
  expect_true(out$INT)

  # Reference: average survfit() risks over repeated mediator draws
  set.seed(201)
  nd <- d[rep(seq_len(nrow(d)), 10), ]
  eps <- rnorm(nrow(nd), 0, summary(model.m)$sigma)
  r <- function(a, a.m) {
    nd$treat <- a.m
    nd$med <- predict(model.m, nd) + eps
    nd$treat <- a
    mean(cox_risk(model.y, nd, 3))
  }
  ref <- effects(r(1, 1), r(1, 0), r(0, 1), r(0, 0))
  expect_lt(max(abs(est(out) - ref)), tol)

  # ACME and ADE decompose the total effect exactly
  expect_equal(unname(out$d1 + out$z0), unname(out$tau.coef))
  expect_equal(unname(out$d0 + out$z1), unname(out$tau.coef))

  # Downstream test of the treatment-mediator interaction uses the same draws
  expect_equal(unname(test.TMint(out)$statistic), unname(out$d1 - out$d0))

  # Effects conditional on a covariate value
  set.seed(102)
  out.x <- cox_mediate(model.m, model.y, covariates = list(x = 1))
  nd$x <- 1
  ref.x <- effects(r(1, 1), r(1, 0), r(0, 1), r(0, 0))
  expect_lt(max(abs(est(out.x) - ref.x)), tol)
  expect_gt(max(abs(ref.x - ref)), 2 * tol)
})

test_that("coxph outcome: binary mediator matches exact g-computation", {
  skip_if_not_installed("survival")
  library(survival)
  d <- sim_cox()
  model.m <- glm(bin ~ treat + x, data = d, family = binomial)
  model.y <- coxph(Surv(time, event) ~ treat + bin + x, data = d)

  set.seed(101)
  out <- cox_mediate(model.m, model.y, mediator = "bin")

  p <- function(a.m) predict(model.m, transform(d, treat = a.m), type = "response")
  r <- function(a, a.m) {
    mean(p(a.m) * cox_risk(model.y, transform(d, treat = a, bin = 1), 3) +
           (1 - p(a.m)) * cox_risk(model.y, transform(d, treat = a, bin = 0), 3))
  }
  ref <- effects(r(1, 1), r(1, 0), r(0, 1), r(0, 0))
  expect_lt(max(abs(est(out) - ref)), tol)
})

test_that("coxph outcome: equivalent model specifications give equal results", {
  skip_if_not_installed("survival")
  library(survival)
  d <- sim_cox()
  model.m <- lm(med ~ treat + x, data = d)
  model.y <- coxph(Surv(time, event) ~ treat + med + x, data = d)
  set.seed(101)
  out <- cox_mediate(model.m, model.y)

  # Factor-coded treatment
  d.f <- d
  d.f$treat <- factor(ifelse(d$treat == 1, "trt", "ctl"), levels = c("ctl", "trt"))
  model.m.f <- lm(med ~ treat + x, data = d.f)
  model.y.f <- coxph(Surv(time, event) ~ treat + med + x, data = d.f)
  set.seed(101)
  out.f <- cox_mediate(model.m.f, model.y.f, control.value = "ctl",
                       treat.value = "trt")
  expect_equal(est(out.f), est(out), tolerance = 1e-6)
  expect_equal(unname(out.f$d0.ci), unname(out$d0.ci), tolerance = 1e-6)

  # Unit weights
  d$w <- 1
  model.m.w <- lm(med ~ treat + x, data = d, weights = w)
  model.y.w <- coxph(Surv(time, event) ~ treat + med + x, data = d, weights = w)
  set.seed(101)
  out.w <- cox_mediate(model.m.w, model.y.w)
  expect_equal(est(out.w), est(out), tolerance = 1e-6)

  # BCa intervals are computed from the same replicates
  set.seed(101)
  out.b <- cox_mediate(model.m, model.y, boot.ci.type = "bca")
  expect_equal(est(out.b), est(out))
  expect_true(all(out.b$tau.ci[1] < out.b$tau.coef, out.b$tau.coef < out.b$tau.ci[2]))
})

test_that("coxph outcome: bootstrap spread matches an independent bootstrap", {
  skip_if_not_installed("survival")
  library(survival)
  d <- sim_cox()
  model.m <- lm(med ~ treat + x, data = d)
  model.y <- coxph(Surv(time, event) ~ treat + med + x, data = d)
  set.seed(101)
  out <- cox_mediate(model.m, model.y, sims = 60)

  # Refit both models on resampled rows and recompute the total effect
  set.seed(301)
  tau.b <- replicate(60, {
    b <- d[sample.int(nrow(d), replace = TRUE), ]
    m.b <- lm(med ~ treat + x, data = b)
    y.b <- coxph(Surv(time, event) ~ treat + med + x, data = b)
    eps <- rnorm(nrow(b), 0, summary(m.b)$sigma)
    r <- function(a) {
      nd <- transform(b, treat = a)
      nd$med <- predict(m.b, nd) + eps
      mean(cox_risk(y.b, nd, 3))
    }
    r(1) - r(0)
  })
  ratio <- sd(out$tau.sims) / sd(tau.b)
  expect_gt(ratio, 0.7)
  expect_lt(ratio, 1.4)
})

test_that("survreg outcome with bootstrap still runs", {
  skip_if_not_installed("survival")
  library(survival)
  d <- sim_cox(300)
  model.m <- lm(med ~ treat + x, data = d)
  model.y <- survreg(Surv(time, event) ~ treat + med + x, data = d)
  set.seed(101)
  out <- mediate(model.m, model.y, treat = "treat", mediator = "med", sims = 5,
                 boot = TRUE, outcome = "time")
  expect_true(all(is.finite(est(out))))
  expect_equal(unname(out$d1 + out$z0), unname(out$tau.coef))
})
