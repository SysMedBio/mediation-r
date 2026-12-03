# mediation (development version)

## New features
- `mediate()` now accepts Cox proportional hazards outcome models (`coxph` from the `survival` package) with `boot = TRUE`. Effects are differences in the probability of the event by a follow-up time given in the new `eval.time` argument.
- `mediate()` now accepts several continuous mediators considered jointly, with `boot = TRUE`. The mediator model is a multivariate linear model, e.g. `lm(cbind(m1, m2) ~ treat + x)`, and `mediator` is a character vector naming all of its responses. The mediation effects refer to the whole set of mediators taken together; the contributions of individual mediators are not separated. Available for `lm`, `glm` and `coxph` outcome models.

# mediation 4.5.0

A minor update that introduces a number of additional features.

## New features
- A new function `mediate_tsls()` that conducts mediation analysis using an instrumental variable estimator
- In `mediate()`, the `boot = TRUE` option now makes use of the `boot()` function in the `boot` package to implement nonparametric Bayesian bootstrap. Users may also pass arguments to the `boot()` function in the `boot` package e.g. `parallel` or `ncpus`.
- For `mediate()`, add a `use_speed` option to re-fit `lm` and `glm` models using functions from the `speedglm` package when nonparametric bootstrap is used.

## Bug fixes
- Fixed a bug that may cause the package to fail to load when the `system.file()` function from `base` is written over by other packages e.g. `pkgload`.