# Tests for normIndiv()
#
# Model: dA/dt = -k*A + u(t), A(0) = 0, observed y = A with constant error s.
# Each individual (condition) has its own constant forcing u, such that
# A(t) = u/k * (1 - exp(-k*t)) is known analytically.

setup_normIndiv_example <- function() {
  odes <- eqnvec(A = "-k*A + u")
  model <- odemodel(odes, forcings = "u", modelname = paste0("normIndiv_test_", sample(1e6, 1)), compile = TRUE)
  x <- Xs(model, optionsOde = list(method = "lsoda", rtol = 1e-10, atol = 1e-10),
          optionsSens = list(method = "lsoda", rtol = 1e-10, atol = 1e-10))
  g <- Y(c(y = "A"), x, attach.input = FALSE, compile = TRUE, modelname = paste0("normIndiv_test_obs_", sample(1e6, 1)))
  e <- Y(c(y = "s"), g, attach.input = FALSE, compile = TRUE, modelname = paste0("normIndiv_test_err_", sample(1e6, 1)))
  p <- P(c(A = "0", k = "exp(k + ETA_k)", s = "exp(s)"), compile = FALSE)

  times <- c(0.5, 1, 2, 5, 10)
  uvalues <- c("1" = 1, "2" = 2)
  data <- do.call(rbind, lapply(names(uvalues), function(cn) {
    data.frame(name = "y", time = times, value = uvalues[[cn]]*(1 - exp(-0.3*times)) + 0.01,
               sigma = NA, condition = cn, stringsAsFactors = FALSE)
  }))
  datalist <- as.datalist(data, split.by = "condition")

  forcings <- lapply(uvalues, function(u) data.frame(name = "u", time = c(0, 20), value = u))
  fixed.grid <- data.frame(partask = "Initial", parname = "A", "1" = 0, "2" = 0, check.names = FALSE, stringsAsFactors = FALSE)

  list(model = model, x = x, g = g, e = e, p = p, datalist = datalist, forcings = forcings,
       fixed.grid = fixed.grid, uvalues = uvalues)
}


test_that("normIndiv uses individual forcings", {
  skip_on_cran()
  ex <- local({
    wd <- getwd(); on.exit(setwd(wd))
    setwd(tempdir())
    setup_normIndiv_example()
  })

  obj <- normIndiv(data = ex$datalist, prd0 = ex$g*ex$x*ex$p, errmodel = ex$e,
                   forcings = ex$forcings, iiv = "ETA_k",
                   fixed.grid = ex$fixed.grid, nauxtimes = 10)

  expect_setequal(getParameters(obj), c("k", "s", "ETA_k_1", "ETA_k_2"))

  pars <- c(k = log(0.3), s = log(0.1), ETA_k_1 = 0.1, ETA_k_2 = -0.2)
  out <- obj(pars, returnResiduals = TRUE)

  # Predictions coincide with analytic solution for individual forcings
  res <- out$residuals
  kind <- exp(pars[["k"]] + c("1" = pars[["ETA_k_1"]], "2" = pars[["ETA_k_2"]]))
  analytic <- ex$uvalues[as.character(res$condition)]/kind[as.character(res$condition)] *
    (1 - exp(-kind[as.character(res$condition)]*res$time))
  expect_equal(unname(res$prediction), unname(analytic), tolerance = 1e-6)

  # Objective value equals -2LL computed by hand
  sigma <- exp(pars[["s"]])
  expected <- sum(((res$value - analytic)/sigma)^2 + log(2*pi*sigma^2))
  expect_equal(out$value, expected, tolerance = 1e-6)

  # Gradient coincides with finite differences
  f <- function(q) obj(q, deriv = FALSE)$value
  h <- 1e-5
  fd <- vapply(seq_along(pars), function(i) {
    dp <- replace(0*pars, i, h)
    (f(pars + dp) - f(pars - dp))/(2*h)
  }, 0)
  expect_equal(unname(out$gradient[names(pars)]), fd, tolerance = 1e-4)

  # Forcings of prd0 are restored after evaluation
  expect_null(controls(ex$x, name = "forcings"))
})


test_that("normIndiv checks forcings argument", {
  skip_on_cran()
  ex <- local({
    wd <- getwd(); on.exit(setwd(wd))
    setwd(tempdir())
    setup_normIndiv_example()
  })

  # Forcings missing for condition "2"
  expect_error(
    normIndiv(data = ex$datalist, prd0 = ex$g*ex$x*ex$p, errmodel = ex$e,
              forcings = ex$forcings["1"], iiv = "ETA_k", fixed.grid = ex$fixed.grid),
    "No forcings provided"
  )

  # Not a named list
  expect_error(
    normIndiv(data = ex$datalist, prd0 = ex$g*ex$x*ex$p, errmodel = ex$e,
              forcings = ex$forcings[[1]], iiv = "ETA_k", fixed.grid = ex$fixed.grid),
    "must be a named list"
  )

  # prd0 without forcings
  expect_error(
    normIndiv(data = ex$datalist, prd0 = ex$p, errmodel = NULL,
              forcings = ex$forcings, iiv = "ETA_k", fixed.grid = ex$fixed.grid),
    "does not contain a prediction function"
  )
})


test_that("normIndiv with piecewise constant forcings (last observation carried forward)", {
  skip_on_cran()
  ex <- local({
    wd <- getwd(); on.exit(setwd(wd))
    setwd(tempdir())
    setup_normIndiv_example()
  })

  # Piecewise constant forcing (consistent with MONOLIX regressors):
  # value holds from its record until the next record, constant extrapolation after the last record
  ex$x <- Xs(ex$model,
             optionsOde = list(method = "lsoda", rtol = 1e-10, atol = 1e-10),
             optionsSens = list(method = "lsoda", rtol = 1e-10, atol = 1e-10),
             fcontrol = list(method = "constant", f = 0, rule = 2))
  # Condition 1: u = 1 until t = 3, then u = 2. Condition 2: u = 2 until t = 3, then u = 0.5
  steps <- list("1" = c(1, 2), "2" = c(2, 0.5))
  forcings <- lapply(steps, function(u) data.frame(name = "u", time = c(0, 3), value = u))

  obj <- normIndiv(data = ex$datalist, prd0 = ex$g*ex$x*ex$p, errmodel = ex$e,
                   forcings = forcings, iiv = "ETA_k",
                   fixed.grid = ex$fixed.grid, nauxtimes = 10)

  pars <- c(k = log(0.3), s = log(0.1), ETA_k_1 = 0.1, ETA_k_2 = -0.2)
  out <- obj(pars, returnResiduals = TRUE)
  res <- out$residuals

  kind <- exp(pars[["k"]] + c("1" = pars[["ETA_k_1"]], "2" = pars[["ETA_k_2"]]))
  analytic <- mapply(function(cn, t) {
    k <- kind[[cn]]; u <- steps[[cn]]
    if (t < 3) return(u[1]/k*(1 - exp(-k*t)))
    A3 <- u[1]/k*(1 - exp(-k*3))
    A3*exp(-k*(t - 3)) + u[2]/k*(1 - exp(-k*(t - 3)))
  }, as.character(res$condition), res$time)
  expect_equal(unname(res$prediction), unname(analytic), tolerance = 1e-6)
})
