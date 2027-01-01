# Frequentist omega with a bootstrapped interval: only the interval comes from the bootstrap,
# the fitted model and its fit measures are those of the data.

data(asrm, package = "Bayesrel")
data(asrm_mis, package = "Bayesrel")

omegaAnalytic <- function(data) strel(data, estimates = "omega", Bayes = FALSE)
omegaBoot <- function(data, seed, ...) {
  set.seed(seed)
  strel(data, estimates = "omega", Bayes = FALSE, omega.int.analytic = FALSE, ...)
}

# non-parametric, parametric, and with missing data
cases <- list(list(data = asrm, para.boot = FALSE),
              list(data = asrm, para.boot = TRUE),
              list(data = asrm_mis, para.boot = FALSE))

for (case in cases) {
  analytic <- omegaAnalytic(case$data)
  boot <- omegaBoot(case$data, 1234, para.boot = case$para.boot, n.boot = 10)

  expect_equal(boot$freq$est$freq_omega, analytic$freq$est$freq_omega)
  expect_equal(boot$freq$omega_fit, analytic$freq$omega_fit)
  expect_equal(lavaan::parameterestimates(boot$freq$fit.object)$est,
               lavaan::parameterestimates(analytic$freq$fit.object)$est)
  expect_equal(as.numeric(c(boot$freq$conf$low$freq_omega, boot$freq$conf$up$freq_omega)),
               as.numeric(quantile(boot$freq$boot$omega, c(.025, .975), na.rm = TRUE)))
}


# with few observations some bootstrap samples cannot be fitted. When the last one was such a
# sample, strel() stopped with an error. Try seeds until that situation has come up
small <- asrm[1:20, ]
analytic <- omegaAnalytic(small)
for (seed in 1:30) {
  boot <- omegaBoot(small, seed, n.boot = 10)
  expect_equal(boot$freq$omega_fit, analytic$freq$omega_fit)
  lastFailed <- is.na(boot$freq$boot$omega[10])
  if (lastFailed) break
}
expect_true(lastFailed) # otherwise the situation was not tested
