# Frequentist omega falls back from cfa to pfa when lavaan warns. Rows without any value are
# removed beforehand, and warnings about the variances are exempt if lavaan rescales such data.

data(asrm, package = "Bayesrel")
data(asrm_mis, package = "Bayesrel")

omega <- function(data, ...) strel(data, estimates = "omega", Bayes = FALSE, ...)
usedCfa <- function(ee) !isTRUE(ee$freq$omega.pfa)

clean <- omega(asrm)
expect_true(usedCfa(clean))

# older versions of lavaan do not rescale and can then return a wrong solution
rescales <- !is.null(lavaan::lavOptions()$rescale.data)


# a row without any value: everything is as for the data without the row
blankRow <- asrm
blankRow[1, ] <- NA
ee <- omega(blankRow)
without <- omega(asrm[-1, ])
expect_true(usedCfa(ee))
expect_equal(ee$freq$est$freq_omega, without$freq$est$freq_omega)
expect_equal(ee$freq$conf, without$freq$conf)
expect_equal(ee$freq$omega_fit, without$freq$omega_fit)


# one item on a much larger scale: its loading and residual variance scale along with it, and the
# standardized residuals stay the same
scaled <- asrm
scaled[, 1] <- scaled[, 1] * 100
estimates <- lavaan::parameterestimates(clean$freq$fit.object)
loadings <- estimates$est[estimates$op == "=~"]
residuals <- estimates$est[estimates$op == "~~" & estimates$lhs != "f1"]
weight <- c(100, 1, 1, 1, 1)
ee <- omega(scaled)
if (rescales) {
  expect_true(usedCfa(ee))
  expect_equal(ee$freq$est$freq_omega,
               sum(weight * loadings)^2 / (sum(weight * loadings)^2 + sum(weight^2 * residuals)),
               tolerance = 1e-3)
  expect_equal(ee$freq$omega_fit[["srmr"]], clean$freq$omega_fit[["srmr"]], tolerance = 1e-3)
} else {
  expect_false(usedCfa(ee))
}

# with variances close to zero lavaan can report a wrong SRMR, so there the warning counts
tiny <- asrm * 1e-5
tiny[, 1] <- tiny[, 1] * 100
expect_false(usedCfa(omega(tiny)))


# very large variances: omega does not depend on the unit the items are measured in. No warnings
# about them may get through, and the bootstrap must not add a note for every sample
if (rescales) {
  expect_silent(ee <- omega(asrm_mis * 2000))
  expect_true(usedCfa(ee))
  expect_equal(ee$freq$est$freq_omega, omega(asrm_mis)$freq$est$freq_omega, tolerance = 1e-3)
  # here the robust fit measures, which are not returned, would warn
  expect_silent(omega(asrm_mis * 1e8))

  countNotes <- function(expr) {
    notes <- 0
    withCallingHandlers(expr, message = function(m) {
      notes <<- notes + 1
      invokeRestart("muffleMessage")
    })
    notes
  }
  expect_equal(countNotes(ee <- omega(asrm * 2000, omega.int.analytic = FALSE, n.boot = 5)),
               countNotes(omega(asrm * 2000)))
  expect_false(anyNA(ee$freq$boot$omega))
}


# empty rows do not count towards the size of the bootstrap samples: one of them or thirty
# give the same samples
blank <- asrm[rep(1, 30), ]
blank[] <- NA
for (parametric in c(FALSE, TRUE)) {
  set.seed(1234)
  one <- omega(rbind(asrm, blank[1, ]), omega.int.analytic = FALSE, para.boot = parametric,
               n.boot = 10)
  set.seed(1234)
  many <- omega(rbind(asrm, blank), omega.int.analytic = FALSE, para.boot = parametric,
                n.boot = 10)
  expect_true(usedCfa(many))
  expect_equal(many$freq$boot$omega, one$freq$boot$omega)
}


# a row with a single value is empty once that item is dropped
oneValue <- asrm
oneValue[1, -1] <- NA
ee <- omega(oneValue, item.dropped = TRUE)
expect_true(usedCfa(ee))
expect_null(ee$freq$omega.item.error)


# other warnings still count, also when there are empty rows. A near-duplicate item gives a
# negative residual variance
twin <- asrm
twin[, 5] <- twin[, 4] + rep(c(0, 0, 0, 1), length.out = nrow(twin)) * .05
expect_true(omega(twin)$freq$omega.error)
twin[1, ] <- NA
expect_true(omega(twin)$freq$omega.error)
