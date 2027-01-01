# print and summary methods. The printed numbers are compared with the result object, so no
# reference values are hardcoded.

data(asrm, package = "Bayesrel")
data(asrm_mis, package = "Bayesrel")
data(upps, package = "Bayesrel")

# fix how numbers are printed so that they can be read back, and keep tables from wrapping
oldOptions <- options(width = 200, digits = 7, scipen = 0, OutDec = ".", max.print = 99999)

printed <- function(x) capture.output(print(x))

# the numbers on the line that starts with `label`
rowValues <- function(lines, label) {
  line <- lines[startsWith(lines, paste0(label, " "))][1]
  scan(text = substring(line, nchar(label) + 1), quiet = TRUE)
}

# point estimate and interval bounds of one coefficient, rounded as they are printed
resultRow <- function(ee, name) {
  parts <- if (startsWith(name, "Bayes")) {
    list(ee$Bayes$est, ee$Bayes$cred$low, ee$Bayes$cred$up)
  } else {
    list(ee$freq$est, ee$freq$conf$low, ee$freq$conf$up)
  }
  round(sapply(parts, function(x) as.numeric(x[[name]])), 5)
}


# strel: Bayesian only, frequentist only, and both -----------------------------------------
set.seed(1234)
both <- strel(asrm, estimates = c("alpha", "lambda4"), n.iter = 100, n.chains = 2, n.boot = 50,
              disableMcmcCheck = TRUE)
bayes <- strel(asrm, estimates = c("alpha", "lambda4"), n.iter = 100, n.chains = 2, freq = FALSE,
               disableMcmcCheck = TRUE)
freq <- strel(asrm, estimates = c("alpha", "lambda4"), Bayes = FALSE, n.boot = 50)

for (ee in list(both, bayes, freq)) {
  coefficients <- c(names(ee$Bayes$est), names(ee$freq$est))
  for (object in list(ee, summary(ee))) {
    out <- printed(object)
    expect_equal(out[1], "Call: ")
    expect_true(any(grepl("point est +95 ?% CI lower +95 ?% CI upper", out)))
    expect_equal(sum(grepl("^(Bayes|freq)_", out)), length(coefficients))
    for (name in coefficients) {
      expect_equal(rowValues(out, name), resultRow(ee, name), tolerance = 1e-5)
    }
  }
}

posteriorNote <- "Bayesian point est is the posterior mean "
expect_true(posteriorNote %in% printed(summary(bayes)))
expect_false(posteriorNote %in% printed(summary(freq)))

expect_inherits(summary(both), "summary.strel")
expect_equal(unclass(summary(both)), unclass(both))

# the interval level is taken from the object
expect_true(any(grepl("90% CI lower +90% CI upper",
                      printed(summary(strel(asrm, estimates = "alpha", Bayes = FALSE,
                                            interval = .9))))))

nothing <- strel(asrm, estimates = "alpha", freq = FALSE, Bayes = FALSE)
expect_warning(print(nothing), "no estimates calculated")


# summary of the if-item-dropped statistics ------------------------------------------------
set.seed(1234)
ee <- strel(asrm, estimates = c("alpha", "lambda4"), n.iter = 100, n.chains = 2, n.boot = 50,
            item.dropped = TRUE, disableMcmcCheck = TRUE)
out <- printed(summary(ee))
itemRows <- c("original", paste0("x", 1:5))

# the six rows below a heading and its column names
itemTable <- function(lines, heading) {
  rows <- lines[which(lines == heading) + 1 + seq_along(itemRows)]
  values <- do.call(rbind, lapply(strsplit(rows, " +"), function(x) as.numeric(x[-1])))
  rownames(values) <- sub(" .*", "", rows)
  values
}

for (estimate in c("alpha", "lambda4")) {
  heading <- paste0("Bayesian ", estimate, " if item dropped: ")
  expect_true(grepl("point est +95% CI lower +95% CI upper", out[which(out == heading) + 1]))
  table <- itemTable(out, heading)
  expect_equal(rownames(table), itemRows)
  expect_equivalent(table,
                    rbind(resultRow(ee, paste0("Bayes_", estimate)),
                          cbind(round(as.numeric(ee$Bayes$ifitem$est[[estimate]]), 5),
                                round(ee$Bayes$ifitem$cred[[estimate]], 5))),
                    tolerance = 1e-5)
}

table <- itemTable(out, "Frequentist point estimate if item dropped: ")
expect_equal(rownames(table), itemRows)
expect_equivalent(table,
                  sapply(c("alpha", "lambda4"), function(estimate) {
                    c(resultRow(ee, paste0("freq_", estimate))[1],
                      round(as.numeric(ee$freq$ifitem[[estimate]]), 5))
                  }),
                  tolerance = 1e-5)


# notes about missing data and about the fallback from cfa to pfa --------------------------
out <- printed(summary(freq))
expect_false(any(grepl("Missing data handling", out)))

ee <- strel(asrm_mis, estimates = "alpha", Bayes = FALSE, missing = "listwise")
out <- printed(summary(ee))
expect_true(any(grepl("using listwise deletion", out)))
expect_true(as.character(ee$complete) %in% out)

ee <- strel(asrm_mis, estimates = "alpha", Bayes = FALSE)
expect_true("Missing data handling: using pairwise complete cases" %in% printed(summary(ee)))

set.seed(1234)
ee <- strel(asrm, estimates = "omega", Bayes = FALSE)
expect_false(any(grepl("cfa did not find a solution", printed(summary(ee)))))
# set the flags that a failing cfa leaves behind
ee$freq$omega.pfa <- TRUE
ee$freq$omega.error <- TRUE
expect_true(any(grepl("cfa did not find a solution", printed(summary(ee)))))

# with three items each if-item-dropped model has two, which a cfa cannot identify, so those
# estimates come from pfa while the estimate for the whole scale still comes from cfa
itemNote <- paste("frequentist omega method for item.dropped statistic is pfa because the cfa",
                  "did not find a solution")
set.seed(1234)
ee <- strel(na.omit(upps)[, 1:3], estimates = "omega", Bayes = FALSE, item.dropped = TRUE)
expect_true(ee$freq$omega.item.error)
expect_true(itemNote %in% printed(summary(ee)))

set.seed(1234)
ee <- strel(asrm, estimates = "omega", Bayes = FALSE, item.dropped = TRUE)
expect_false(itemNote %in% printed(summary(ee)))


# interval bounds that are NA are printed as such, without a warning -------------------------
# a single bootstrap sample leaves no interval
ee <- strel(asrm, estimates = "lambda2", Bayes = FALSE, n.boot = 1)
expect_true(all(is.na(unlist(ee$freq$conf))))
for (object in list(ee, summary(ee))) {
  expect_silent(out <- printed(object))
  expect_equal(rowValues(out, "freq_lambda2"),
               c(round(ee$freq$est$freq_lambda2, 5), NA, NA), tolerance = 1e-5)
}


# bomegas and multiFit ---------------------------------------------------------------------
set.seed(1234)
ee <- bomegas(upps, n.factors = 5, n.iter = 100, n.burnin = 20, n.chains = 2,
              missing = "listwise", disableMcmcCheck = TRUE)
out <- printed(ee)
expect_true(any(grepl("posterior mean +95% CI lower +95% CI upper", out)))
expect_equivalent(rowValues(out, "omega_t"), round(c(ee$omega_t$mean, ee$omega_t$cred), 5),
                  tolerance = 1e-5)
expect_equivalent(rowValues(out, "omega_h"), round(c(ee$omega_h$mean, ee$omega_h$cred), 5),
                  tolerance = 1e-5)
expect_true(paste0("Complete cases: ", ee$complete_cases) %in% out)

ff <- multiFit(ee, upps, ppc = FALSE, cutoff = .06)
out <- printed(ff)
expect_equal(out, printed(list(LR = ff$LR, BSRMR = ff$srmr_pointEst, BRMSEA = ff$rmsea_pointEst,
                               BRMSEA_90_CI = ff$rmsea_ci, "p(BRMSEA<0.06)" = ff$p_rmsea)))

mod <- "
f1 =~ U17_r + U22_r + U29_r + U34_r
f2 =~ U4 + U14 + U19 + U27
f3 =~ U6 + U16 + U28 + U48
f4 =~ U23_r + U31_r + U36_r + U46_r
f5 =~ U10_r + U20_r + U35_r + U52_r
"
set.seed(1234)
ee <- bomegas(upps, model = mod, model.type = "correlated", n.iter = 100, n.burnin = 20,
              n.chains = 2, disableMcmcCheck = TRUE)
out <- printed(ee)
expect_true(any(startsWith(out, "omega_t ")))
expect_false(any(startsWith(out, "omega_h ")))
expect_false(any(grepl("Complete cases", out)))


# omegasCFA --------------------------------------------------------------------------------
ee <- omegasCFA(upps, model = mod, missing = "listwise", fit.measures = TRUE)
out <- printed(ee)
expect_true(any(grepl("point est +95% CI lower +95% CI upper", out)))
expect_equivalent(rowValues(out, "omega_t"), round(c(ee$omega_t$est, ee$omega_t$conf), 5),
                  tolerance = 1e-5)
expect_equivalent(rowValues(out, "omega_h"), round(c(ee$omega_h$est, ee$omega_h$conf), 5),
                  tolerance = 1e-5)
expect_true(paste0("Complete cases: ", ee$complete_cases) %in% out)
expect_true("Fit measures:" %in% out)
expect_equivalent(rowValues(out, "df"), ee$model$fit.measures[["df"]])
expect_false(any(startsWith(out, "Warning:")))

ee <- omegasCFA(upps, model = mod, model.type = "correlated", missing = "listwise")
out <- printed(ee)
expect_true(any(startsWith(out, "omega_t ")))
expect_false(any(startsWith(out, "omega_h ")))
expect_false("Fit measures:" %in% out)

# the diagnostic warnings, with two group factors (see test_omegas.R)
mod2 <- "f1 =~ U17_r + U22_r + U29_r + U34_r
f2 =~ U4 + U14 + U19 + U27"
ee <- suppressWarnings(omegasCFA(upps[, 1:8], model = mod2, missing = "listwise",
                                 fit.measures = TRUE))
expect_silent(out <- printed(ee))
expect_true("Warning: standard errors unavailable, the model is likely not identified." %in% out)
expect_equivalent(rowValues(out, "omega_t"), c(round(ee$omega_t$est, 5), NA, NA), tolerance = 1e-5)
expect_equivalent(rowValues(out, "omega_h"), c(round(ee$omega_h$est, 5), NA, NA), tolerance = 1e-5)

ee <- suppressWarnings(omegasCFA(upps[, 1:8], model = mod2, model.type = "bi-factor",
                                 missing = "listwise"))
expect_true("Warning: the solution is inadmissible." %in% printed(ee))

ee$diagnostics$converged <- FALSE
expect_true("Warning: the factor model did not converge." %in% printed(ee))

options(oldOptions)
