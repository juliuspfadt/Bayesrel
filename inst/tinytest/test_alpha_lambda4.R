# Frequentist alpha, and lambda4 in both the frequentist and the Bayesian version.
# Expected values are computed here from first principles instead of being hardcoded from a
# seeded run, so they hold across platforms and R versions.

data(asrm, package = "Bayesrel")
data(asrm_mis, package = "Bayesrel")
data(upps, package = "Bayesrel")

alphaByHand <- function(C) {
  p <- ncol(C)
  p / (p - 1) * (1 - sum(diag(C)) / sum(C))
}

# lambda4 is the largest split-half coefficient over all ways of dividing the items in two
lambda4ByHand <- function(C) {
  best <- 0
  for (k in seq_len(floor(ncol(C) / 2))) {
    for (half in combn(ncol(C), k, simplify = FALSE)) {
      best <- max(best, 4 * sum(C[half, -half]) / sum(C))
    }
  }
  best
}

# Bonett & Wright (2015) interval, with the sampling variance of alpha derived by the delta method
alphaIntervalByHand <- function(C, n, interval) {
  p <- ncol(C)
  total <- sum(C)
  # gradient of alpha with respect to the covariance matrix
  G <- p / (p - 1) * (sum(diag(C)) * matrix(1, p, p) / total^2 - diag(p) / total)
  variance <- 2 * sum(diag(G %*% C %*% G %*% C)) / (n - 3)
  a <- alphaByHand(C)
  z <- qnorm(1 - (1 - interval) / 2)
  1 - exp(log(1 - a) - log(n / (n - 1)) + c(z, -z) * sqrt(variance / (1 - a)^2))
}

bootstrapBounds <- function(x, interval = .95) {
  as.numeric(quantile(x, probs = c((1 - interval) / 2, 1 - (1 - interval) / 2)))
}

C <- cov(asrm)
n <- nrow(asrm)
items <- seq_len(ncol(asrm))


# Frequentist alpha with the analytic interval
for (level in c(.95, .90)) {
  ee <- strel(asrm, estimates = "alpha", Bayes = FALSE, interval = level)
  expect_equal(ee$freq$est$freq_alpha, alphaByHand(C))
  expect_equal(c(ee$freq$conf$low$freq_alpha, ee$freq$conf$up$freq_alpha),
               alphaIntervalByHand(C, n, level))
}


# Frequentist alpha and lambda4 with non-parametric and parametric bootstrap intervals
centered <- scale(asrm, scale = FALSE)
for (parametric in c(FALSE, TRUE)) {
  set.seed(1234)
  ee <- strel(asrm, estimates = c("alpha", "lambda4"), Bayes = FALSE, n.boot = 50,
              alpha.int.analytic = FALSE, para.boot = parametric, item.dropped = TRUE)

  # every requested bootstrap sample is there and is drawn the way the chosen method says
  set.seed(1234)
  expect_equal(dim(ee$freq$covsamp), c(50L, ncol(C), ncol(C)))
  for (i in 1:50) {
    bootSample <- if (parametric) {
      MASS::mvrnorm(n, colMeans(centered), cov(centered))
    } else {
      centered[sample.int(n, n, replace = TRUE), ]
    }
    expect_equivalent(ee$freq$covsamp[i, , ], cov(bootSample))
  }

  alphaBoot <- apply(ee$freq$covsamp, 1, alphaByHand)
  lambda4Boot <- apply(ee$freq$covsamp, 1, lambda4ByHand)

  expect_equal(ee$freq$est$freq_alpha, alphaByHand(C))
  expect_equal(ee$freq$boot$alpha, alphaBoot)
  expect_equal(as.numeric(c(ee$freq$conf$low$freq_alpha, ee$freq$conf$up$freq_alpha)),
               bootstrapBounds(alphaBoot))
  expect_equal(as.numeric(ee$freq$ifitem$alpha),
               sapply(items, function(i) alphaByHand(C[-i, -i])))

  expect_equal(as.numeric(ee$freq$est$freq_lambda4), lambda4ByHand(C))
  expect_equal(as.numeric(ee$freq$boot$lambda4), lambda4Boot)
  expect_equal(as.numeric(c(ee$freq$conf$low$freq_lambda4, ee$freq$conf$up$freq_lambda4)),
               bootstrapBounds(lambda4Boot))
  expect_equal(as.numeric(ee$freq$ifitem$lambda4),
               sapply(items, function(i) lambda4ByHand(C[-i, -i])))
}


# Missing data, pairwise and listwise
ee <- strel(asrm_mis, estimates = c("alpha", "lambda4"), Bayes = FALSE, n.boot = 20)
pairwiseCov <- cov(asrm_mis, use = "pairwise.complete.obs")
expect_equal(ee$freq$est$freq_alpha, alphaByHand(pairwiseCov))
expect_equal(as.numeric(ee$freq$est$freq_lambda4), lambda4ByHand(pairwiseCov))

ee <- strel(asrm_mis, estimates = c("alpha", "lambda4"), Bayes = FALSE, n.boot = 20,
            missing = "listwise")
complete <- na.omit(asrm_mis)
expect_equal(ee$complete, nrow(complete))
expect_equal(ee$freq$est$freq_alpha, alphaByHand(cov(complete)))
expect_equal(c(ee$freq$conf$low$freq_alpha, ee$freq$conf$up$freq_alpha),
             alphaIntervalByHand(cov(complete), nrow(complete), .95))
expect_equal(as.numeric(ee$freq$est$freq_lambda4), lambda4ByHand(cov(complete)))


# A covariance matrix as input
ee <- strel(cov.mat = C, n.obs = n, estimates = c("alpha", "lambda4"), Bayes = FALSE, n.boot = 20)
expect_equal(ee$freq$est$freq_alpha, alphaByHand(C))
expect_equal(as.numeric(ee$freq$est$freq_lambda4), lambda4ByHand(C))


# Bayesian lambda4 is lambda4 applied to each posterior draw of the covariance matrix
set.seed(1234)
ee <- strel(asrm, estimates = "lambda4", freq = FALSE, item.dropped = TRUE, n.iter = 100,
            n.chains = 2, disableMcmcCheck = TRUE)
draws <- ee$Bayes$covsamp # chains x samples x items x items
expected <- apply(draws, c(1, 2), lambda4ByHand)

expect_equal(as.numeric(ee$Bayes$samp$Bayes_lambda4), as.numeric(expected))
expect_equal(ee$Bayes$est$Bayes_lambda4, mean(expected))
expect_equal(c(ee$Bayes$cred$low$Bayes_lambda4, ee$Bayes$cred$up$Bayes_lambda4),
             as.numeric(coda::HPDinterval(coda::mcmc(as.vector(expected)), prob = .95)))
expect_equal(as.numeric(ee$Bayes$ifitem$est$lambda4),
             sapply(items, function(i) mean(apply(draws[, , -i, -i], c(1, 2), lambda4ByHand))))


# From 15 items on, lambda4 is searched heuristically instead of exhaustively
large <- na.omit(upps)[, 1:15]
set.seed(1234)
ee <- strel(large, estimates = "lambda4", Bayes = FALSE, n.boot = 2)
largeCov <- cov(large)
splits <- unlist(lapply(1:7, function(k) {
  combn(15, k, function(half) 4 * sum(largeCov[half, -half]) / sum(largeCov))
}))
heuristic <- as.numeric(ee$freq$est$freq_lambda4)
# it must be the coefficient of an actual split, and close to the best one
expect_true(min(abs(splits - heuristic)) < 1e-8)
expect_true(heuristic >= max(splits) - .001)
