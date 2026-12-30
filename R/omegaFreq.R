# gives freq omega, and loadings and errors
#

omegaFreqData <- function(
  data,
  interval,
  omega.int.analytic,
  pairwise,
  n.boot = 1e3,
  parametric = FALSE,
  callback = function(){}) {

  # rows without any value carry no information. Left in, lavaan warns about them, and the
  # parametric bootstrap would draw too many observations
  empty <- rowSums(!is.na(data)) == 0
  if (any(empty)) {
    data <- data[!empty, , drop = FALSE]
    # without other gaps these are complete data
    pairwise <- pairwise && anyNA(data)
  }

  p <- ncol(data)
  n <- nrow(data)
  file <- lavOneFile(data)
  colnames(data) <- file$names

  lam_names <- paste("l", 1:p, sep = "")
  err_names <- paste("e", 1:p, sep = "")
  model <- paste0("f1 =~ ")
  loadings <- paste(paste(lam_names, "*", file$names, sep = ""),
                    collapse = " + ")
  errors <- paste(paste(file$names, " ~~ ", err_names, "*",
                        file$names, sep = ""), collapse = "\n")
  sum_loads <- paste("loading :=", paste(lam_names, collapse = " + "),
                     "\n")
  sum_errs <- paste("error :=", paste(err_names, collapse = " + "),
                    "\n")
  omega <- "omega := (loading^2) / ((loading^2) + error) \n"
  mod <- paste(model, loadings, "\n", errors,
               "\n", sum_loads, sum_errs, omega)

  if (pairwise) {
    fit <- fitmodelMis(mod, data)
  } else {
    fit <- fitmodel(mod, data)
  }

  if (is.null(fit)) {
    return(list(omega = NA, fit.object = NULL))
  } else {
    params <- lavaan::parameterestimates(fit, level = interval)
    omega <- params$est[params$lhs == "omega"]
    if (omega.int.analytic) {
      om_low <- params$ci.lower[params$lhs == "omega"]
      om_up <- params$ci.upper[params$lhs == "omega"]
      om_obj <- NA
    } else { # omega cfa with bootstrapping:
      if (parametric) {
        if (pairwise) {
          cc <- cov(data, use = "pairwise.complete.obs")
        } else {
          cc <- cov(data)
        }
        om_obj <- numeric(n.boot)
        for (i in 1:n.boot){
          boot_data <- MASS::mvrnorm(n, colMeans(data, na.rm = TRUE), cc)
          boot_fit <- suppressMessages(fitmodel(mod, boot_data))
          callback()
          if (!is.null(boot_fit)) {
            params <- lavaan::parameterestimates(boot_fit, level = interval)
            om_obj[i] <- params$est[params$lhs == "omega"]
          } else {
            om_obj[i] <- NA
          }
        }

        if (sum(!is.na(om_obj)) > 1) {
          om_low <- quantile(om_obj, prob = (1 - interval) / 2, na.rm = TRUE)
          om_up <- quantile(om_obj, prob = interval + (1 - interval) / 2, na.rm = TRUE)
        } else {
          om_low <- NA
          om_up <- NA
          om_obj <- NA
        }

      } else { # bootstrap non parametric

        om_obj <- numeric(n.boot)
        for (i in 1:n.boot){
          boot_data <- as.matrix(data[sample.int(n, size = n, replace = TRUE), ])
          if (pairwise) {
            boot_fit <- suppressMessages(fitmodelMis(mod, boot_data))
          } else {
            boot_fit <- suppressMessages(fitmodel(mod, boot_data))
          }
          callback()
          if (!is.null(boot_fit)) {
            params <- lavaan::parameterestimates(boot_fit, level = interval)
            om_obj[i] <- params$est[params$lhs=="omega"]
          } else {
            om_obj[i] <- NA
          }
        }

        if (sum(!is.na(om_obj)) > 1) {
          om_low <- quantile(om_obj, prob = (1 - interval) / 2, na.rm = TRUE)
          om_up <- quantile(om_obj, prob = interval + (1 - interval) / 2, na.rm = TRUE)
        } else {
          om_low <- NA
          om_up <- NA
          om_obj <- NA
        }
      }
    }

    # only the measures that are returned: computing the robust ones can raise warnings
    fit_tmp <- lavaan::fitMeasures(fit, c("chisq", "df", "pvalue", "rmsea", "rmsea.ci.lower",
                                          "rmsea.ci.upper", "srmr"),
                                   fm.args = list(robust = FALSE))
    indic <- c(fit_tmp["chisq"], fit_tmp["df"], fit_tmp["pvalue"],
               fit_tmp["rmsea"], fit_tmp["rmsea.ci.lower"], fit_tmp["rmsea.ci.upper"],
               fit_tmp["srmr"])
  }
  return(list(omega = omega, omega_lower = om_low, omega_upper = om_up, indices = indic, fit.object = fit,
              omega_boot = om_obj))
}


# lavaan warns about very large or very unequal variances. These reflect the items' scales and the
# solution is usable, provided lavaan rescales such data itself (older versions do not and can
# return a wrong solution) and no variance is close to zero (lavaan can then report a wrong SRMR).
# Any other warning makes the fit count as failed. The message texts are matched, so a reworded
# message counts as a failure again
scaleWarnings <- c("observed variances are (at least) a factor",
                   "observed variances are larger than",
                   "observed variances in the sample covariance matrix are larger than")

scaleWarningHandler <- function(data) {
  exempt <- !is.null(lavaan::lavOptions()$rescale.data) &&
    isTRUE(min(apply(data, 2, var, na.rm = TRUE)) > 1e-3)
  function(cond) {
    text <- gsub("[[:space:]]+", " ", conditionMessage(cond))
    if (exempt && any(vapply(scaleWarnings, grepl, logical(1), x = text, fixed = TRUE)))
      invokeRestart("muffleWarning")
  }
}

fitmodel <- function(mod, data) {
  out <- tryCatch(
    {
      withCallingHandlers(lavaan::cfa(mod, data, std.lv = TRUE), warning = scaleWarningHandler(data))
    },
    error = function(cond) {
      return(NULL)
    },
    warning = function(cond) {
      return(NULL)
    },
    finally = {}
  )
  return(out)
}

fitmodelMis <- function(mod, data) {
  out <- tryCatch(
    {
      withCallingHandlers(lavaan::cfa(mod, data, std.lv = TRUE, missing = "ML"),
                          warning = scaleWarningHandler(data))
    },
    error = function(cond) {
      return(NULL)
    },
    warning = function(cond) {
      return(NULL)
    },
    finally = {}
  )
  return(out)
}
