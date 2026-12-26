### Test data ------------------------------------------------------------------
I <- 2
J <- 3
K <- 4
cov1 <- rnorm(I)
cov2 <- factor(1:I)
cov3 <- rnorm(J)
cov4 <- factor(1:J)
cov5 <- matrix(rnorm(J * K), nrow = J)
cov6 <- matrix(rep(factor(1:K), each = J), nrow = J)
y <- array(sample.int(1E3, I * J * K), dim = c(I, J, K))
y[1, 1, ] <- 0
y[1, 2, ] <- 0
data <- occumbData(y = y,
                   spec_cov = list(cov1 = cov1, cov2 = cov2),
                   site_cov = list(cov3 = cov3, cov4 = cov4),
                   repl_cov = list(cov5 = cov5, cov6 = cov6))

y_named <- array(sample.int(1E3, I * J * K), dim = c(I, J, K))
y_named[1, 1, ] <- 0
y_named[1, 2, ] <- 0
dimnames(y_named) <- list(sprintf("sp. %s", 1:2),
                          sprintf("site %s", 1:3),
                          sprintf("repl. %s", 1:4))
data_named <- occumbData(y = y_named,
                         spec_cov = list(cov1 = cov1, cov2 = cov2),
                         site_cov = list(cov3 = cov3, cov4 = cov4),
                         repl_cov = list(cov5 = cov5, cov6 = cov6))

fit1 <- occumb(formula_phi = ~ cov6,
               formula_theta = ~ cov4,
               formula_psi = ~ 1,
               formula_phi_shared = ~ 1,
               formula_theta_shared = ~ cov2 * cov3,
               formula_psi_shared = ~ cov2,
               data = data,
               n.chains = 1, n.burnin = 5, n.thin = 1, n.iter = 10,
               verbose = FALSE)

fit2 <- occumb(formula_phi = ~ cov6,
               formula_theta = ~ cov4,
               formula_psi = ~ 1,
               formula_phi_shared = ~ 1,
               formula_theta_shared = ~ cov2 * cov3,
               formula_psi_shared = ~ cov2,
               data = data_named,
               n.chains = 1, n.burnin = 5, n.thin = 1, n.iter = 10,
               verbose = FALSE)

fit3 <- occumb(formula_phi = ~ 1,
               formula_theta = ~ 1,
               formula_psi = ~ 1,
               formula_phi_shared = ~ cov6,
               formula_theta_shared = ~ cov4,
               formula_psi_shared = ~ cov3,
               data = data_named,
               n.chains = 1, n.burnin = 5, n.thin = 1, n.iter = 10,
               verbose = FALSE)

lpar <- c("z", "pi", "phi", "theta", "psi",
          "alpha", "beta", "gamma",
          "alpha_shared", "beta_shared", "gamma_shared",
          "Mu", "sigma", "rho")

test_that("Missing JAGS draws of pi explain the update limitation and how to refit", {
  fit <- internal_fit
  fit@fit$sims.list$pi <- NULL

  expect_error(get_post_samples(fit, "pi"),
               "Posterior samples of 'pi' are missing.", fixed = TRUE)
  expect_error(get_post_summary(fit, "pi"),
               "Updating the underlying jagsUI object with update() is not supported.",
               fixed = TRUE)
  expect_error(gof(fit, plot = FALSE),
               "Please refit the model using occumb().", fixed = TRUE)
  expect_identical(get_post_samples(fit, "phi"), get_post_samples(internal_fit, "phi"))
})

test_that("Missing NIMBLE draws of pi retain the usual missing parameter error", {
  fit <- internal_fit_nimble
  fit@fit$sims.list$pi <- NULL
  expect_error(get_post_samples(fit, "pi"), "pi is not included in the fitted model")
})

test_that("rho summary labels follow the indices in older NIMBLE fits", {
  # Older fits (obtained using version 1.3.0) stored (1,4) before (2,3) in the upper triangle.
  old <- fit1
  s <- old@fit$summary
  rows <- grep("^rho\\[", rownames(s), value = TRUE)
  old@fit$summary <- s[sort(rows), ]
  out <- get_post_summary(old, "rho", output_dataframe = TRUE)
  expect_identical(as.character(out["rho[1,4]", "Effects.1"]), "phi | (Intercept)")
  expect_identical(as.character(out["rho[1,4]", "Effects.2"]), "phi | cov64")
  expect_identical(as.character(out["rho[2,3]", "Effects.1"]), "phi | cov62")
  expect_identical(as.character(out["rho[2,3]", "Effects.2"]), "phi | cov63")
})

### Tests for get_post_samples ------------------------------------------------
test_that("Extracted samples and attributes are correct when proper parameter names are given", {

  ## Tests for z
  i <- 1
  # Unnamed y
  test <- get_post_samples(fit1, lpar[i])
  expect_identical(attributes(test)$dimension, c("Sample", "Species", "Site"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit1@fit$sims.list$", lpar[i]))))
  # Named y
  test <- get_post_samples(fit2, lpar[i])
  expect_identical(attributes(test)$dimension, c("Sample", "Species", "Site"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = dimnames(data_named@y)[[1]],
                        Site = dimnames(data_named@y)[[2]]))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit2@fit$sims.list$", lpar[i]))))

  ## Tests for pi
  i <- 2
  # Unnamed y
  test <- get_post_samples(fit1, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Site", "Replicate"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit1@fit$sims.list$", lpar[i]))))
  # Named y
  test <- get_post_samples(fit2, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Site", "Replicate"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = dimnames(data_named@y)[[1]],
                        Site = dimnames(data_named@y)[[2]],
                        Replicate = dimnames(data_named@y)[[3]]))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit2@fit$sims.list$", lpar[i]))))

  ## Tests for phi (= "ijk")
  i <- 3
  # Unnamed y
  test <- get_post_samples(fit1, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Site", "Replicate"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit1@fit$sims.list$", lpar[i]))))
  # Named y
  test <- get_post_samples(fit2, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Site", "Replicate"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = dimnames(data_named@y)[[1]],
                        Site = dimnames(data_named@y)[[2]],
                        Replicate = dimnames(data_named@y)[[3]]))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit2@fit$sims.list$", lpar[i]))))

  ## Tests for theta (= "ij")
  i <- 4
  # Unnamed y
  test <- get_post_samples(fit1, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Site"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit1@fit$sims.list$", lpar[i]))))
  # Named y
  test <- get_post_samples(fit2, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Site"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = dimnames(data_named@y)[[1]],
                        Site = dimnames(data_named@y)[[2]]))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit2@fit$sims.list$", lpar[i]))))

  ## Tests for psi (= "i")
  i <- 5
  # Unnamed y
  test <- get_post_samples(fit1, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit1@fit$sims.list$", lpar[i]))))
  # Named y
  test <- get_post_samples(fit2, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = dimnames(data_named@y)[[1]]))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit2@fit$sims.list$", lpar[i]))))

  ## Tests for alpha (~ cov6)
  i <- 6
  # Unnamed y
  test <- get_post_samples(fit1, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = NULL,
                        Effects = c("(Intercept)", "cov62", "cov63", "cov64")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit1@fit$sims.list$", lpar[i]))))
  # Named y
  test <- get_post_samples(fit2, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = dimnames(data_named@y)[[1]],
                        Effects = c("(Intercept)", "cov62", "cov63", "cov64")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit2@fit$sims.list$", lpar[i]))))

  ## Tests for beta (~ cov4)
  i <- 7
  # Unnamed y
  test <- get_post_samples(fit1, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = NULL,
                        Effects = c("(Intercept)", "cov42", "cov43")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit1@fit$sims.list$", lpar[i]))))
  # Named y
  test <- get_post_samples(fit2, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = dimnames(data_named@y)[[1]],
                        Effects = c("(Intercept)", "cov42", "cov43")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit2@fit$sims.list$", lpar[i]))))

  ## Tests for gamma (~ 1)
  i <- 8
  # Unnamed y
  test <- get_post_samples(fit1, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = NULL,
                        Effects = "(Intercept)"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit1@fit$sims.list$", lpar[i]))))
  # Named y
  test <- get_post_samples(fit2, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = dimnames(data_named@y)[[1]],
                        Effects = "(Intercept)"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit2@fit$sims.list$", lpar[i]))))

  ## Tests for alpha_shared (~ 1)
  i <- 9
  # Unnamed y
  expect_error(get_post_samples(fit1, lpar[i]),
               "alpha_shared is not included in the fitted model")
  # Named y
  expect_error(get_post_samples(fit2, lpar[i]),
               "alpha_shared is not included in the fitted model")

  ## Tests for beta_shared (~ cov2 * cov3)
  i <- 10
  # Unnamed y
  test <- get_post_samples(fit1, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Effects = c("cov22", "cov3", "cov22:cov3")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit1@fit$sims.list$", lpar[i]))))
  # Named y
  test <- get_post_samples(fit2, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Effects = c("cov22", "cov3", "cov22:cov3")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit2@fit$sims.list$", lpar[i]))))

  ## Tests for gamma_shared (~ cov2)
  i <- 11
  # Unnamed y
  test <- get_post_samples(fit1, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Effects = c("cov22")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(
    test,
    matrix(eval(parse(text = paste0("fit1@fit$sims.list$", lpar[i]))),
           ncol = 1)
  )
  # Named y
  test <- get_post_samples(fit2, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Effects = c("cov22")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(
    test,
    matrix(eval(parse(text = paste0("fit2@fit$sims.list$", lpar[i]))),
           ncol = 1)
  )

  ## Tests for Mu/sigma
  for (i in 12:13) {
    # Unnamed y
    test <- get_post_samples(fit1, lpar[i])
    expect_identical(attributes(test)$dimension,
                     c("Sample", "Effects"))
    expect_identical(attributes(test)$label,
                     list(Sample = NULL,
                          Effects = c("phi | (Intercept)", "phi | cov62",
                                      "phi | cov63", "phi | cov64",
                                      "theta | (Intercept)", "theta | cov42", "theta | cov43",
                                      "psi | (Intercept)")))
    attr(test, "parameter") <- NULL
    attr(test, "dimension") <- NULL
    attr(test, "label") <- NULL
    expect_identical(test,
                     eval(parse(text = paste0("fit1@fit$sims.list$", lpar[i]))))
    # Named y
    test <- get_post_samples(fit2, lpar[i])
    expect_identical(attributes(test)$dimension,
                     c("Sample", "Effects"))
    expect_identical(attributes(test)$label,
                     list(Sample = NULL,
                          Effects = c("phi | (Intercept)", "phi | cov62",
                                      "phi | cov63", "phi | cov64",
                                      "theta | (Intercept)", "theta | cov42", "theta | cov43",
                                      "psi | (Intercept)")))
    attr(test, "parameter") <- NULL
    attr(test, "dimension") <- NULL
    attr(test, "label") <- NULL
    expect_identical(test,
                     eval(parse(text = paste0("fit2@fit$sims.list$", lpar[i]))))
  }

  ## Tests for rho
  i <- 14
  # Unnamed y
  test <- get_post_samples(fit1, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Effects 1", "Effects 2"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Effects1 = c("phi | (Intercept)", "phi | cov62",
                                     "phi | cov63", "phi | cov64",
                                     "theta | (Intercept)", "theta | cov42", "theta | cov43"),
                        Effects2 = c("phi | (Intercept)", "phi | cov62",
                                     "phi | cov63", "phi | cov64",
                                     "theta | (Intercept)", "theta | cov42", "theta | cov43",
                                     "psi | (Intercept)")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- eval(parse(text = paste0("fit1@fit$sims.list$", lpar[i])))
  expect_identical(test, ans)
  # Named y
  test <- get_post_samples(fit2, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Effects 1", "Effects 2"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Effects1 = c("phi | (Intercept)", "phi | cov62",
                                     "phi | cov63", "phi | cov64",
                                     "theta | (Intercept)", "theta | cov42", "theta | cov43"),
                        Effects2 = c("phi | (Intercept)", "phi | cov62",
                                     "phi | cov63", "phi | cov64",
                                     "theta | (Intercept)", "theta | cov42", "theta | cov43",
                                     "psi | (Intercept)")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- eval(parse(text = paste0("fit2@fit$sims.list$", lpar[i])))
  expect_identical(test, ans)
})

test_that("$label$Effects attributes for alpha/beta/gamma are given correctly when site_cov or repl_cov is specified for shared parameters", {
  ## Tests for alpha
  i <- 6
  test <- get_post_samples(fit3, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = dimnames(data_named@y)[[1]],
                        Effects = "(Intercept)"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit3@fit$sims.list$", lpar[i]))))

  ## Tests for beta
  i <- 7
  test <- get_post_samples(fit3, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = dimnames(data_named@y)[[1]],
                        Effects = "(Intercept)"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit3@fit$sims.list$", lpar[i]))))

  ## Tests for gamma
  i <- 8
  test <- get_post_samples(fit3, lpar[i])
  expect_identical(attributes(test)$dimension,
                   c("Sample", "Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Sample = NULL,
                        Species = dimnames(data_named@y)[[1]],
                        Effects = "(Intercept)"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  expect_identical(test,
                   eval(parse(text = paste0("fit3@fit$sims.list$", lpar[i]))))
})

test_that("Option for dataframe output works", {
  ## Tests for cases when dimension labels are fully supplied (use fit2)
  for (param in lpar) {
    test <- try(get_post_samples(fit2, param, output_dataframe = TRUE),
                silent = TRUE)

    if (class(test) == "try-error") {
      expect_error(get_post_samples(fit2, param, output_dataframe = TRUE),
                   sprintf("%s is not included in the fitted model", param))
    } else {
      ans_arr <- get_post_samples(fit2, param, output_dataframe = FALSE)
      ans <- as.data.frame.table(ans_arr)
      colnames(ans) <- c(attributes(ans_arr)$dimension, "Value")

      levels(ans[, 1]) <- seq_along(levels(ans[, 1]))
      for (i in 2:(ncol(ans) - 1)) {
        levels(ans[, i]) <- attributes(ans_arr)$label[[i]]
      }

      ans <- data.frame(Parameter = factor(param), ans)
      expect_identical(test, ans)
    }
  }

  # Tests for cases when species/site/replicate labels are NULL (use fit1)
  for (param in lpar) {
    test <- try(get_post_samples(fit1, param, output_dataframe = TRUE),
                silent = TRUE)

    if (class(test) == "try-error") {
      expect_error(get_post_samples(fit1, param, output_dataframe = TRUE),
                   sprintf("%s is not included in the fitted model", param))
    } else {
      ans_arr <- get_post_samples(fit1, param, output_dataframe = FALSE)
      ans <- as.data.frame.table(ans_arr)
      colnames(ans) <- c(attributes(ans_arr)$dimension, "Value")

      for (i in seq_len(ncol(ans) - 1)) {
        if (is.null(attributes(ans_arr)$label[[i]])) {
          levels(ans[, i]) <- seq_along(levels(ans[, i]))
        } else {
          levels(ans[, i]) <- attributes(ans_arr)$label[[i]]
        }
      }

      ans <- data.frame(Parameter = factor(param), ans)
      expect_identical(test, ans)
    }
  }
})

### Tests for get_post_summary -------------------------------------------------
test_that("Extracted tables and attributes are correct when proper parameter names are given", {

  ## Tests for z
  i <- 1
  # Unnamed y
  test <- get_post_summary(fit1, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Site"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  ans <- fit1@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit1@fit$summary)), ]
  expect_identical(test, ans)
  # Named y
  test <- get_post_summary(fit2, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Site"))
  expect_identical(attributes(test)$label,
                   list(Species = dimnames(data_named@y)[[1]],
                        Site = dimnames(data_named@y)[[2]]))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit2@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit2@fit$summary)), ]
  expect_identical(test, ans)

  ## Tests for pi
  i <- 2
  # Unnamed y
  test <- get_post_summary(fit1, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Site", "Replicate"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  ans <- fit1@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit1@fit$summary)), ]
  expect_identical(test, ans)
  # Named y
  test <- get_post_summary(fit2, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Site", "Replicate"))
  expect_identical(attributes(test)$label,
                   list(Species = dimnames(data_named@y)[[1]],
                        Site = dimnames(data_named@y)[[2]],
                        Replicate = dimnames(data_named@y)[[3]]))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit2@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit2@fit$summary)), ]
  expect_identical(test, ans)

  ## Tests for phi (= "ijk")
  i <- 3
  # Unnamed y
  test <- get_post_summary(fit1, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Site", "Replicate"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  ans <- fit1@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit1@fit$summary)), ]
  expect_identical(test, ans)
  # Named y
  test <- get_post_summary(fit2, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Site", "Replicate"))
  expect_identical(attributes(test)$label,
                   list(Species = dimnames(data_named@y)[[1]],
                        Site = dimnames(data_named@y)[[2]],
                        Replicate = dimnames(data_named@y)[[3]]))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit2@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit2@fit$summary)), ]
  expect_identical(test, ans)

  ## Tests for theta (= "ij")
  i <- 4
  # Unnamed y
  test <- get_post_summary(fit1, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Site"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  ans <- fit1@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit1@fit$summary)), ]
  expect_identical(test, ans)
  # Named y
  test <- get_post_summary(fit2, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Site"))
  expect_identical(attributes(test)$label,
                   list(Species = dimnames(data_named@y)[[1]],
                        Site = dimnames(data_named@y)[[2]]))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit2@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit2@fit$summary)), ]
  expect_identical(test, ans)

  ## Tests for psi (= "i")
  i <- 5
  # Unnamed y
  test <- get_post_summary(fit1, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  ans <- fit1@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit1@fit$summary)), ]
  expect_identical(test, ans)
  # Named y
  test <- get_post_summary(fit2, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species"))
  expect_identical(attributes(test)$label,
                   list(Species = dimnames(data_named@y)[[1]]))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit2@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit2@fit$summary)), ]
  expect_identical(test, ans)

  ## Tests for alpha (~ cov6)
  i <- 6
  # Unnamed y
  test <- get_post_summary(fit1, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Species = NULL,
                        Effects = c("(Intercept)", "cov62", "cov63", "cov64")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit1@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit1@fit$summary)), ]
  expect_identical(test, ans)
  # Named y
  test <- get_post_summary(fit2, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Species = dimnames(data_named@y)[[1]],
                        Effects = c("(Intercept)", "cov62", "cov63", "cov64")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit2@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit2@fit$summary)), ]
  expect_identical(test, ans)

  ## Tests for beta (~ cov4)
  i <- 7
  # Unnamed y
  test <- get_post_summary(fit1, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Species = NULL,
                        Effects = c("(Intercept)", "cov42", "cov43")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit1@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit1@fit$summary)), ]
  expect_identical(test, ans)
  # Named y
  test <- get_post_summary(fit2, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Species = dimnames(data_named@y)[[1]],
                        Effects = c("(Intercept)", "cov42", "cov43")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit2@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit2@fit$summary)), ]
  expect_identical(test, ans)

  ## Tests for gamma (~ 1)
  i <- 8
  # Unnamed y
  test <- get_post_summary(fit1, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Species = NULL,
                        Effects = "(Intercept)"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit1@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit1@fit$summary)), ]
  expect_identical(test, ans)
  # Named y
  test <- get_post_summary(fit2, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Species = dimnames(data_named@y)[[1]],
                        Effects = "(Intercept)"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit2@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit2@fit$summary)), ]
  expect_identical(test, ans)

  ## Tests for alpha_shared (~ 1)
  i <- 9
  # Unnamed y
  expect_error(get_post_samples(fit1, lpar[i]),
               "alpha_shared is not included in the fitted model")
  # Named y
  expect_error(get_post_samples(fit2, lpar[i]),
               "alpha_shared is not included in the fitted model")

  ## Tests for beta_shared (~ cov2 * cov3)
  i <- 10
  # Unnamed y
  test <- get_post_summary(fit1, lpar[i])
  expect_identical(attributes(test)$dimension, c("Effects"))
  expect_identical(attributes(test)$label,
                   list(Effects = c("cov22", "cov3", "cov22:cov3")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit1@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit1@fit$summary)), ]
  expect_identical(test, ans)
  # Named y
  test <- get_post_summary(fit2, lpar[i])
  expect_identical(attributes(test)$dimension, c("Effects"))
  expect_identical(attributes(test)$label,
                   list(Effects = c("cov22", "cov3", "cov22:cov3")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit2@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit2@fit$summary)), ]
  expect_identical(test, ans)

  ## Tests for gamma_shared (~ cov2)
  i <- 11
  # Unnamed y
  test <- get_post_summary(fit1, lpar[i])
  expect_identical(attributes(test)$dimension, c("Effects"))
  expect_identical(attributes(test)$label,
                   list(Effects = "cov22"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit1@fit$summary["gamma_shared", ]
  expect_identical(test, ans)
  # Named y
  test <- get_post_summary(fit2, lpar[i])
  expect_identical(attributes(test)$dimension, c("Effects"))
  expect_identical(attributes(test)$label,
                   list(Effects = "cov22"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit2@fit$summary["gamma_shared", ]
  expect_identical(test, ans)

  ## Tests for Mu/sigma
  for (i in 12:13) {
    # Unnamed y
    test <- get_post_summary(fit1, lpar[i])
    expect_identical(attributes(test)$dimension, c("Effects"))
    expect_identical(attributes(test)$label,
                     list(Effects = c("phi | (Intercept)", "phi | cov62",
                                      "phi | cov63", "phi | cov64",
                                      "theta | (Intercept)", "theta | cov42", "theta | cov43",
                                      "psi | (Intercept)")))
    attr(test, "parameter") <- NULL
    attr(test, "dimension") <- NULL
    attr(test, "label") <- NULL
    ans <- fit1@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit1@fit$summary)), ]
    expect_identical(test, ans)
    # Named y
    test <- get_post_summary(fit2, lpar[i])
    expect_identical(attributes(test)$dimension, c("Effects"))
    expect_identical(attributes(test)$label,
                     list(Effects = c("phi | (Intercept)", "phi | cov62",
                                      "phi | cov63", "phi | cov64",
                                      "theta | (Intercept)", "theta | cov42", "theta | cov43",
                                      "psi | (Intercept)")))
    attr(test, "parameter") <- NULL
    attr(test, "dimension") <- NULL
    attr(test, "label") <- NULL
    ans <- fit2@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit2@fit$summary)), ]
    expect_identical(test, ans)
  }

  ## Tests for rho
  i <- 14
  # Unnamed y
  test <- get_post_summary(fit1, lpar[i])
  expect_identical(attributes(test)$dimension, c("Effects 1", "Effects 2"))
  expect_identical(attributes(test)$label,
                   list(Effects1 = c("phi | (Intercept)", "phi | cov62",
                                     "phi | cov63", "phi | cov64",
                                     "theta | (Intercept)", "theta | cov42", "theta | cov43"),
                        Effects2 = c("phi | (Intercept)", "phi | cov62",
                                     "phi | cov63", "phi | cov64",
                                     "theta | (Intercept)", "theta | cov42", "theta | cov43",
                                     "psi | (Intercept)")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit1@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit1@fit$summary)), ]
  expect_identical(test, ans)
  # Named y
  test <- get_post_summary(fit2, lpar[i])
  expect_identical(attributes(test)$dimension, c("Effects 1", "Effects 2"))
  expect_identical(attributes(test)$label,
                   list(Effects1 = c("phi | (Intercept)", "phi | cov62",
                                     "phi | cov63", "phi | cov64",
                                     "theta | (Intercept)", "theta | cov42", "theta | cov43"),
                        Effects2 = c("phi | (Intercept)", "phi | cov62",
                                     "phi | cov63", "phi | cov64",
                                     "theta | (Intercept)", "theta | cov42", "theta | cov43",
                                     "psi | (Intercept)")))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit2@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit2@fit$summary)), ]
  expect_identical(test, ans)

})

test_that("Option for dataframe output works", {
  ## Tests for cases when dimension labels are fully supplied (use fit2)
  for (param in lpar) {
    test <- try(get_post_summary(fit2, param, output_dataframe = TRUE),
                silent = TRUE)

    if (class(test) == "try-error") {
      expect_error(get_post_summary(fit2, param, output_dataframe = TRUE),
                   sprintf("%s is not included in the fitted model", param))
    } else {
      ans_arr <- get_post_summary(fit2, param, output_dataframe = FALSE)

      if (is.null(dim(ans_arr))) {
        summary_df <- data.frame(matrix(ans_arr, nrow = 1))
        colnames(summary_df) <- names(ans_arr)
        rownames(summary_df) <- param
      } else {
        summary_df <- data.frame(ans_arr)
        colnames(summary_df) <- colnames(ans_arr)
      }

      if (length(attributes(ans_arr)$label) == 1) {
        label_df <- expand.grid(attributes(ans_arr)$label[[1]])
      }
      if (length(attributes(ans_arr)$label) == 2) {
        if (param == "rho") {
          idx1 <- unlist(
            sapply(seq_along(attributes(ans_arr)$label[[1]]), seq)
          )
          idx2 <- unlist(
            sapply(seq_along(attributes(ans_arr)$label[[1]]), \(x) rep(x + 1, x))
          )
          label_df <- data.frame(
            attributes(ans_arr)$label[[1]][idx1],
            attributes(ans_arr)$label[[2]][idx2]
          )
        } else {
          label_df <- expand.grid(attributes(ans_arr)$label[[1]],
                                  attributes(ans_arr)$label[[2]])
        }
      }
      if (length(attributes(ans_arr)$label) == 3) {
        label_df <- expand.grid(attributes(ans_arr)$label[[1]],
                                attributes(ans_arr)$label[[2]],
                                attributes(ans_arr)$label[[3]])
      }
      for (i in seq_len(ncol(label_df))) {
        label_df[[i]] <- factor(label_df[[i]])
      }
      colnames(label_df) <- attributes(ans_arr)$dimension

      ans <- data.frame(Parameter = factor(param), label_df, summary_df)
      colnames(ans)[colnames(ans) == "X2.5."] <- "2.5%"
      colnames(ans)[colnames(ans) == "X25."] <- "25%"
      colnames(ans)[colnames(ans) == "X50."] <- "50%"
      colnames(ans)[colnames(ans) == "X75."] <- "75%"
      colnames(ans)[colnames(ans) == "X97.5."] <- "97.5%"

      expect_identical(test, ans)

      # Tests for label part
      if (nrow(test) > 1) {
        if (length(attributes(ans_arr)$label) == 1) {
          label_ans <- sprintf(
            "%s[%s]",
            param,
            match(label_df[[1]], attributes(ans_arr)$label[[1]])
          )
        }
        if (length(attributes(ans_arr)$label) == 2) {
          label_ans <- sprintf(
            "%s[%s,%s]",
            param,
            match(label_df[[1]], attributes(ans_arr)$label[[1]]),
            match(label_df[[2]], attributes(ans_arr)$label[[2]])
          )
        }
        if (length(attributes(ans_arr)$label) == 3) {
          label_ans <- sprintf(
            "%s[%s,%s,%s]",
            param,
            match(label_df[[1]], attributes(ans_arr)$label[[1]]),
            match(label_df[[2]], attributes(ans_arr)$label[[2]]),
            match(label_df[[3]], attributes(ans_arr)$label[[3]])
          )
        }
      } else {
        label_ans <- param
      }

      expect_identical(rownames(test), label_ans)

    }
  }

  ## Tests for cases when species/site/replicate labels are NULL (use fit1)
  get_label_df <- function(x, fit, parameter) {
    get_label <- function(i) {
      if (is.null(attributes(x)$label[[i]])) {
        if (attributes(x)$dimension[[i]] == "Species") {
          seq_len(dim(get_data(fit, "y"))[1])
        } else if (attributes(x)$dimension[[i]] == "Site") {
          seq_len(dim(get_data(fit, "y"))[2])
        } else if (attributes(x)$dimension[[i]] == "Replicate") {
          seq_len(dim(get_data(fit, "y"))[3])
        }
      } else {
        attributes(x)$label[[i]]
      }
    }

    if (length(attributes(x)$dimension) == 1) {
      label_df <- expand.grid(get_label(1))
    }
    if (length(attributes(x)$dimension) == 2) {
      if (parameter == "rho") {
        idx1 <- unlist(
          sapply(seq_along(attributes(x)$label[[1]]), seq)
        )
        idx2 <- unlist(
          sapply(seq_along(attributes(x)$label[[1]]), \(n) rep(n + 1, n))
        )
        label_df <- data.frame(
          attributes(x)$label[[1]][idx1],
          attributes(x)$label[[2]][idx2]
        )
      } else {
        label_df <- expand.grid(get_label(1),
                                get_label(2))
      }
    }
    if (length(attributes(x)$dimension) == 3) {
      label_df <- expand.grid(get_label(1),
                              get_label(2),
                              get_label(3))
    }
    for (i in seq_len(ncol(label_df))) {
      label_df[[i]] <- factor(label_df[[i]])
    }
    colnames(label_df) <- attributes(x)$dimension

    label_df
  }

  for (param in lpar) {
    test <- try(get_post_summary(fit1, param, output_dataframe = TRUE),
                silent = TRUE)

    if (class(test) == "try-error") {
      expect_error(get_post_summary(fit1, param, output_dataframe = TRUE),
                   sprintf("%s is not included in the fitted model", param))
    } else {
      summary_df <- get_post_summary(fit1, param)
      if (is.null(dim(summary_df))) {
        label_df <- get_label_df(summary_df, fit1, param)

        summary_df <- matrix(summary_df, nrow = 1)
        colnames(summary_df) <- names(get_post_summary(fit1, param))
        rownames(summary_df) <- param
        attr(summary_df, "dimension") <-
          attributes(get_post_summary(fit1, param))$dimension
        attr(summary_df, "label") <-
          attributes(get_post_summary(fit1, param))$label
      } else {
        label_df <- get_label_df(summary_df, fit1, param)
      }

      ans <- data.frame(Parameter = factor(param), label_df, summary_df)
      colnames(ans)[colnames(ans) == "X2.5."] <- "2.5%"
      colnames(ans)[colnames(ans) == "X25."] <- "25%"
      colnames(ans)[colnames(ans) == "X50."] <- "50%"
      colnames(ans)[colnames(ans) == "X75."] <- "75%"
      colnames(ans)[colnames(ans) == "X97.5."] <- "97.5%"

      expect_identical(test, ans)

      # Tests for label part
      if (nrow(test) > 1) {
        if (length(attributes(summary_df)$dimension) == 1) {
          if (is.null(attributes(summary_df)$label[[1]])) {
            label1 <- label_df[[1]]
          } else {
            label1 <- match(label_df[[1]], attributes(summary_df)$label[[1]])
          }

          label_ans <- sprintf(
            "%s[%s]", param, label1
          )
        }
        if (length(attributes(summary_df)$dimension) == 2) {
          if (is.null(attributes(summary_df)$label[[1]])) {
            label1 <- label_df[[1]]
          } else {
            label1 <- match(label_df[[1]], attributes(summary_df)$label[[1]])
          }
          if (is.null(attributes(summary_df)$label[[2]])) {
            label2 <- label_df[[2]]
          } else {
            label2 <- match(label_df[[2]], attributes(summary_df)$label[[2]])
          }

          label_ans <- sprintf(
            "%s[%s,%s]", param, label1, label2
          )
        }
        if (length(attributes(summary_df)$dimension) == 3) {
          if (is.null(attributes(summary_df)$label[[1]])) {
            label1 <- label_df[[1]]
          } else {
            label1 <- match(label_df[[1]], attributes(summary_df)$label[[1]])
          }
          if (is.null(attributes(summary_df)$label[[2]])) {
            label2 <- label_df[[2]]
          } else {
            label2 <- match(label_df[[2]], attributes(summary_df)$label[[2]])
          }
          if (is.null(attributes(summary_df)$label[[3]])) {
            label3 <- label_df[[3]]
          } else {
            label3 <- match(label_df[[3]], attributes(summary_df)$label[[3]])
          }

          label_ans <- sprintf(
            "%s[%s,%s,%s]", param, label1, label2, label3
          )
        }
      } else {
        label_ans <- param
      }

      expect_identical(rownames(test), label_ans)

    }
  }
})

test_that("$label$Effects attributes for alpha/beta/gamma are given correctly when site_cov or repl_cov is specified for shared parameters", {
  ## Tests for alpha
  i <- 6
  test <- get_post_summary(fit3, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Species = dimnames(data_named@y)[[1]],
                        Effects = "(Intercept)"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit3@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit3@fit$summary)), ]
  expect_identical(test, ans)

  ## Tests for beta
  i <- 7
  test <- get_post_summary(fit3, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Species = dimnames(data_named@y)[[1]],
                        Effects = "(Intercept)"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit3@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit3@fit$summary)), ]
  expect_identical(test, ans)

  ## Tests for gamma
  i <- 8
  test <- get_post_summary(fit3, lpar[i])
  expect_identical(attributes(test)$dimension, c("Species", "Effects"))
  expect_identical(attributes(test)$label,
                   list(Species = dimnames(data_named@y)[[1]],
                        Effects = "(Intercept)"))
  attr(test, "parameter") <- NULL
  attr(test, "dimension") <- NULL
  attr(test, "label") <- NULL
  ans <- fit3@fit$summary[grep(paste0(lpar[i], "\\["), rownames(fit3@fit$summary)), ]
  expect_identical(test, ans)
})
