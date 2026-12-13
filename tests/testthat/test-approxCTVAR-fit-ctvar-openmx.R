## ---- test-approxCTVAR-fit-ctvar-openmx
lapply(
  X = 1,
  FUN = function(i,
                 text,
                 tol) {
    message(text)
    testthat::skip_on_cran()
    testthat::skip_if_not_installed(pkg = "OpenMx")
    testthat::test_that(
      desc = paste(text, "reads a fitted MxModel"),
      code = {
        set.seed(seed = 42)
        n <- 500
        y <- numeric(length = n)
        for (t in 2:n) {
          y[t] <- 0.6 * y[t - 1] + stats::rnorm(n = 1)
        }
        data <- data.frame(y = y[-1], ylag = y[-n])
        model <- OpenMx::mxModel(
          model = "var1",
          type = "RAM",
          manifestVars = c("y", "ylag"),
          OpenMx::mxPath(from = "ylag", to = "y", labels = "beta_1_1"),
          OpenMx::mxPath(
            from = c("y", "ylag"),
            arrows = 2,
            free = TRUE,
            values = 1,
            labels = c("psi_1_1", "v_lag")
          ),
          OpenMx::mxPath(from = "one", to = c("y", "ylag")),
          OpenMx::mxData(observed = data, type = "raw")
        )
        fit <- OpenMx::mxRun(model = model, silent = TRUE)
        out <- FitCTVAR(
          object = fit,
          beta = matrix(data = "beta_1_1"),
          psi = matrix(data = "psi_1_1")
        )
        testthat::expect_equal(
          object = out$est[["exact:drift[y1,y1]"]],
          expected = log(x = stats::coef(object = fit)[["beta_1_1"]]),
          tolerance = tol
        )
        testthat::expect_equal(
          object = unname(obj = out$vcov_theta),
          expected = unname(
            obj = stats::vcov(object = fit)[
              c("beta_1_1", "psi_1_1"),
              c("beta_1_1", "psi_1_1")
            ]
          ),
          tolerance = tol
        )
      }
    )
  },
  text = "test-approxCTVAR-fit-ctvar-openmx",
  tol = 1e-10
)
