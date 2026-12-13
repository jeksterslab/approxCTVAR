# Shared test helpers (testthat sources helper-*.R before the tests).
# rProject writes this file once; it is yours after that.

#' Skip Slow Tests Unless Explicitly Enabled
#'
#' Runs slow tests on CI or when requested, while skipping them on CRAN.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @return Signals a test skip when slow tests are disabled.
#'
#' @examples
#' # After testthat loads this helper file:
#' .SkipSlow()
#'
#' @noRd
.SkipSlow <- function() {
  testthat::skip_on_cran()
  testthat::skip_if_not(
    condition = Sys.getenv(x = "CI") == "true" ||
      Sys.getenv(x = "RPROJECT_SLOW_TESTS") == "true",
    message = "set RPROJECT_SLOW_TESTS=true to run slow tests"
  )
}

#' Skip Tests Requiring an Unavailable External Program
#'
#' Skips proprietary-program tests on CRAN and CI, or when the program
#' cannot be found on the executable search path.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param program Character scalar naming the required executable.
#'
#' @return Signals a test skip when the required capability is unavailable.
#'
#' @examples
#' # After testthat loads this helper file:
#' .SkipIfMissing(program = "mplus")
#'
#' @noRd
.SkipIfMissing <- function(program) {
  testthat::skip_on_cran()
  testthat::skip_on_ci()
  testthat::skip_if(
    condition = Sys.which(names = program) == "",
    message = paste0(program, " is not installed")
  )
}

# Fixed expected values from the archived simStateSpace 1.2.17 C++.
# Generated through the existing parity reference, not the R port.
# Four cases: orders 1/2, each with positive or zero diffusion.
var_reference_fixtures <- list(
  order_1_positive = list(
    input = list(
      iota = c(
        0.10000000000000001,
        -0.20000000000000001
      ),
      phi = list(
        matrix(
          data = c(
            -0.40000000000000002,
            0.050000000000000003,
            0.02,
            -0.29999999999999999
          ),
          nrow = 2
        )
      ),
      sigma_l = matrix(
        data = c(
          0.59999999999999998,
          0.10000000000000001,
          0,
          0.5
        ),
        nrow = 2
      ),
      delta_t = 0.5
    ),
    svar = list(
      alpha_star = c(
        0.10000000000000001,
        -0.20000000000000001
      ),
      beta_0_star = matrix(
        data = c(
          -1.3999999999999999,
          0.050000000000000003,
          0.02,
          -1.3
        ),
        nrow = 2
      ),
      beta_star = list(
        matrix(
          data = c(
            2,
            -0,
            -0,
            2
          ),
          nrow = 2
        )
      ),
      psi_star_l = matrix(
        data = c(
          0.92377566887191576,
          0.14002912847095067,
          0,
          0.75627309967580658
        ),
        nrow = 2
      )
    ),
    expected = list(
      alpha = c(
        0.040949447363652844,
        -0.086066316361659748
      ),
      beta = list(
        matrix(
          data = c(
            0.83348432687080998,
            0.018119224497191524,
            0.0072476897988766097,
            0.86972277586519309
          ),
          nrow = 2
        )
      ),
      psi_l = matrix(
        data = c(
          0.38549345677165164,
          0.071598647547407218,
          0,
          0.32837324697345188
        ),
        nrow = 2
      )
    )
  ),
  order_1_zero = list(
    input = list(
      iota = c(
        0.10000000000000001,
        -0.20000000000000001
      ),
      phi = list(
        matrix(
          data = c(
            -0.40000000000000002,
            0.050000000000000003,
            0.02,
            -0.29999999999999999
          ),
          nrow = 2
        )
      ),
      sigma_l = matrix(
        data = c(
          0,
          0,
          0,
          0
        ),
        nrow = 2
      ),
      delta_t = 0.5
    ),
    svar = list(
      alpha_star = c(
        0.10000000000000001,
        -0.20000000000000001
      ),
      beta_0_star = matrix(
        data = c(
          -1.3999999999999999,
          0.050000000000000003,
          0.02,
          -1.3
        ),
        nrow = 2
      ),
      beta_star = list(
        matrix(
          data = c(
            2,
            -0,
            -0,
            2
          ),
          nrow = 2
        )
      ),
      psi_star_l = matrix(
        data = c(
          0,
          0,
          0,
          0
        ),
        nrow = 2
      )
    ),
    expected = list(
      alpha = c(
        0.040949447363652844,
        -0.086066316361659748
      ),
      beta = list(
        matrix(
          data = c(
            0.83348432687080998,
            0.018119224497191524,
            0.0072476897988766097,
            0.86972277586519309
          ),
          nrow = 2
        )
      ),
      psi_l = matrix(
        data = c(
          0,
          0,
          0,
          0
        ),
        nrow = 2
      )
    )
  ),
  order_2_positive = list(
    input = list(
      iota = c(
        0.10000000000000001,
        -0.20000000000000001
      ),
      phi = list(
        matrix(
          data = c(
            -0.20000000000000001,
            0.01,
            0.040000000000000001,
            -0.29999999999999999
          ),
          nrow = 2
        ),
        matrix(
          data = c(
            -0.5,
            0.029999999999999999,
            0,
            -0.59999999999999998
          ),
          nrow = 2
        )
      ),
      sigma_l = matrix(
        data = c(
          0.59999999999999998,
          0.10000000000000001,
          0,
          0.5
        ),
        nrow = 2
      ),
      delta_t = 0.5
    ),
    svar = list(
      alpha_star = c(
        0.10000000000000001,
        -0.20000000000000001
      ),
      beta_0_star = matrix(
        data = c(
          -4.2000000000000002,
          0.069999999999999993,
          0.040000000000000001,
          -4.5
        ),
        nrow = 2
      ),
      beta_star = list(
        matrix(
          data = c(
            9,
            -0.059999999999999998,
            -0,
            9.1999999999999993
          ),
          nrow = 2
        ),
        matrix(
          data = c(
            -4,
            0,
            0,
            -4
          ),
          nrow = 2
        )
      ),
      psi_star_l = matrix(
        data = c(
          0.57762234977027571,
          0.092752136040278946,
          0,
          0.49999264237479285
        ),
        nrow = 2
      )
    ),
    expected = list(
      alpha = c(
        0.018952904480158895,
        -0.036122417579343438
      ),
      beta = list(
        matrix(
          data = c(
            1.7308547689983629,
            0.011119969787251898,
            0.012868392709775781,
            1.6728910522708516
          ),
          nrow = 2
        ),
        matrix(
          data = c(
            -0.76930608591050853,
            -0.009791168366133746,
            -0.0055949533520764268,
            -0.7273439357699355
          ),
          nrow = 2
        )
      ),
      psi_l = matrix(
        data = c(
          0.11122403197763424,
          0.018850883318492752,
          0,
          0.090799917751391152
        ),
        nrow = 2
      )
    )
  ),
  order_2_zero = list(
    input = list(
      iota = c(
        0.10000000000000001,
        -0.20000000000000001
      ),
      phi = list(
        matrix(
          data = c(
            -0.20000000000000001,
            0.01,
            0.040000000000000001,
            -0.29999999999999999
          ),
          nrow = 2
        ),
        matrix(
          data = c(
            -0.5,
            0.029999999999999999,
            0,
            -0.59999999999999998
          ),
          nrow = 2
        )
      ),
      sigma_l = matrix(
        data = c(
          0,
          0,
          0,
          0
        ),
        nrow = 2
      ),
      delta_t = 0.5
    ),
    svar = list(
      alpha_star = c(
        0.10000000000000001,
        -0.20000000000000001
      ),
      beta_0_star = matrix(
        data = c(
          -4.2000000000000002,
          0.069999999999999993,
          0.040000000000000001,
          -4.5
        ),
        nrow = 2
      ),
      beta_star = list(
        matrix(
          data = c(
            9,
            -0.059999999999999998,
            -0,
            9.1999999999999993
          ),
          nrow = 2
        ),
        matrix(
          data = c(
            -4,
            0,
            0,
            -4
          ),
          nrow = 2
        )
      ),
      psi_star_l = matrix(
        data = c(
          0,
          0,
          0,
          0
        ),
        nrow = 2
      )
    ),
    expected = list(
      alpha = c(
        0.018952904480158895,
        -0.036122417579343438
      ),
      beta = list(
        matrix(
          data = c(
            1.7308547689983629,
            0.011119969787251898,
            0.012868392709775781,
            1.6728910522708516
          ),
          nrow = 2
        ),
        matrix(
          data = c(
            -0.76930608591050853,
            -0.009791168366133746,
            -0.0055949533520764268,
            -0.7273439357699355
          ),
          nrow = 2
        )
      ),
      psi_l = matrix(
        data = c(
          0,
          0,
          0,
          0
        ),
        nrow = 2
      )
    )
  )
)

#' Fixture for FitCTVAR
#'
#' A daily VAR(1) with two variables:
#' the parameter names of the transition matrix and the innovation
#' covariance matrix, the estimates, and their sampling covariance matrix.
#'
#' @author Ivan Jacob Agaloos Pesigan
#'
#' @param v Positive numeric scalar.
#'   Sampling variance of every estimate.
#'
#' @return A list with the elements `beta`, `psi`, and `fit`
#'   (a list with `coef` and `vcov`).
#'
#' @examples
#' # After testthat loads this helper file:
#' .FitCTVARFixture()
#'
#' @noRd
.FitCTVARFixture <- function(v = 0.001) {
  vars <- c("x", "y")
  est <- c(
    beta_1_1 = 0.6,
    beta_2_1 = 0.2,
    beta_1_2 = 0.1,
    beta_2_2 = 0.5,
    psi_1_1 = 0.3,
    psi_2_1 = 0.05,
    psi_2_2 = 0.4,
    mu_1 = 0
  )
  vcov <- diag(x = v, nrow = length(x = est))
  dimnames(x = vcov) <- list(names(x = est), names(x = est))
  list(
    beta = matrix(
      data = c("beta_1_1", "beta_2_1", "beta_1_2", "beta_2_2"),
      nrow = 2,
      dimnames = list(vars, vars)
    ),
    psi = matrix(
      data = c("psi_1_1", "psi_2_1", NA, "psi_2_2"),
      nrow = 2,
      dimnames = list(vars, vars)
    ),
    fit = list(
      coef = est,
      vcov = vcov
    )
  )
}
