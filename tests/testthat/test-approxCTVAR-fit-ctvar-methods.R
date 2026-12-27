## ---- test-approxCTVAR-fit-ctvar-methods
lapply(
  X = 1,
  FUN = function(i,
                 text) {
    message(text)
    testthat::skip_on_cran()
    fixture <- .FitCTVARFixture()
    delta <- FitCTVAR(
      object = fixture$fit,
      beta = fixture$beta,
      psi = fixture$psi,
      intervals = c(1, 2)
    )
    mc <- FitCTVAR(
      object = fixture$fit,
      beta = fixture$beta,
      psi = fixture$psi,
      intervals = c(1, 2),
      method = "mc",
      R = 100L,
      seed = 1
    )
    testthat::test_that(
      desc = paste(text, "print"),
      code = {
        testthat::expect_output(
          object = print(x = delta),
          regexp = "Method: delta"
        )
        testthat::expect_output(
          object = print(x = mc, alpha = c(0.05, 0.01)),
          regexp = "Draws by route and stage"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "summary"),
      code = {
        s <- summary(object = delta, alpha = c(0.05, 0.01))
        testthat::expect_equal(
          object = names(x = s)[-(1:9)],
          expected = c("0.5%", "2.5%", "97.5%", "99.5%")
        )
        testthat::expect_equal(
          object = s[["97.5%"]],
          expected = s$est + stats::qnorm(p = 0.975) * s$se
        )
        s_mc <- summary(object = mc)
        testthat::expect_equal(
          object = s_mc$R,
          expected = rep(x = 100, times = nrow(x = s_mc))
        )
        testthat::expect_true(
          object = all(s_mc[["2.5%"]] <= s_mc[["97.5%"]])
        )
        testthat::expect_error(
          object = summary(object = delta, alpha = 2),
          regexp = "alpha"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "coef, vcov, confint"),
      code = {
        testthat::expect_equal(
          object = stats::coef(object = delta),
          expected = delta$est
        )
        testthat::expect_equal(
          object = stats::vcov(object = delta),
          expected = delta$vcov
        )
        ci <- stats::confint(object = delta)
        testthat::expect_equal(
          object = dim(x = ci),
          expected = c(length(x = delta$est), 2)
        )
        ci_one <- stats::confint(
          object = mc,
          parm = "exact:drift[x,x]",
          level = 0.9
        )
        testthat::expect_equal(
          object = colnames(x = ci_one),
          expected = c("5%", "95%")
        )
        testthat::expect_equal(
          object = rownames(x = ci_one),
          expected = "exact:drift[x,x]"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "routes and their difference"),
      code = {
        exact <- grep(pattern = "^exact", x = delta$key$name)
        approximate <- grep(pattern = "^approximate", x = delta$key$name)
        both <- summary(object = delta)
        one <- summary(object = delta, route = "exact")
        testthat::expect_equal(
          object = one,
          expected = both[both$route == "exact", ]
        )
        diff_delta <- summary(object = delta, route = "difference")
        testthat::expect_equal(
          object = diff_delta$est,
          expected = unname(obj = delta$est[approximate] - delta$est[exact])
        )
        # both routes return the estimates at delta_t
        testthat::expect_identical(
          object = diff_delta$est[
            diff_delta$quantity == "beta" & diff_delta$interval %in% 1
          ],
          expected = rep(x = 0, times = 4)
        )
        contrast <- cbind(
          -diag(x = length(x = exact)),
          diag(x = length(x = exact))
        )
        testthat::expect_equal(
          object = diff_delta$se^2,
          expected = unname(
            obj = diag(x = contrast %*% delta$vcov %*% t(x = contrast))
          )
        )
        diff_mc <- summary(object = mc, route = "difference")
        draws <- mc$draws[, approximate] - mc$draws[, exact]
        testthat::expect_equal(
          object = diff_mc$se,
          expected = unname(obj = apply(X = draws, MARGIN = 2, FUN = stats::sd))
        )
        testthat::expect_equal(
          object = summary(object = mc, route = "approximate")$se,
          expected = summary(object = mc)$se[approximate]
        )
        testthat::expect_equal(
          object = rownames(
            x = stats::confint(
              object = delta,
              parm = "difference:drift[x,x]",
              route = "difference"
            )
          ),
          expected = "difference:drift[x,x]"
        )
      }
    )
    testthat::test_that(
      desc = paste(text, "plot"),
      code = {
        grDevices::pdf(file = NULL)
        on.exit(expr = grDevices::dev.off())
        for (object in list(delta, mc)) {
          drawn <- plot(x = object)
          s <- summary(object = object)
          s <- s[s$quantity == "beta", ]
          testthat::expect_equal(
            object = sort(x = drawn$est),
            expected = sort(x = s$est)
          )
          testthat::expect_equal(
            object = sort(x = drawn$upper),
            expected = sort(x = s[["97.5%"]])
          )
        }
        drawn <- plot(x = delta, quantity = "psi", route = "difference")
        testthat::expect_equal(
          object = unique(x = drawn$route),
          expected = "difference"
        )
        testthat::expect_error(
          object = plot(x = delta, quantity = "drift"),
          regexp = "quantity"
        )
        order_2 <- FitCTVAR(
          object = list(
            coef = c(b1 = 1.4, b2 = -0.5, p = 0.1, a = 0.2),
            vcov = diag(x = 1e-4, nrow = 4)
          ),
          beta = list(matrix(data = "b1"), matrix(data = "b2")),
          psi = matrix(data = "p"),
          intervals = c(0.5, 1),
          alpha = "a"
        )
        testthat::expect_equal(
          object = unique(x = plot(x = order_2)$quantity),
          expected = "beta_1"
        )
        testthat::expect_equal(
          object = nrow(x = plot(x = order_2, quantity = "alpha")),
          expected = 2
        )
        testthat::expect_error(
          object = summary(object = order_2, route = "difference"),
          regexp = "not available"
        )
        testthat::expect_error(
          object = plot(
            x = FitCTVAR(
              object = fixture$fit,
              beta = fixture$beta,
              psi = fixture$psi
            )
          ),
          regexp = "intervals"
        )
      }
    )
  },
  text = "test-approxCTVAR-fit-ctvar-methods"
)
