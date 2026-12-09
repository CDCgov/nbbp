test_that("nbbp pmf errors on bad input", {
  # require j >= 1
  expect_error(dnbbp(0, 2.0, 0.5))
  # require R > 0
  expect_error(dnbbp(1, -0.5, -0.5))
})

test_that("nbbp pmf spot checks", {
  r <- 0.5
  k <- 0.75

  expect_equal(
    dnbbp(1, r, k),
    0.68173255, # see data-raw/spot_check.R
    tolerance = 1e-3
  )
})

test_that("nbbp pmf computes special/analytical cases right", {
  # At a chain size of 1, the PMF is simply 1 / (1 + R/k)^k
  # e.g. Blumberg and Lloyd-Smith (2013) #9, Nishiura et al. (2011) #16
  r <- 3
  k <- 3
  expect_equal(
    dnbbp(1, r, k),
    0.125
  )

  r <- 1
  k <- 1e9
  expect_equal(
    dnbbp(1, r, k),
    exp(-1),
    tolerance = 1e-6
  )
})

test_that("nbbp matches externally ('pen and paper') computed value", {
  r <- exp(-1)
  k <- log(3)

  expect_equal(
    log(dnbbp(12, r, k)),
    # computed in scipy
    -7.27195537199952
  )
})

test_that("nbbf cdf should be a sum of pmf's", {
  j <- 3
  r <- 2.0
  k <- 0.5
  expect_equal(
    sum(dnbbp(1:j, r, k)),
    pnbbp(j, r, k)
  )
})

test_that("nbbf pmf should sum to 1", {
  j <- 1e6
  r <- c(0.1, 0.33, 0.5, 1.1, 2.5, 4.7)
  k <- c(0.01, 0.1, 0.5, 1.3, 2.6, 9.1)

  for (r_ in r) {
    for (k_ in k) {
      expect_equal(
        sum(dnbbp(1:j, r_, k_, condition_on_extinction = TRUE)),
        1.0
      )

      expect_equal(
        sum(dnbbp(c(1:j, Inf), r_, k_, condition_on_extinction = FALSE)),
        1.0
      )
    }
  }
})

test_that("nbbf pmf should not sum to 1 when R > 1 and we omit the big chains", {
  j <- 1e6
  r <- 2.0
  k <- 0.5

  expect_true(
    abs(sum(dnbbp(1:j, r, k, condition_on_extinction = FALSE)) - 1.0) >
      testthat::testthat_tolerance()
  )
})

test_that("parameter conversion works", {
  r <- 2.0
  k <- 0.5

  prob_size <- nb_param_convert(mu = r, size = k)

  mean_disp <- nb_param_convert(
    prob = prob_size["prob"],
    size = prob_size["size"]
  )

  expect_true(
    all(
      abs(
        mean_disp[c("mu", "size")] - c(r, k)
      ) <
        testthat::testthat_tolerance()
    )
  )

  expect_equal(
    dnbinom(1.0, size = k, mu = r),
    dnbinom(1.0, size = prob_size["size"], prob = prob_size["prob"])
  )
})


test_that("extinction probability matches special cases", {
  r <- exp(1)
  k <- 0.5
  expect_equal(
    nbbp_ep(r, k)$prob,
    (1 + sqrt(8 * r + 1)) / (4 * r)
  )

  k <- 1
  expect_equal(
    nbbp_ep(r, k)$prob,
    1 / r
  )

  k <- 2
  expect_equal(
    nbbp_ep(r, k)$prob,
    (4 + r - sqrt(r^2 + 8 * r)) / (2 * r)
  )
})

test_that("extinction probability approaches Poisson limit for large k", {
  for (k in c(1e15, 1e16, 1e17, Inf)) {
    expect_equal(nbbp_ep(2, k)$prob, 0.20318786997998)
  }
})

test_that("extinction probability is precise near 1", {
  one_minus_ep <- function(r, k) -expm1(.nbbp_log_ep(r, k)$log_prob)
  expect_gte(one_minus_ep(1.5, 1e-10), 7.60e-11)
  expect_lte(one_minus_ep(1.5, 1e-10), 7.65e-11)
  expect_gte(one_minus_ep(1.5, 1e-8), 7.58e-9)
  expect_lte(one_minus_ep(1.5, 1e-8), 7.63e-9)
  expect_gte(one_minus_ep(1 + 1e-6, 1e4), 1.988e-6)
  expect_lte(one_minus_ep(1 + 1e-6, 1e4), 2.001e-6)
  expect_equal(
    one_minus_ep(1 + 1e-8, 1),
    1 - 1 / (1 + 1e-8),
    tolerance = 1e-6
  )
})

test_that("extinction probability is precise near 0", {
  ep <- nbbp_ep(50, 1e4)$prob
  expect_gte(ep, 2.18e-22)
  expect_lte(ep, 2.20e-22)
})

test_that("extinction probability is 1 for r <= 1", {
  expect_equal(nbbp_ep(1, 1)$prob, 1)
  expect_equal(nbbp_ep(0.5, 1)$prob, 1)
})


test_that("symmetry computation works", {
  r_vec <- 1.0 + c(0.1231, 0.54354, 1.21312, 3.35346)
  k_vec <- c(0.07567, 0.68134781, 1.4574, 6454.4532)

  # Do an ugly loop so this doesn't look like 16 tests, it's 1!
  sizes <- 1:100
  max_diffs <- c()
  for (r in r_vec) {
    for (k in k_vec) {
      pr_large <- dnbbp(sizes, r, k, condition_on_extinction = TRUE)
      pr_small <- dnbbp(
        sizes,
        nbbp_small_r(r, k),
        k,
        condition_on_extinction = TRUE
      )
      max_diffs <- c(max_diffs, max(abs(pr_large - pr_small)))
    }
  }
  expect_equal(max(max_diffs), 0.0)
})

test_that("chain summary statistics are correct", {
  r_vec <- c(0.1231, 0.54354, 1.21312, 3.35346)
  k_vec <- c(0.10567, 0.68134781, 1.4574, 6454.4532)

  # Do an ugly loop so this doesn't look like 16 tests
  sizes <- 1:1e6
  means_an <- c()
  means_bf <- c()
  vars_an <- c()
  vars_bf <- c()
  for (r in r_vec) {
    for (k in k_vec) {
      pr <- dnbbp(sizes, r, k, condition_on_extinction = TRUE)
      m <- sum(sizes * pr)
      v <- sum(((sizes - m)^2) * pr)
      brute_force <- c("mean" = m, "var" = v)
      analytical <- nbbp_stats(r, k)

      means_an <- c(means_an, brute_force["mean"])
      means_bf <- c(means_bf, analytical["mean"])
      vars_an <- c(vars_an, analytical["var"])
      vars_bf <- c(vars_bf, brute_force["var"])
    }
  }
  expect_equal(means_an, means_bf, tolerance = 1e-6)
  expect_equal(vars_an, vars_bf, tolerance = 1e-6)
})

test_that("internal broadcasting works as expected", {
  size <- 1:6
  r_small <- 1.0 + c(0.25, 0.5, 0.75)
  k_small <- c(0.01, 0.1)
  coe_small <- c(TRUE, FALSE, TRUE)
  coe_bad_small <- c(TRUE, FALSE, TRUE, TRUE, FALSE)

  r <- rep(r_small, 2)
  k <- rep(k_small, 3)
  coe <- rep(coe_small, 2)
  coe_bad <- c(TRUE, FALSE, TRUE, TRUE, FALSE, TRUE)

  log_ep <- sapply(seq_along(size), function(i) {
    .nbbp_log_ep(r[i], k[i])$log_prob
  })

  expect_equal(
    .handle_conditioning(size, r, k, condition_on_extinction = FALSE),
    list(log_ep = log_ep, log_cond = rep(0.0, length(size)))
  )

  expect_equal(
    .handle_conditioning(size, r, k, condition_on_extinction = coe_small),
    list(log_ep = log_ep, log_cond = ifelse(coe, log_ep, 0.0))
  )

  expect_error(.handle_conditioning(
    size,
    r = r[1],
    k = k[1],
    condition_on_extinction = coe_bad_small
  ))

  expect_warning({
    recyc <- .handle_conditioning(
      size,
      r,
      k,
      condition_on_extinction = coe_bad_small
    )
  })

  expect_equal(
    recyc,
    list(log_ep = log_ep, log_cond = ifelse(coe_bad, log_ep, 0.0))
  )
})

test_that("user-level broadcasting works as expected", {
  max_size <- 10 + 1:12
  r_small <- c(0.25, 0.5, 0.75)
  k_small <- c(0.01, 0.1, 1.0, 10.0)

  r <- rep(r_small, 4)
  k <- rep(k_small, 3)

  cdf_expected <- sapply(seq_along(max_size), function(i) {
    sum(dnbbp(1:max_size[i], r[i], k[i]))
  })

  expect_equal(
    pnbbp(max_size, r, k),
    cdf_expected,
    tolerance = .Machine$double.eps
  )

  pmf_expected <- sapply(seq_along(max_size), function(i) {
    sum(dnbbp(max_size[i], r[i], k[i]))
  })

  expect_equal(
    dnbbp(max_size, r, k),
    pmf_expected,
    tolerance = .Machine$double.eps
  )
})

test_that("rnbbp works", {
  expect_no_error(
    withr::with_seed(42, {
      tmp <- rnbbp(10, 0.1, 0.5, TRUE)
    })
  )
  expect_no_error(
    withr::with_seed(42, {
      tmp <- rnbbp(10, 0.1, 0.5, FALSE)
    })
  )
})

test_that("rnbbp produces what we expect when recycling parameters", {
  withr::with_seed(42, {
    sizes_oneoff <- .rnbbp(10, 0.3, 0.2, FALSE, 1e6)
  })
  withr::with_seed(42, {
    sizes <- rnbbp(10, 0.3, 0.2, FALSE, 1e6)
  })
  expect_equal(sizes, sizes_oneoff)

  withr::with_seed(42, {
    sizes_multi_oneoff <- c(
      .rnbbp(4, 0.3, 0.1, TRUE, 1e6),
      .rnbbp(3, 0.2, 1.0, FALSE, 1e6),
      .rnbbp(3, 0.3, 10.0, TRUE, 1e6)
    )
  })
  withr::with_seed(42, {
    # Internal mapply usage means we get more errors the more length
    # mismatches we have in our inputs, need to soak both up
    expect_warning({
      expect_warning({
        sizes_multi <- rnbbp(
          10,
          c(0.3, 0.2),
          c(0.1, 1.0, 10.0),
          c(TRUE, FALSE),
          1e6
        )
      })
    })
  })
  expect_equal(sizes_multi, sizes_multi_oneoff)
})

test_that("log parameter works correctly in dnbbp", {
  x <- 1:10
  r <- 1.5
  k <- 0.75

  pmf <- dnbbp(x, r, k, log = FALSE)
  log_pmf <- dnbbp(x, r, k, log = TRUE)

  expect_equal(log(pmf), log_pmf, tolerance = 1e-10)
})
