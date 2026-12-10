test_that("the fit in Example 3.11 preserves the sum of differently fitted covariances", {
    edges <- rbind(c(0, 1, 1), c(1, 0, 2), c(1, 2, 0))
    model <- symcer_model(1:3, edges)
    S <- rbind(c(7, 0, 6), c(0, 1, 0), c(6, 0, 7))
    expected <- rbind(c(7, 0.75, 5.25), c(0.75, 1, 0), c(5.25, 0, 7))

    fit <- fit_symcer(model, S)

    expect_equal(fit$Sigma, expected)
    expect_equal(fit$K, solve(expected))
})

test_that("rank-two data can identify a shared regression coefficient", {
    edges <- rbind(c(0, 1, 1), c(1, 0, 2), c(1, 2, 0))
    model <- symcer_model(1:3, edges)
    rank_two <- crossprod(rbind(c(1, 1, 0), c(2, 0, 1)))
    expected <- rbind(c(5, 1.5, 1.5), c(1.5, 1, 0), c(1.5, 0, 1))

    expect_equal(fit_symcer(model, rank_two)$Sigma, expected)
})

test_that("a missing edge between equally colored leaves gives zero precision", {
    edges <- rbind(c(0, 0, 1), c(0, 0, 1), c(1, 1, 0))
    path <- symcer_model(c(1, 1, 2), edges)
    S <- rbind(c(7, 0, 6), c(0, 1, 0), c(6, 0, 7))
    expected <- rbind(c(4, 9/7, 3), c(9/7, 4, 3), c(3, 3, 7))

    fit <- fit_symcer(path, S)

    expect_equal(fit$Sigma, expected)
    expect_lt(abs(fit$K[1, 2]), 1e-12)
})

test_that("rank-one data identify only the exchangeable fit at each scale", {
    edge <- rbind(c(0, 1), c(1, 0))
    exchangeable <- symcer_model(c(1, 1), edge)
    unrestricted <- symcer_model(1:2, edge)
    rank_one <- tcrossprod(c(1, 2))
    expected <- rbind(c(2.5, 2), c(2, 2.5))

    for (scale in c(1e-200, 1, 1e200)) {
        S <- scale * rank_one
        fit <- fit_symcer(exchangeable, S)
        expect_equal(fit$Sigma / scale, expected)
        expect_error(fit_symcer(unrestricted, S), "MLE")
    }
})

test_that("perfect correlation can preclude an exchangeable MLE", {
    edge <- rbind(c(0, 1), c(1, 0))
    exchangeable <- symcer_model(c(1, 1), edge)

    expect_error(fit_symcer(exchangeable, matrix(1, 2, 2)), "MLE")
})

test_that("the fit rejects an indefinite empirical covariance", {
    edge <- rbind(c(0, 1), c(1, 0))
    unrestricted <- symcer_model(1:2, edge)
    S <- rbind(c(1, 2), c(2, 1))

    expect_error(fit_symcer(unrestricted, S), "positive semidefinite")
})

test_that("independent variances on very different scales are estimable", {
    edge <- rbind(c(0, 1), c(1, 0))
    unrestricted <- symcer_model(1:2, edge)
    S <- diag(c(1e-160, 1e160))

    fit <- fit_symcer(unrestricted, S)

    expect_equal(diag(fit$Sigma) / diag(S), c(1, 1))
    expect_equal(diag(fit$K) * diag(S), c(1, 1))
})

test_that("a small resolvable positive eigenvalue yields the fitted precision", {
    edge <- rbind(c(0, 1), c(1, 0))
    unrestricted <- symcer_model(1:2, edge)
    S <- matrix(c(1, 1 - 2^-48, 1 - 2^-48, 1), 2)

    fit <- fit_symcer(unrestricted, S)

    expect_equal(fit$K / solve(S, tol = 0), matrix(1, 2, 2))
})
