appendix_b_example <- function() {
    edge_colors <- rbind(
        c(0, 1, 2, 1, 3),
        c(1, 0, 1, 2, 3),
        c(2, 1, 0, 1, 3),
        c(1, 2, 1, 0, 3),
        c(3, 3, 3, 3, 0)
    )
    Z <- rbind(c(1, 1, 1, 1, 1), c(1, -1, 1, -1, 0))
    list(model = symcer_model(c(1, 1, 1, 1, 2), edge_colors),
         S = crossprod(Z) / nrow(Z), n = nrow(Z), D = diag(5))
}

test_that("the Appendix B ratio agrees with equations (35) and (36)", {
    # Both equations use a known zero mean.
    x <- appendix_b_example()
    ratio <- normalizer_ratio(x$model, x$S, x$n, delta = 3, D = x$D)
    log_ratio <- normalizer_ratio(x$model, x$S, x$n, delta = 3, D = x$D, log = TRUE)
    expect_equal(ratio, 5^(-5/2), tolerance = 1e-10)
    expect_equal(log_ratio, -5/2 * log(5), tolerance = 1e-10)
})

test_that("the Appendix B log ratio agrees with gips", {
    skip_if_not_installed("gips")
    x <- appendix_b_example()
    log_ratio <- normalizer_ratio(x$model, x$S, x$n, delta = 3, D = x$D, log = TRUE)
    reference <- gips::gips(x$S, x$n, delta = 3, D_matrix = x$D,
                            was_mean_estimated = FALSE, perm = "(1,2,3,4)(5)")
    expect_equal(log_ratio, as.numeric(gips::log_posteriori_of_gips(reference)),
                 tolerance = 1e-10)
})

test_that("a triangle with distinct colors gives the full Wishart ratio", {
    complete <- symcer_model(1:3, rbind(c(0, 1, 2), c(1, 0, 3), c(2, 3, 0)))
    # A dense scale exercises the off-diagonal entries of a two-dimensional Gram matrix.
    D <- rbind(c(3, 1, 0), c(1, 4, 1), c(0, 1, 2))
    Z <- rbind(c(1, 2, -1), c(2, -1, 1))
    S <- crossprod(Z) / nrow(Z)
    log_wishart <- function(delta, scale) {
        p <- nrow(scale)
        a <- (delta + p - 1) / 2
        log_det <- as.numeric(determinant(scale, logarithm = TRUE)$modulus)
        p * a * log(2) - a * log_det + sum(lgamma(a - (seq_len(p) - 1) / 2))
    }
    expected <- log_wishart(5.5, D + crossprod(Z)) - log_wishart(3.5, D)
    expect_equal(normalizer_ratio(complete, S, nrow(Z), 3.5, D, log = TRUE),
                 expected, tolerance = 1e-10)
})

test_that("one edge color can share a parameter across two later blocks", {
    # Example 3.11. At A = D/2, integrating over the shared parameter gives
    # h = A11 - (A12 + A13)^2 / (A22 + 2*A23 + A33) = 5/3. With n = 2,
    # S = 0 and delta = 2, the gamma recurrence gives (3/2)^2 / (h * 2).
    shared <- symcer_model(1:3, rbind(c(0, 1, 1), c(1, 0, 2), c(1, 2, 0)))
    D <- 2 * rbind(c(2, 1, 0), c(1, 2, 0), c(0, 0, 1))
    expect_equal(normalizer_ratio(shared, matrix(0, 3, 3), 2, 2, D),
                 27/40, tolerance = 1e-10)
})

test_that("proportional projected columns give two full 2-by-2 Wishart factors", {
    # The two cross-block colors of <(1 2)(3 4)> yield a rank-one Gram matrix
    # in each eigenspace. The symmetric and antisymmetric cones each contribute
    # Gamma(5/2)/Gamma(3/2) = 3/2 at A = I.
    paired <- symcer_model(c(1, 1, 2, 2),
                           rbind(c(0, 1, 3, 4), c(1, 0, 4, 3),
                                 c(3, 4, 0, 2), c(4, 3, 2, 0)))
    expect_equal(normalizer_ratio(paired, matrix(0, 4, 4), 2, 2, 2 * diag(4)),
                 (3/2)^2, tolerance = 1e-10)
})

test_that("the coloring of (1234)(56) has the same Gram ranks across seeds", {
    edges <- rbind(c(0, 1, 2, 1, 3, 4), c(1, 0, 1, 2, 4, 3),
                   c(2, 1, 0, 1, 3, 4), c(1, 2, 1, 0, 4, 3),
                   c(3, 4, 3, 4, 0, 5), c(4, 3, 4, 3, 5, 0))

    # Only the constant and alternating modes of the 4-cycle couple to
    # the 2-cycle. Each contributes one independent direction.
    for (seed in c(1L, 9L)) {
        set.seed(seed)
        model <- symcer_model(c(1, 1, 1, 1, 2, 2), edges)
        ranks <- vapply(model$components, function(part) part$m, integer(1))
        expect_identical(sort(ranks), c(0L, 0L, 0L, 1L, 1L))

        # The two coupled modes each contribute 3/2 and the rank-two
        # eigenspace contributes Gamma(3) / (4 * Gamma(1)) = 1/2.
        ratio <- normalizer_ratio(model, matrix(0, 6, 6), 2, 2, 2 * diag(6))
        expect_equal(ratio, 9/8, tolerance = 1e-10)
        expect_equal(fit_symcer(model, diag(6))$K, diag(6), tolerance = 1e-10)
    }
})

test_that("the scalar precision model has a proper prior for delta above one", {
    # With no edges and one vertex color K = k*I_2. Its normalizer is a
    # one-dimensional gamma integral.
    scalar <- symcer_model(c(1, 1), matrix(0, 2, 2))
    S <- matrix(0, 2, 2)
    expect_equal(normalizer_ratio(scalar, S, 1, 1.5, diag(2)), 0.5,
                 tolerance = 1e-10)
    expect_error(normalizer_ratio(scalar, S, 1, 1, diag(2)))
})
