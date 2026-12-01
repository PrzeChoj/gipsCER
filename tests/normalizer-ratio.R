library(gipsCER)

close_to <- function(value, target) {
    isTRUE(all.equal(value, target, tolerance = 1e-10))
}

# Appendix B, equations (35) and (36), with a known zero mean.
edge_colors <- rbind(
    c(0, 1, 2, 1, 3),
    c(1, 0, 1, 2, 3),
    c(2, 1, 0, 1, 3),
    c(1, 2, 1, 0, 3),
    c(3, 3, 3, 3, 0)
)
model <- symcer_model(c(1, 1, 1, 1, 2), edge_colors)
Z <- rbind(c(1, 1, 1, 1, 1), c(1, -1, 1, -1, 0))
n <- nrow(Z)
S <- crossprod(Z) / n
D <- diag(5)
log_ratio <- normalizer_ratio(model, S, n, delta = 3, D = D, log = TRUE)
stopifnot(
    close_to(normalizer_ratio(model, S, n, delta = 3, D = D), 5^(-5/2)),
    close_to(log_ratio, -5/2 * log(5))
)
if (requireNamespace("gips", quietly = TRUE)) {
    reference <- gips::gips(S, n, delta = 3, D_matrix = D,
                            was_mean_estimated = FALSE, perm = "(1,2,3,4)(5)")
    stopifnot(close_to(log_ratio, as.numeric(gips::log_posteriori_of_gips(reference))))
}

# Distinct colors on a triangle give the full Wishart integral. Use a dense
# scale to exercise the off-diagonal entries of a two-dimensional Gram matrix.
complete <- symcer_model(1:3, rbind(c(0, 1, 2), c(1, 0, 3), c(2, 3, 0)))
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
stopifnot(close_to(normalizer_ratio(complete, S, nrow(Z), 3.5, D, log = TRUE),
                   expected))

# Example 3.11. Edges 12 and 13 share one parameter across two later blocks.
# At A = D/2, integrating over that shared parameter gives the Schur term
# h = A11 - (A12 + A13)^2 / (A22 + 2*A23 + A33) = 5/3. With n = 2,
# S = 0 and delta = 2, the gamma recurrence gives (3/2)^2 / (h * 2).
shared <- symcer_model(1:3, rbind(c(0, 1, 1), c(1, 0, 2), c(1, 2, 0)))
D <- 2 * rbind(c(2, 1, 0), c(1, 2, 0), c(0, 0, 1))
stopifnot(close_to(normalizer_ratio(shared, matrix(0, 3, 3), 2, 2, D), 27/40))

# The two cross-block colors of the group <(1 2)(3 4)> yield proportional
# projected columns in each eigenspace. The Gram matrix has rank one.
# In the symmetric and antisymmetric coordinates this is two full 2x2
# cones, each contributing Gamma(5/2)/Gamma(3/2) = 3/2 at A = I.
paired <- symcer_model(c(1, 1, 2, 2), rbind(c(0, 1, 3, 4), c(1, 0, 4, 3),
                                             c(3, 4, 0, 2), c(4, 3, 2, 0)))
stopifnot(close_to(normalizer_ratio(paired, matrix(0, 4, 4), 2, 2, 2 * diag(4)),
                   (3/2)^2))

# No edges and one vertex color give K = k*I_2. The prior is proper for
# delta > 1, and its normalizer is a one-dimensional gamma integral.
scalar <- symcer_model(c(1, 1), matrix(0, 2, 2))
S <- matrix(0, 2, 2)
stopifnot(
    close_to(normalizer_ratio(scalar, S, 1, 1.5, diag(2)), 0.5),
    inherits(try(normalizer_ratio(scalar, S, 1, 1, diag(2)), silent = TRUE),
             "try-error")
)
