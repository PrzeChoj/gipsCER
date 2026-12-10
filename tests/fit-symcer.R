library(gipsCER)

# Example 3.11. The two fitted covariances differ but their sum is preserved.
edges <- rbind(c(0, 1, 1), c(1, 0, 2), c(1, 2, 0))
model <- symcer_model(1:3, edges)
S <- rbind(c(7, 0, 6), c(0, 1, 0), c(6, 0, 7))
fit <- fit_symcer(model, S)
expected <- rbind(c(7, 0.75, 5.25), c(0.75, 1, 0), c(5.25, 0, 7))
stopifnot(isTRUE(all.equal(fit$Sigma, expected)),
          isTRUE(all.equal(fit$K, solve(expected))))

# Singular data can also identify a model with a shared regression coefficient.
rank_two <- crossprod(rbind(c(1, 1, 0), c(2, 0, 1)))
expected <- rbind(c(5, 1.5, 1.5), c(1.5, 1, 0), c(1.5, 0, 1))
stopifnot(isTRUE(all.equal(fit_symcer(model, rank_two)$Sigma, expected)))

# A missing edge is a zero in K. The nonadjacent leaves share a vertex color.
path <- symcer_model(c(1, 1, 2), rbind(c(0, 0, 1), c(0, 0, 1), c(1, 1, 0)))
fit <- fit_symcer(path, S)
expected <- rbind(c(4, 9/7, 3), c(9/7, 4, 3), c(3, 3, 7))
stopifnot(isTRUE(all.equal(fit$Sigma, expected)), abs(fit$K[1, 2]) < 1e-12)

# The same rank-one S has an interior MLE in the exchangeable model,
# but none in the unrestricted model. The same test applies at any scale.
edge <- rbind(c(0, 1), c(1, 0))
exchangeable <- symcer_model(c(1, 1), edge)
unrestricted <- symcer_model(1:2, edge)
rank_one <- tcrossprod(c(1, 2))
for (scale in c(1e-200, 1, 1e200)) {
    fit <- fit_symcer(exchangeable, scale * rank_one)
    stopifnot(isTRUE(all.equal(fit$Sigma / scale, rbind(c(2.5, 2), c(2, 2.5)))),
              inherits(try(fit_symcer(unrestricted, scale * rank_one), silent = TRUE),
                       "try-error"))
}
stopifnot(inherits(try(fit_symcer(exchangeable, matrix(1, 2, 2)), silent = TRUE),
                   "try-error"),
          inherits(try(fit_symcer(unrestricted, rbind(c(1, 2), c(2, 1))), silent = TRUE),
                   "try-error"))

# Independent, very different scales are both estimable in the full model.
S <- diag(c(1e-160, 1e160))
fit <- fit_symcer(unrestricted, S)
stopifnot(isTRUE(all.equal(diag(fit$Sigma) / diag(S), c(1, 1))),
          isTRUE(all.equal(diag(fit$K) * diag(S), c(1, 1))))

# A small, resolvable positive eigenvalue still yields a finite precision.
S <- matrix(c(1, 1 - 2^-48, 1 - 2^-48, 1), 2)
fit <- fit_symcer(unrestricted, S)
stopifnot(isTRUE(all.equal(fit$K / solve(S, tol = 0), matrix(1, 2, 2))))
