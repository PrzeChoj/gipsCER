# The arguments S and D use the same vertex order as the prepared model.
normalizer_ratio <- function(model, S, n, delta, D, log = FALSE) {
    if (!inherits(model, "symcer_model")) {
        stop("model must be created by symcer_model().", call. = FALSE)
    }
    if (!is_scalar_number(n) || n <= 0 || n != floor(n)) {
        stop("n must be a positive whole number.", call. = FALSE)
    }
    if (!is_scalar_number(delta) || delta <= 0) {
        stop("delta must be a positive finite number.", call. = FALSE)
    }
    if (!is.logical(log) || length(log) != 1L || is.na(log)) {
        stop("log must be TRUE or FALSE.", call. = FALSE)
    }
    S <- symmetric_input(S, model$p, "S")
    D <- symmetric_input(D, model$p, "D")

    # Theorem 4.14 requires every prior gamma shape to be strictly positive.
    # This form keeps small positive delta accurate when the threshold is zero.
    threshold <- vapply(model$components, function(part) {
        (2 * (part$mu - 1) - part$m) / part$mu
    }, numeric(1L))
    if (delta <= max(threshold)) {
        stop(sprintf("The prior is improper: delta must exceed %s for this model.",
                     format(max(threshold), digits = 15L)), call. = FALSE)
    }

    prior_root <- tryCatch(chol(D), error = function(e) {
        stop("D must be positive definite.", call. = FALSE)
    }) / sqrt(2)

    # Stack square roots so that crossprod(posterior_root) = (D + n*S)/2.
    # This preserves the contribution from D even when S has deficient rank.
    spectrum <- eigen(S, symmetric = TRUE)
    tolerance <- 8 * model$p * .Machine$double.eps * max(abs(spectrum$values))
    if (min(spectrum$values) < -tolerance) {
        stop("S must be positive semidefinite.", call. = FALSE)
    }
    positive <- which(spectrum$values > 0)
    data_root <- sqrt(spectrum$values[positive]) *
        t(spectrum$vectors[, positive, drop = FALSE])
    posterior_root <- rbind(prior_root, sqrt(n / 2) * data_root)

    contributions <- vapply(seq_along(model$components), function(i) {
        part <- model$components[[i]]
        prior <- weighted_log_factors(part, prior_root)
        posterior <- weighted_log_factors(part, posterior_root)
        shape <- (delta - threshold[i]) * (part$mu / 2)
        increment <- n * (part$mu / 2)

        # lgamma(increment) - lbeta(shape, increment) equals the log gamma
        # increment without subtracting two close values for large shape.
        gamma_change <- lgamma(increment) - lbeta(shape, increment)
        gamma_change - increment * (base::log(part$mu) + posterior$schur) -
            shape * (posterior$schur - prior$schur) -
            (posterior$psi - prior$psi) / 2
    }, numeric(1L))
    log_ratio <- sum(contributions)
    if (log) log_ratio else exp(log_ratio)
}

is_scalar_number <- function(x) {
    is.numeric(x) && is.null(dim(x)) && length(x) == 1L && is.finite(x)
}

symmetric_input <- function(x, p, argument) {
    if (!is.matrix(x) || !is.numeric(x) || any(dim(x) != p) ||
        any(!is.finite(x))) {
        stop(sprintf("%s must be a finite numeric %d by %d matrix.", argument, p, p),
             call. = FALSE)
    }
    tolerance <- 8 * .Machine$double.eps * max(abs(x))
    if (max(abs(x - t(x))) > tolerance) {
        stop(sprintf("%s must be symmetric.", argument), call. = FALSE)
    }
    # Use the same triangle for eigen() and chol() if inputs differ by roundoff.
    lower <- lower.tri(x)
    x[lower] <- t(x)[lower]
    unname(x)
}

weighted_log_factors <- function(part, root) {
    ray <- (root %*% part$W) / sqrt(part$mu)
    if (!part$m) {
        return(list(schur = 2 * log(norm(ray, "F")), psi = 0))
    }

    # Algorithm 3 uses the Gram matrix of the A-weighted basis. QR of its
    # columns gives the same triangular factor without squaring their
    # condition number. With the ray last, its final squared pivot is the
    # Schur complement; the preceding pivots give det(Psi).
    basis <- vapply(part$U, function(U) as.vector(root %*% U),
                    numeric(length(ray)))
    augmented <- cbind(basis, as.vector(ray))
    triangular <- qr.R(qr(augmented, tol = 0))
    log_pivots <- log(abs(diag(triangular)))
    if (any(!is.finite(log_pivots))) {
        stop("Could not resolve a positive weighted Gram pivot.", call. = FALSE)
    }
    list(schur = 2 * log_pivots[part$m + 1L],
         psi = 2 * sum(log_pivots[seq_len(part$m)]) - part$log_gram)
}
