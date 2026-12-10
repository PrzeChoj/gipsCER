# The arguments S and D use the same vertex order as the prepared model.
#' Evaluate the normalizing-constant ratio for one symCER model
#'
#' Computes \eqn{I_{g,c}(\delta+n,D+nS)/I_{g,c}(\delta,D)}. Under equal prior
#' model probabilities this ratio is proportional to posterior model probability.
#'
#' @param model A model prepared by [symcer_model()].
#' @param S Symmetric positive semidefinite matrix `crossprod(Z) / n`, where
#'   rows of `Z` are observations with known mean zero. Singular matrices are allowed.
#' @param n Positive integer number of observations.
#' @param delta Positive prior shape satisfying the convergence condition below.
#' @param D Symmetric positive definite prior scale matrix in the same vertex order as `S`.
#' @param log Return the natural logarithm of the ratio if `TRUE`.
#' @return A single numeric value on the requested scale.
#' @details Supply `S` and `D` in model order. Theorem 4.14 requires
#'   \eqn{\mu_{i,\alpha}(\delta-2)+m_{i,\alpha}+2>0} for each component.
#'   Algorithm 3 uses QR to compute the Schur complement. Use `log = TRUE`
#'   for comparisons when the ratio overflows or underflows.
#' @examples
#' # Appendix B, equations (35) and (36)
#' edge_colors <- rbind(
#'   c(0, 1, 2, 1, 3),
#'   c(1, 0, 1, 2, 3),
#'   c(2, 1, 0, 1, 3),
#'   c(1, 2, 1, 0, 3),
#'   c(3, 3, 3, 3, 0)
#' )
#' model <- symcer_model(c(1, 1, 1, 1, 2), edge_colors)
#' Z <- rbind(c(1, 1, 1, 1, 1), c(1, -1, 1, -1, 0))
#' n <- nrow(Z)
#' S <- crossprod(Z) / n
#' normalizer_ratio(model, S, n, delta = 3, D = diag(5))             # 5^(-5/2)
#' normalizer_ratio(model, S, n, delta = 3, D = diag(5), log = TRUE) # -2.5 * log(5)
#' @md
#' @export
normalizer_ratio <- function(model, S, n, delta, D, log = FALSE) {
    if (!inherits(model, "symcer_model")) {
        stop("model must be created by symcer_model().", call. = FALSE)
    }
    if (!is.logical(log) || length(log) != 1L || is.na(log)) {
        stop("log must be TRUE or FALSE.", call. = FALSE)
    }
    inputs <- prepare_ratio_inputs(S, n, delta, D, model$p)
    log_ratio <- score_prepared_model(model, inputs)
    if (log) log_ratio else exp(log_ratio)
}

# All models in an exhaustive search share the same two quadratic forms.
prepare_ratio_inputs <- function(S, n, delta, D, p) {
    if (!is_scalar_number(n) || n <= 0 || n != floor(n)) {
        stop("n must be a positive whole number.", call. = FALSE)
    }
    if (!is_scalar_number(delta) || delta <= 0) {
        stop("delta must be a positive finite number.", call. = FALSE)
    }
    S <- symmetric_input(S, p, "S")
    D <- symmetric_input(D, p, "D")

    prior_root <- tryCatch(chol(D), error = function(e) {
        stop("D must be positive definite.", call. = FALSE)
    }) / sqrt(2)

    # Stack square roots so that crossprod(posterior_root) = (D + n*S)/2.
    # This preserves the contribution from D even when S has deficient rank.
    spectrum <- eigen(S, symmetric = TRUE)
    tolerance <- 8 * p * .Machine$double.eps * max(abs(spectrum$values))
    if (min(spectrum$values) < -tolerance) {
        stop("S must be positive semidefinite.", call. = FALSE)
    }
    positive <- which(spectrum$values > 0)
    data_root <- sqrt(spectrum$values[positive]) *
        t(spectrum$vectors[, positive, drop = FALSE])
    posterior_root <- rbind(prior_root, sqrt(n / 2) * data_root)
    list(prior_root = prior_root, posterior_root = posterior_root, n = n, delta = delta)
}

score_prepared_model <- function(model, inputs, vertex_order = NULL, allow_improper = FALSE) {
    # Theorem 4.14 requires every prior gamma shape to be strictly positive.
    # This form keeps small positive delta accurate when the threshold is zero.
    threshold <- vapply(model$components, function(part) {
        (2 * (part$mu - 1) - part$m) / part$mu
    }, numeric(1L))
    if (inputs$delta <= max(threshold)) {
        if (allow_improper) return(NA_real_)
        stop(sprintf("The prior is improper: delta must exceed %s for this model.",
                     format(max(threshold), digits = 15L)), call. = FALSE)
    }
    prior_root <- inputs$prior_root
    posterior_root <- inputs$posterior_root
    if (!is.null(vertex_order)) {
        # Permuting the columns of a root permutes both axes of its crossproduct.
        prior_root <- prior_root[, vertex_order, drop = FALSE]
        posterior_root <- posterior_root[, vertex_order, drop = FALSE]
    }

    contributions <- vapply(seq_along(model$components), function(i) {
        part <- model$components[[i]]
        prior <- weighted_log_factors(part, prior_root)
        posterior <- weighted_log_factors(part, posterior_root)
        shape <- (inputs$delta - threshold[i]) * (part$mu / 2)
        increment <- inputs$n * (part$mu / 2)

        # lgamma(increment) - lbeta(shape, increment) equals the log gamma
        # increment without subtracting two close values for large shape.
        gamma_change <- lgamma(increment) - lbeta(shape, increment)
        gamma_change - increment * (base::log(part$mu) + posterior$schur) -
            shape * (posterior$schur - prior$schur) -
            (posterior$psi - prior$psi) / 2
    }, numeric(1L))
    log_ratio <- sum(contributions)
    if (is.na(log_ratio)) {
        stop("The log ratio is numerically undefined at this scale.", call. = FALSE)
    }
    log_ratio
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

# Vectorized weighted basis, followed by the unnormalized diagonal direction.
weighted_component_columns <- function(part, root) {
    ray <- as.vector(root %*% part$W)
    if (!part$m) return(matrix(ray, ncol = 1L))
    basis <- vapply(part$U, function(U) as.vector(root %*% U), numeric(length(ray)))
    cbind(matrix(basis, nrow = length(ray), ncol = part$m), ray)
}

weighted_log_factors <- function(part, root) {
    augmented <- weighted_component_columns(part, root)
    ray_col <- part$m + 1L
    augmented[, ray_col] <- augmented[, ray_col] / sqrt(part$mu)
    if (!part$m) {
        return(list(schur = 2 * log(norm(augmented, "F")), psi = 0))
    }

    # Algorithm 3 uses the Gram matrix of the A-weighted basis. QR of its
    # columns gives the same triangular factor without squaring their
    # condition number. With the ray last, its final squared pivot is the
    # Schur complement; the preceding pivots give det(Psi).
    triangular <- qr.R(qr(augmented, tol = 0))
    log_pivots <- log(abs(diag(triangular)))
    if (any(!is.finite(log_pivots))) {
        stop("Could not resolve a positive weighted Gram pivot.", call. = FALSE)
    }
    list(schur = 2 * log_pivots[part$m + 1L],
         psi = 2 * sum(log_pivots[seq_len(part$m)]) - part$log_gram)
}
