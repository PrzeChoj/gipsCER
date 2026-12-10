#' Fit a Gaussian model on a symmetric CER graph
#'
#' Computes the maximum likelihood estimates of the precision and covariance
#' matrices by solving one least squares problem per model component.
#'
#' @param model An ordered model prepared by [symcer_model()].
#' @param S Empirical covariance matrix in the same vertex order as `model`.
#'   For a Gaussian MLE, divide the scatter matrix by the sample size.
#'   A positive semidefinite, singular matrix is allowed.
#' @return A list with `Sigma`, the fitted covariance matrix, and `K`, its
#'   inverse. The precision matrix satisfies the graph's zeros and color
#'   constraints. The fitted covariance matches the empirical mean entry for
#'   each vertex and edge color. An error is raised if the component problems
#'   have insufficient numerical rank to determine a positive definite MLE.
#' @examples
#' edges <- rbind(c(0, 1, 1), c(1, 0, 2), c(1, 2, 0))
#' model <- symcer_model(1:3, edges)
#' S <- rbind(c(7, 0, 6), c(0, 1, 0), c(6, 0, 7))
#' fit_symcer(model, S)$Sigma
#' @md
#' @export
fit_symcer <- function(model, S) {
    if (!inherits(model, "symcer_model")) {
        stop("model must be created by symcer_model().", call. = FALSE)
    }
    S <- symmetric_input(S, model$p, "S")
    root <- fit_covariance_root(S)
    sd <- sqrt(diag(S))
    factors <- lapply(model$components, fit_component_factor, root = root, sd = sd)
    factor <- do.call(cbind, factors)

    # K = factor %*% t(factor). Solve with its square root before forming Sigma.
    K <- tcrossprod(factor)
    Sigma <- crossprod(solve(factor, tol = 0))
    if (any(!is.finite(K)) || any(!is.finite(Sigma))) {
        stop("The fitted matrices exceed the available numerical range.", call. = FALSE)
    }
    list(Sigma = Sigma, K = K)
}

fit_covariance_root <- function(S) {
    variance <- diag(S)
    if (any(variance < 0) || any(S[variance == 0, , drop = FALSE] != 0)) {
        stop("S must be positive semidefinite.", call. = FALSE)
    }
    active <- which(variance > 0)
    if (!length(active)) {
        stop("The MLE does not exist when S is zero.", call. = FALSE)
    }

    # Determine rank in correlation units so a change of measurement units
    # does not by itself discard a direction. Return a root in the original units.
    sd <- sqrt(variance[active])
    correlation <- S[active, active, drop = FALSE] / sd
    correlation <- sweep(correlation, 2L, sd, "/")
    tolerance <- 8 * length(active) * .Machine$double.eps
    if (any(!is.finite(correlation)) || max(abs(correlation)) > 1 + tolerance) {
        stop("S must be positive semidefinite.", call. = FALSE)
    }
    # A reliable Cholesky pivot can resolve a small positive variance more
    # accurately than an eigenvalue cutoff applied to the whole matrix.
    triangular <- tryCatch(chol(correlation), error = function(e) NULL)
    if (!is.null(triangular) && min(diag(triangular)) > sqrt(tolerance)) {
        root <- matrix(0, length(active), ncol(S))
        root[, active] <- sweep(triangular, 2L, sd, "*")
        return(root)
    }

    spectrum <- eigen(correlation, symmetric = TRUE)
    cutoff <- tolerance * max(spectrum$values)
    if (min(spectrum$values) < -cutoff) {
        stop("S must be positive semidefinite.", call. = FALSE)
    }
    keep <- which(spectrum$values > cutoff)
    root <- matrix(0, length(keep), ncol(S))
    directions <- sweep(spectrum$vectors[, keep, drop = FALSE], 1L, sd, "*")
    root[, active] <- sqrt(spectrum$values[keep]) * t(directions)
    root
}

fit_component_factor <- function(part, root, sd) {
    # The last column is the response vec(root %*% W). Earlier columns
    # are the regressors vec(root %*% U_j).
    columns <- weighted_component_columns(part, root)
    response <- ncol(columns)
    tol <- 8 * max(dim(columns), ncol(root)) * .Machine$double.eps
    rank_error <- "The MLE does not exist or cannot be resolved at numerical precision."
    if (nrow(columns) < response) stop(rank_error, call. = FALSE)
    scales <- apply(abs(columns), 2L, max)
    if (any(scales == 0)) stop(rank_error, call. = FALSE)

    if (nrow(root) < ncol(root)) {
        # A direction in the null space can yield only roundoff after the
        # matrix product. Check before normalizing such a column to unit scale.
        directions <- c(part$U, list(part$W))
        bounds <- vapply(directions, function(B) max(abs(sd * B)), numeric(1L))
        if (any(scales <= tol * bounds)) stop(rank_error, call. = FALSE)
    }

    qr_fit <- qr(sweep(columns, 2L, scales, "/"), tol = tol)
    if (qr_fit$rank < response) stop(rank_error, call. = FALSE)
    triangular <- qr.R(qr_fit)
    # In the scaled regression the last pivot is the residual norm. Undo
    # column scaling in the factor itself to avoid squaring extreme scales.
    B <- part$W / scales[response]
    if (part$m) {
        j <- seq_len(part$m)
        coefficients <- backsolve(triangular[j, j, drop = FALSE], triangular[j, response])
        for (k in j) B <- B - coefficients[k] * (part$U[[k]] / scales[k])
    }
    B * (sqrt(part$mu) / abs(triangular[response, response]))
}
