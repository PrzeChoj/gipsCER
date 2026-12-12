#' Prepare an ordered symmetric CER model
#'
#' Precompute the components used by [normalizer_ratio()] and [fit_symcer()].
#'
#' @param vertex_colors Consecutive vertex-color blocks numbered 1, 2, ... in
#'   a color perfect elimination order satisfying (M1) and (M2).
#' @inheritParams check_symcer
#' @return A reusable model of class `symcer_model`. Supply data and prior
#'   scale matrices in the same vertex order.
#' @details The constructor assumes a valid order. Use [check_symcer()] to find
#'   one. For blocks with internal edges, Algorithm 2 uses random combinations
#'   of intersection matrices, with direct simultaneous decomposition as a
#'   fallback. Set the R seed to reproduce the draws. The choice of basis
#'   preserves the model score up to rounding.
#' @references Chojecki, Graczyk, Ishi and Kołodziejek (2026).
#'   A new class of colored Gaussian graphical models with explicit normalizing
#'   constants. \doi{10.48550/arXiv.2601.16945}.
#' @examples
#' # A three-vertex path. The two leaves share a vertex color.
#' edges <- rbind(c(0, 0, 1), c(0, 0, 1), c(1, 1, 0))
#' model <- symcer_model(c(1, 1, 2), edges)
#' @md
#' @export
symcer_model <- function(vertex_colors, edge_colors) {
    p <- length(vertex_colors)
    if (!is.numeric(vertex_colors) || !is.null(dim(vertex_colors)) ||
        p == 0L || any(!is.finite(vertex_colors)) ||
        vertex_colors[1L] != 1L || any(!diff(vertex_colors) %in% 0:1)) {
        stop("vertex_colors must contain consecutive blocks numbered 1, 2, ... in order.")
    }
    validate_edge_colors(edge_colors, p)

    components <- list()
    for (vertices in split(seq_len(p), vertex_colors)) {
        later <- which(vertex_colors > vertex_colors[vertices[1L]])
        internal <- edge_colors[vertices, vertices, drop = FALSE]
        outgoing <- edge_colors[later, vertices, drop = FALSE]
        # A given color can connect the same earlier class to several later
        # classes. Its indicator is a single basis element across all of them.
        colors <- unique(outgoing[outgoing > 0])
        masks <- lapply(colors, function(color) 1 * (outgoing == color))
        for (frame in joint_eigenspaces(internal)) {
            component <- gram_component(frame, masks, vertices, later, p)
            components[[length(components) + 1L]] <- component
        }
    }
    structure(list(p = p, components = components), class = "symcer_model")
}

joint_eigenspaces <- function(block) {
    size <- nrow(block)
    colors <- unique(block[block > 0])
    d <- length(colors) + 1L
    if (d == 1L) {
        return(list(diag(size)))
    }

    # Relation 1 is the loop color. Uncolored nonedges have index zero.
    relation <- matrix(match(block, colors, nomatch = -1L) + 1L, size, size)
    diag(relation) <- 1L
    norms <- sqrt(tabulate(relation, nbins = d))
    representatives <- arrayInd(match(seq_len(d), relation), dim(relation))
    counts <- array(0, c(d, d, d))
    for (ell in seq_len(d)) {
        # (A_k A_h)[v,w] counts intermediates with first color k, then h.
        # Under (M1),(M2), one representative (v,w) per relation suffices.
        first <- relation[representatives[ell, 1L], ]
        second <- relation[, representatives[ell, 2L]]
        keep <- first > 0L & second > 0L
        indices <- second[keep] + (first[keep] - 1L) * d
        counts[ell, , ] <- tabulate(indices, nbins = d * d)
    }

    # Algorithm 2 in the Frobenius-orthonormal basis A_k / ||A_k||:
    # each intersection matrix is then real symmetric by self-adjointness.
    norm_ratio <- outer(norms, norms, "/")
    for (k in seq_len(d)) {
        counts[, , k] <- counts[, , k] * norm_ratio
    }
    for (attempt in seq_len(4L)) {
        mixture <- matrix(counts, nrow = d * d) %*% stats::runif(d)
        eig <- eigen(matrix(mixture, d, d), symmetric = TRUE)
        gap_tol <- sqrt(.Machine$double.eps) * max(1, abs(eig$values))
        if (any(abs(diff(eig$values)) <= gap_tol)) {
            next
        }
        # The projection of the identity onto common eigenvector v has
        # coordinates sqrt(size) * v[1] * v. Dividing by the Frobenius
        # norms gives the coefficients Q[alpha, ] / size in the color basis.
        ranks <- size * eig$vectors[1L, ]^2
        mu <- as.integer(round(ranks))
        rank_tol <- min(0.25, sqrt(.Machine$double.eps) * d * size)
        if (any(mu < 1L) || sum(mu) != size ||
            any(abs(ranks - mu) > rank_tol)) {
            next
        }
        return(lapply(seq_len(d), function(alpha) {
            v <- eig$vectors[, alpha]
            coef <- sqrt(size) * v[1L] * v / norms
            projection <- matrix(c(0, coef)[relation + 1L], size, size)
            eigen(projection, symmetric = TRUE)$vectors[, seq_len(mu[alpha]), drop = FALSE]
        }))
    }
    direct_eigenspaces(block)
}

# If the Random Method cannot reliably separate the joint eigenvalues,
# successively split the full block into common eigenspaces of its colors.
direct_eigenspaces <- function(block) {
    size <- nrow(block)
    spaces <- list(diag(size))
    colors <- unique(block[block > 0])
    for (color in colors) {
        indicator <- 1 * (block == color)
        tol <- 64 * size * .Machine$double.eps * max(rowSums(indicator))
        refined <- list()
        for (space in spaces) {
            parts <- list(space)
            if (ncol(space) > 1L) {
                restriction <- crossprod(space, indicator %*% space)
                eig <- eigen(restriction, symmetric = TRUE)
                groups <- cumsum(c(TRUE, abs(diff(eig$values)) > tol))
                if (max(groups) > 1L) {
                    indices <- split(seq_along(groups), groups)
                    parts <- lapply(indices, function(j) {
                        space %*% eig$vectors[, j, drop = FALSE]
                    })
                }
            }
            refined <- c(refined, unname(parts))
        }
        spaces <- refined
    }
    # The additional color is the loop class, represented by the identity.
    if (length(spaces) != length(colors) + 1L) {
        stop("Cannot resolve the expected joint eigenspaces of a diagonal color block.")
    }
    spaces
}

gram_component <- function(frame, masks, vertices, later, p) {
    mu <- ncol(frame)
    W <- matrix(0, p, mu)
    W[vertices, ] <- frame
    component <- list(mu = mu, m = 0L, W = W, U = list(), log_gram = 0)
    if (!length(masks)) {
        return(component)
    }

    projected <- lapply(masks, function(mask) mask %*% frame)
    # Stacking as columns turns Frobenius inner products into a crossproduct.
    columns <- matrix(unlist(projected, use.names = FALSE), ncol = length(masks))
    gram <- crossprod(columns)

    # In the orthonormal basis of normalized color masks, the Gram matrix
    # represents the orthogonal projection B -> B %*% tcrossprod(frame).
    # Each nonzero Schur complement is again a projection, with trace >= 1.
    # Undoing normalization only increases its diagonal, so a positive
    # complete pivot is at least 1 / ncol(gram). Stop halfway to that bound.
    tol <- 0.5 / ncol(gram)
    if (max(diag(gram)) <= tol) {
        return(component)
    }
    # A rank-deficient Gram matrix is expected. chol() supplies the attained
    # rank and its pivot indices even when it warns of rank deficiency.
    factor <- suppressWarnings(chol(gram, pivot = TRUE, tol = tol))
    m <- attr(factor, "rank")
    selected <- attr(factor, "pivot")[seq_len(m)]
    component$m <- m
    component$U <- lapply(projected[selected], function(U) {
        padded <- matrix(0, p, mu)
        padded[later, ] <- U
        padded
    })
    component$log_gram <- 2 * sum(log(diag(factor)[seq_len(m)]))
    component
}
