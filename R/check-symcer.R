#' Check whether a colored graph is symmetric CER
#'
#' Find a color perfect elimination order satisfying the path-count conditions
#' (M1) and (M2) of Definition 3.7 in Chojecki et al. (2026).
#'
#' @param vertex_colors Positive integer vertex-color labels in any order.
#' @param edge_colors Symmetric matrix of nonnegative integer edge-color labels.
#'   The diagonal is zero. Off the diagonal, zero means no edge and each
#'   positive label denotes one edge color. Vertex colors are labelled separately.
#' @return A list with logical `is_symcer` and `vertex_order`, one valid permutation
#'   of vertex indices or `NULL` if none exists. Invalid input raises an error.
#' @details Before calling [symcer_model()], apply the permutation to both axes
#'   of the edge matrix and renumber vertex colors in order of appearance.
#'   Use the same permutation for the data and prior scale matrices.
#' @seealso [enumerate_symcer_colorings()]
#' @examples
#' # The two leaves of the path share a color, and the middle vertex comes first.
#' v <- c(20, 7, 7)
#' E <- rbind(c(0, 1, 1), c(1, 0, 0), c(1, 0, 0))
#' checked <- check_symcer(v, E)
#' checked$is_symcer
#' o <- checked$vertex_order
#' model <- symcer_model(match(v[o], unique(v[o])), E[o, o, drop = FALSE])
#' @md
#' @export
check_symcer <- function(vertex_colors, edge_colors) {
    p <- length(vertex_colors)
    if (!is.numeric(vertex_colors) || !is.null(dim(vertex_colors)) || p == 0L ||
        any(!is.finite(vertex_colors)) || any(vertex_colors < 1) ||
        any(vertex_colors != trunc(vertex_colors))) {
        stop("vertex_colors must be a nonempty vector of positive integer labels.",
             call. = FALSE)
    }
    validate_edge_colors(edge_colors, p)
    vertex_order <- find_symcer_order(vertex_colors, edge_colors)
    list(is_symcer = !is.null(vertex_order), vertex_order = vertex_order)
}

validate_edge_colors <- function(edge_colors, p) {
    if (!is.matrix(edge_colors) || !is.numeric(edge_colors) ||
        !identical(dim(edge_colors), c(p, p)) || any(!is.finite(edge_colors)) ||
        any(edge_colors < 0) || any(edge_colors != trunc(edge_colors)) ||
        any(diag(edge_colors) != 0) || any(edge_colors != t(edge_colors))) {
        stop("edge_colors must be a symmetric p by p matrix of nonnegative integers with zero diagonal.",
             call. = FALSE)
    }

    invisible(NULL)
}

# In the current induced graph, every neighbor pair of every vertex of an
# eligible block must be adjacent. Include neighbors in the block itself.
simplicial_classes <- function(adjacency, blocks, remaining) {
    vertices <- unlist(blocks[remaining], use.names = FALSE)
    eligible <- vapply(remaining, function(k) {
        for (v in blocks[[k]]) {
            neighbors <- vertices[adjacency[v, vertices]]
            if (length(neighbors) > 1L) {
                neighborhood <- adjacency[neighbors, neighbors, drop = FALSE]
                if (!all(neighborhood[upper.tri(neighborhood)])) return(FALSE)
            }
        }
        TRUE
    }, logical(1))
    remaining[eligible]
}

find_symcer_order <- function(vertex_colors, edge_colors) {
    vertex <- match(vertex_colors, unique(vertex_colors))
    blocks <- unname(split(seq_along(vertex), vertex))
    r <- length(blocks)
    adjacency <- edge_colors > 0
    # Loops have their vertex colors; edge colors start after the loop colors.
    relation <- matrix(0L, length(vertex), length(vertex))
    edge_labels <- unique(edge_colors[adjacency])
    relation[adjacency] <- r + match(edge_colors[adjacency], edge_labels)
    diag(relation) <- vertex
    q <- r + length(edge_labels)

    edges <- which(lower.tri(relation, diag = TRUE) & relation > 0, arr.ind = TRUE)
    edge_class <- relation[edges]
    sizes <- tabulate(edge_class, nbins = q)
    repeated <- sizes[edge_class] > 1L
    edges <- edges[repeated, , drop = FALSE]
    edge_class <- edge_class[repeated]
    u <- edges[, 1L]
    v <- edges[, 2L]

    within <- outer(vertex, vertex, "==")
    # Definition 3.7 (M2) restricts both path colors to the union F of all
    # diagonal block colors. Zero is always a nonedge, including in this test.
    in_F <- c(FALSE, seq_len(q) %in% relation[within])
    same_class_pairs <- which(within & upper.tri(within), arr.ind = TRUE)

    regular_step <- function(k, live, prefix) {
        # The earlier endpoint of each of these edges is in the current
        # class, so its admissible intermediate vertices are exactly prefix.
        here <- which((vertex[u] == k | vertex[v] == k) & live[u] & live[v])
        if (length(here)) {
            groups <- split(here, edge_class[here])
            for (g in groups) {
                # (M1) with a loop color forces all equally colored edges to
                # have the same earlier endpoint color (Lemma 8.7). A color
                # split over two elimination steps therefore fails immediately.
                if (length(g) != sizes[edge_class[g[1L]]]) return(FALSE)
                reference <- NULL
                for (e in g) {
                    a <- relation[u[e], prefix]
                    b <- relation[v[e], prefix]
                    ok <- a != 0L & b != 0L
                    # Sorted unordered color pairs encode all symmetric
                    # 2-path counts. A (k,k) term doubles on both sides of M1.
                    key <- pmin(a[ok], b[ok]) + as.double(q) * pmax(a[ok], b[ok])
                    signature <- sort.int(unname(key))
                    if (is.null(reference)) {
                        reference <- signature
                    } else if (!identical(signature, reference)) {
                        return(FALSE)
                    }
                }
            }
        }

        for (e in which(vertex[same_class_pairs[, 1L]] == k)) {
            a <- relation[same_class_pairs[e, 1L], prefix]
            b <- relation[same_class_pairs[e, 2L], prefix]
            ok <- in_F[1L + a] & in_F[1L + b] & a != b
            if (any(ok)) {
                forward <- a[ok] + as.double(q) * b[ok]
                backward <- b[ok] + as.double(q) * a[ok]
                if (!identical(sort.int(forward), sort.int(backward))) return(FALSE)
            }
        }
        TRUE
    }

    visit <- function(remaining, prefix_order) {
        if (!length(remaining)) return(unlist(blocks[prefix_order], use.names = FALSE))
        live <- vertex %in% remaining
        for (k in simplicial_classes(adjacency, blocks, remaining)) {
            if (regular_step(k, live, !live | vertex == k)) {
                witness <- visit(remaining[remaining != k], c(prefix_order, k))
                if (!is.null(witness)) return(witness)
            }
        }
        NULL
    }
    visit(seq_len(r), integer())
}
