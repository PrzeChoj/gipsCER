#' Enumerate and score symmetric CER models
#'
#' `enumerate_symcer_colorings()` searches one graph. `enumerate_symcer_models()`
#' searches all simple undirected graphs on the labelled variables in `S`.
#'
#' @rdname enumerate_symcer
#' @param adjacency Symmetric logical or binary adjacency matrix with zero
#'   diagonal, in the same vertex order as `S` and `D`.
#' @inheritParams normalizer_ratio
#' @param delta Positive prior shape parameter.
#' @return A data frame with one row per model, or zero rows if none qualify.
#'   `vertex_colors` and `edge_colors` are list columns in the original vertex
#'   order. `vertex_order` gives a valid permutation for fitting.
#'   `ratio` and `log_ratio` give the score from [normalizer_ratio()] and its
#'   natural log. `status` is `"ok"` or `"improper_prior"`, with `NA` scores
#'   for an improper prior.
#' @details Color names and alternative elimination orders give the same model.
#'   Vertex identities are retained. Exhaustive search is intended for small
#'   graphs. Before filtering, a graph with \eqn{p} vertices and \eqn{m} edges
#'   has \eqn{B_p B_m} candidate colorings, where \eqn{B_j} is a Bell number.
#'   Across all graphs there are 13,155 candidates at four vertices and
#'   35,285,640 at five.
#' @seealso [check_symcer()], [fit_symcer()]
#' @examples
#' Z <- rbind(c(1, 2, 0), c(0, 1, -1))
#' S <- crossprod(Z) / nrow(Z)
#' path <- rbind(c(0, 1, 0), c(1, 0, 1), c(0, 1, 0))
#' fixed <- enumerate_symcer_colorings(path, S, nrow(Z), 3, diag(3))
#' nrow(fixed)  # 3
#'
#' all_models <- enumerate_symcer_models(S, nrow(Z), 3, diag(3))
#' nrow(all_models)  # 37
#' best <- which.max(all_models$log_ratio)
#' all_models$edge_colors[[best]]
#' @md
#' @export
enumerate_symcer_colorings <- function(adjacency, S, n, delta, D) {
    if (!is.matrix(adjacency) || nrow(adjacency) < 1L ||
        nrow(adjacency) != ncol(adjacency) ||
        !(is.logical(adjacency) || is.numeric(adjacency)) ||
        anyNA(adjacency) || any(!adjacency %in% c(0, 1)) ||
        any(diag(adjacency) != 0) || any(adjacency != t(adjacency))) {
        stop("adjacency must be a nonempty symmetric zero-one matrix with zero diagonal.",
             call. = FALSE)
    }
    p <- nrow(adjacency)
    inputs <- prepare_ratio_inputs(S, n, delta, D, p)
    collect_symcer_models(p, inputs, unname(adjacency != 0))
}

#' @rdname enumerate_symcer
#' @export
enumerate_symcer_models <- function(S, n, delta, D) {
    if (!is.matrix(S) || nrow(S) < 1L || nrow(S) != ncol(S)) {
        stop("S must be a nonempty square matrix.", call. = FALSE)
    }
    p <- nrow(S)
    inputs <- prepare_ratio_inputs(S, n, delta, D, p)
    collect_symcer_models(p, inputs)
}

collect_symcer_models <- function(p, inputs, fixed_graph = NULL) {
    rows <- list()
    collect <- function(vertex_colors, edge_colors, order) {
        ordered_colors <- vertex_colors[order]
        model <- symcer_model(match(ordered_colors, unique(ordered_colors)),
                              edge_colors[order, order, drop = FALSE])
        score <- score_prepared_model(model, inputs, vertex_order = order,
                                      allow_improper = TRUE)
        rows[[length(rows) + 1L]] <<- list(vertex_colors = vertex_colors,
            edge_colors = edge_colors, vertex_order = order, log_ratio = score)
    }
    catalogue <- make_edge_catalogue(p, fixed_graph)
    if (is.null(fixed_graph)) {
        visit_labelled_graphs(p, function(graph) {
            visit_symcer_colorings(graph, collect, catalogue)
        })
    } else {
        visit_symcer_colorings(fixed_graph, collect, catalogue)
    }

    scores <- vapply(rows, `[[`, numeric(1L), "log_ratio")
    status <- rep.int("ok", length(rows))
    status[is.na(scores)] <- "improper_prior"
    data.frame(vertex_colors = I(lapply(rows, `[[`, "vertex_colors")),
               edge_colors = I(lapply(rows, `[[`, "edge_colors")),
               vertex_order = I(lapply(rows, `[[`, "vertex_order")),
               ratio = exp(scores), log_ratio = scores, status = status,
               stringsAsFactors = FALSE)
}

# Add edges in strictly increasing order of their upper-triangle positions.
# Every labelled simple graph appears once, including the empty graph.
visit_labelled_graphs <- function(p, visit) {
    graph <- matrix(FALSE, p, p)
    pairs <- which(upper.tri(graph), arr.ind = TRUE)
    walk <- function(current, first) {
        visit(current)
        if (first > nrow(pairs)) return(invisible(NULL))
        for (k in seq.int(first, nrow(pairs))) {
            a <- pairs[k, 1L]
            b <- pairs[k, 2L]
            current[a, b] <- current[b, a] <- TRUE
            walk(current, k + 1L)
            current[a, b] <- current[b, a] <- FALSE
        }
        invisible(NULL)
    }
    walk(graph, 1L)
}

has_color_peo <- function(graph, blocks) {
    remaining <- seq_along(blocks)
    while (length(remaining)) {
        eligible <- simplicial_classes(graph, blocks, remaining)
        if (!length(eligible)) return(FALSE)
        remaining <- remaining[remaining != eligible[1L]]
    }
    TRUE
}

visit_symcer_colorings <- function(graph, collect, catalogue = NULL) {
    p <- nrow(graph)
    # A cpeo on singleton classes is an ordinary perfect elimination order.
    # If none exists, no coloring of this graph can be CER.
    if (!has_color_peo(graph, as.list(seq_len(p)))) return(invisible(NULL))
    edges <- which(upper.tri(graph) & graph, arr.ind = TRUE)
    reversed <- edges[, 2:1, drop = FALSE]
    if (!is.null(catalogue)) edge_indices <- catalogue$edge_index[edges]
    visit_vertex_partitions(p, function(vertex_colors) {
        blocks <- unname(split(seq_len(p), vertex_colors))
        if (!has_color_peo(graph, blocks)) return(invisible(NULL))
        check_coloring <- function(colors) {
            edge_colors <- matrix(0L, p, p)
            edge_colors[edges] <- colors
            edge_colors[reversed] <- colors
            order <- find_symcer_order(vertex_colors, edge_colors)
            if (!is.null(order)) collect(vertex_colors, edge_colors, order)
        }
        if (is.null(catalogue)) {
            visit_edge_partitions(edges, vertex_colors, check_coloring)
        } else {
            classes <- catalogue$classes(vertex_colors, blocks)
            visit_edge_covers(edge_indices, classes, check_coloring)
        }
    })
}

# Restricted-growth labels enumerate set partitions without color-name copies.
visit_vertex_partitions <- function(p, visit) {
    walk <- function(labels, used) {
        if (length(labels) == p) return(visit(labels))
        for (color in seq_len(used + 1L)) {
            walk(c(labels, color), max(used, color))
        }
        invisible(NULL)
    }
    walk(1L, 1L)
}

visit_edge_partitions <- function(edges, vertex_colors, visit) {
    # Under (M1), an internal color is confined to its own vertex class
    # (Lemma 8.1), and an external color has a common earlier endpoint class
    # (Lemma 8.7). Negative and positive class IDs distinguish these two cases.
    possible <- lapply(seq_len(nrow(edges)), function(k) {
        ends <- vertex_colors[edges[k, ]]
        if (ends[1L] == ends[2L]) -ends[1L] else ends
    })
    walk <- function(labels, anchors) {
        k <- length(labels) + 1L
        if (k > length(possible)) return(visit(labels))
        for (color in seq_along(anchors)) {
            shared <- intersect(anchors[[color]], possible[[k]])
            if (length(shared)) {
                next_anchors <- anchors
                next_anchors[[color]] <- shared
                walk(c(labels, color), next_anchors)
            }
        }
        # A new color is always admissible at this step.
        walk(c(labels, length(anchors) + 1L), c(anchors, possible[k]))
        invisible(NULL)
    }
    walk(integer(), list())
}
