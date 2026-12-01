# Catalogue all nonempty subsets of the possible edges once per search. A
# fixed graph only needs its present edges. Beyond 10 edges (1023 subsets)
# keep the streaming partition search instead of allocating an exponential table.
make_edge_catalogue <- function(p, fixed_graph = NULL) {
    max_edges <- 10L
    if (is.null(fixed_graph)) {
        if (choose(p, 2L) > max_edges) return(NULL)
        support <- upper.tri(matrix(FALSE, p, p))
    } else {
        support <- fixed_graph & upper.tri(fixed_graph)
    }
    pairs <- which(support, arr.ind = TRUE)
    m <- nrow(pairs)
    if (m == 0L || m > max_edges) return(NULL)

    edge_index <- matrix(0L, p, p)
    edge_index[pairs] <- seq_len(m)
    bits <- bitwShiftL(1L, seq_len(m) - 1L)
    masks <- seq_len(2^m - 1L)
    contains <- outer(masks, bits, bitwAnd) != 0L
    incidence <- matrix(0L, m, p)
    incidence[cbind(seq_len(m), pairs[, 1L])] <- 1L
    incidence[cbind(seq_len(m), pairs[, 2L])] <- 1L
    degree <- contains %*% incidence

    # Across graphs on the same vertices, a partition uses the same classes.
    # In a fixed-graph search each vertex partition is visited just once.
    cache <- if (is.null(fixed_graph)) new.env(parent = emptyenv())
    classes <- function(vertex_colors, blocks) {
        if (!is.null(cache)) {
            key <- paste(vertex_colors, collapse = ",")
            if (!is.null(cache[[key]])) return(cache[[key]])
        }
        regular <- lapply(blocks, function(vertices) {
            reference <- degree[, vertices[1L]]
            rowSums(degree[, vertices[-1L], drop = FALSE] != reference) == 0L
        })
        left <- vertex_colors[pairs[, 1L]]
        right <- vertex_colors[pairs[, 2L]]
        admissible <- rep(FALSE, length(masks))
        for (k in seq_along(blocks)) {
            # Lemma 8.1 and (M1) on loops: an internal color is regular
            # across all vertices of its own block, including isolated ones.
            internal <- sum(bits[left == k & right == k])
            admissible <- admissible | (bitwAnd(masks, internal) == masks & regular[[k]])

            # Lemma 8.7: every external edge meets the same earlier block k.
            # At loops of each later block (M1) counts neighbors in k. Their
            # number is constant within that later block and may vary across
            # blocks. No degree constraint is imposed on the earlier block.
            external <- sum(bits[xor(left == k, right == k)])
            if (external != 0L) {
                outside_regular <- Reduce(`&`, regular[-k])
                admissible <- admissible |
                    (bitwAnd(masks, external) == masks & outside_regular)
            }
        }
        by_edge <- lapply(seq_len(m), function(e) masks[admissible & contains[, e]])
        if (!is.null(cache)) cache[[key]] <- by_edge
        by_edge
    }
    list(edge_index = edge_index, classes = classes)
}

# Each exact cover has a unique class containing the first uncovered edge.
# Choosing it next assigns the usual restricted-growth color labels.
visit_edge_covers <- function(edge_indices, classes, visit) {
    if (!length(edge_indices)) return(visit(integer()))
    bits <- bitwShiftL(1L, edge_indices - 1L)
    by_edge <- classes[edge_indices]
    covers <- list()
    walk <- function(remaining, labels, color) {
        if (remaining == 0L) {
            covers[[length(covers) + 1L]] <<- labels
            return(invisible(NULL))
        }
        first <- match(TRUE, bitwAnd(remaining, bits) != 0L)
        candidates <- by_edge[[first]]
        for (chosen in candidates[bitwAnd(remaining, candidates) == candidates]) {
            labels[bitwAnd(chosen, bits) != 0L] <- color
            walk(bitwXor(remaining, chosen), labels, color + 1L)
        }
        invisible(NULL)
    }
    walk(sum(bits), integer(length(bits)), 1L)

    # Retain the streaming generator's lexicographic row order and, for a
    # given seed, its order of calls to the randomized normalizer algorithm.
    if (length(covers) > 1L) {
        edge_labels <- asplit(do.call(cbind, covers), 1L)
        covers <- covers[do.call(order, edge_labels)]
    }
    for (labels in covers) visit(labels)
    invisible(NULL)
}
