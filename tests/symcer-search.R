library(gipsCER)

# Example 3.11 in an inconvenient labelling. Both edges incident to vertex 3
# have the same color, so every valid witness must start at vertex 3.
triangle <- rbind(c(0, 9, 4), c(9, 0, 4), c(4, 4, 0))
check <- check_symcer(c(10, 20, 30), triangle)
stopifnot(isTRUE(check$is_symcer), check$vertex_order[1L] == 3L,
          identical(sort(check$vertex_order), 1:3))

# Example 3.12 is CER but violates (M2) within its only diagonal block.
example_3_12 <- rbind(c(0, 1, 3, 4, 3, 2), c(1, 0, 2, 3, 4, 3),
                      c(3, 2, 0, 1, 3, 4), c(4, 3, 1, 0, 2, 3),
                      c(3, 4, 3, 2, 0, 1), c(2, 3, 4, 3, 1, 0))
check <- check_symcer(rep(1, 6), example_3_12)
stopifnot(identical(check$is_symcer, FALSE), is.null(check$vertex_order))

# In the cyclic orbit coloring of <(123)(456)> the cross-block colors
# must be excluded from the ordered color pairs tested by (M2).
cyclic <- matrix(0, 6, 6)
cyclic[1:3, 1:3] <- 1 - diag(3)
cyclic[4:6, 4:6] <- 2 * (1 - diag(3))
cyclic[1:3, 4:6] <- outer(0:2, 0:2, function(i, j) 3 + (j - i) %% 3)
cyclic[4:6, 1:3] <- t(cyclic[1:3, 4:6])
stopifnot(check_symcer(rep(c(1, 2), each = 3), cyclic)$is_symcer)

cycle4 <- rbind(c(0, 1, 0, 1), c(1, 0, 1, 0), c(0, 1, 0, 1), c(1, 0, 1, 0))
empty <- enumerate_symcer_colorings(cycle4, diag(4), 2, 3, diag(4))
stopifnot(!check_symcer(1:4, cycle4)$is_symcer, nrow(empty) == 0L)

# Invalid inputs should also be reported for a graph with no admissible model.
asymmetric <- cycle4
asymmetric[1, 2] <- 0
stopifnot(inherits(try(check_symcer(1:4, asymmetric), silent = TRUE), "try-error"),
          inherits(try(enumerate_symcer_colorings(cycle4, diag(3), 2, 3, diag(4)),
                       silent = TRUE), "try-error"))

# On three labelled vertices the eight supports split into four shapes.
# The numbers of distinct symCER colorings per support are 5, 4, 3 and 11.
Z <- rbind(c(1, 2, -1), c(2, 0, 1))
n <- nrow(Z)
S <- crossprod(Z) / n
D <- rbind(c(4, 0.3, -1), c(0.3, 2, 0.6), c(-1, 0.6, 3))
all_models <- enumerate_symcer_models(S, n, 3, D)
stopifnot(nrow(enumerate_symcer_models(diag(1), n, 3, diag(1))) == 1L,
          nrow(enumerate_symcer_models(diag(2), n, 3, diag(2))) == 4L,
          nrow(all_models) == 37L, identical(names(empty), names(all_models)),
          all(all_models$status == "ok"))

# Make keys invariant under renaming of colors, preserving vertex identities
# and the distinction between absent edges and edges of every color.
key <- function(vertices, edges) {
    x <- edges[upper.tri(edges)]
    paste(c(match(vertices, unique(vertices)), match(x, unique(x[x > 0]), 0L)),
          collapse = ",")
}
keys <- mapply(key, all_models$vertex_colors, all_models$edge_colors)
stopifnot(!anyDuplicated(keys))
partitions3 <- list(c(1L, 1L, 1L), c(1L, 1L, 2L), c(1L, 2L, 1L),
                    c(1L, 2L, 2L), 1:3)
fixed_keys <- character()
for (mask in 0:7) {
    adjacency <- matrix(FALSE, 3, 3)
    adjacency[upper.tri(adjacency)] <- as.logical(intToBits(mask)[1:3])
    adjacency <- adjacency | t(adjacency)
    fixed <- enumerate_symcer_colorings(adjacency, S, n, 3, D)
    count <- c(5, 4, 3, 11)[sum(adjacency) / 2 + 1L]
    stopifnot(nrow(fixed) == count,
              all(vapply(fixed$edge_colors, function(e) all((e > 0) == adjacency),
                         logical(1))))
    # Check every vertex/edge partition directly, without the search filters.
    present <- which(upper.tri(adjacency) & adjacency)
    edge_partitions <- unique(lapply(partitions3, function(x) x[seq_along(present)]))
    expected <- character()
    for (vertices in partitions3) {
        for (labels in edge_partitions) {
            edges <- matrix(0L, 3L, 3L)
            edges[present] <- labels
            edges <- edges + t(edges)
            if (check_symcer(vertices, edges)$is_symcer) {
                expected <- c(expected, key(vertices, edges))
            }
        }
    }
    found <- unname(mapply(key, fixed$vertex_colors, fixed$edge_colors))
    stopifnot(identical(sort(found), sort(expected)))
    fixed_keys <- c(fixed_keys, found)
}
stopifnot(identical(sort(unname(keys)), sort(unname(fixed_keys))))

# Color 1 touches both later blocks. Its degrees in the earlier block
# are 2 and 1, and its degrees in the two later singleton blocks are 2 and 1.
vertices <- c(1L, 1L, 2L, 3L)
edges <- matrix(0L, 4L, 4L)
edges[1L, 3:4] <- edges[2L, 3L] <- 1L
edges[3L, 4L] <- 2L
edges <- edges + t(edges)
graph <- edges > 0L
fixed <- enumerate_symcer_colorings(graph, diag(4), n, 3, diag(4))
found <- unname(mapply(key, fixed$vertex_colors, fixed$edge_colors))
stopifnot(key(vertices, edges) %in% found)

# Compare with the fallback generator on the same small support.
fallback <- character()
gipsCER:::visit_symcer_colorings(graph, function(v, e, order) {
    fallback <<- c(fallback, key(v, e))
}, catalogue = NULL)
stopifnot(identical(found, fallback))

# With all five vertices the same color, the regular edge classes cover K5
# either as a whole or as two complementary 5-cycles (six labelled pairs).
catalogue <- gipsCER:::make_edge_catalogue(5L)
classes <- catalogue$classes(rep(1L, 5L), list(1:5))
sizes <- list()
gipsCER:::visit_edge_covers(1:10, classes, function(labels) {
    sizes[[length(sizes) + 1L]] <<- tabulate(labels)
})
stopifnot(length(sizes) == 7L, identical(sizes[[1L]], 10L),
          all(vapply(sizes[-1L], identical, logical(1), c(5L, 5L))))

# The fixed-graph budget counts present edges. On six vertices a K5 plus
# an isolate fits; one extra edge, or a search over all graphs, does not.
support <- matrix(FALSE, 6L, 6L)
support[1:5, 1:5] <- !diag(TRUE, 5L)
stopifnot(!is.null(gipsCER:::make_edge_catalogue(6L, support)))
support[5L, 6L] <- support[6L, 5L] <- TRUE
stopifnot(is.null(gipsCER:::make_edge_catalogue(6L, support)),
          is.null(gipsCER:::make_edge_catalogue(6L)))

# Rebuild each model from its reported colouring in the original coordinates.
# Nondiagonal D and S distinguish a permutation from its inverse.
for (i in seq_len(nrow(all_models))) {
    idx <- all_models$vertex_order[[i]]
    stopifnot(identical(sort(idx), 1:3))
    vertices <- all_models$vertex_colors[[i]][idx]
    model <- symcer_model(match(vertices, unique(vertices)),
                          all_models$edge_colors[[i]][idx, idx, drop = FALSE])
    score <- normalizer_ratio(model, S[idx, idx], n, 3, D[idx, idx], log = TRUE)
    stopifnot(isTRUE(all.equal(score, all_models$log_ratio[i], tolerance = 1e-10)),
              isTRUE(all.equal(exp(score), all_models$ratio[i], tolerance = 1e-10)))
}

# For two isolated vertices and delta=1, precisely the shared-variance model
# has an improper prior. Keep it alongside the model with separate variances.
isolated <- enumerate_symcer_colorings(matrix(0, 2, 2), diag(2), n, 1, diag(2))
tied <- vapply(isolated$vertex_colors, function(x) x[1L] == x[2L], logical(1))
stopifnot(sum(tied) == 1L, sum(!tied) == 1L,
          isolated$status[tied] == "improper_prior", isolated$status[!tied] == "ok",
          is.na(isolated$ratio[tied]), is.na(isolated$log_ratio[tied]),
          is.finite(isolated$log_ratio[!tied]))
