# Match colorings up to relabelling within each partition. Zero denotes a nonedge.
coloring_key <- function(vertices, edges) {
    x <- edges[upper.tri(edges)]
    paste(c(match(vertices, unique(vertices)), match(x, unique(x[x > 0]), 0L)),
          collapse = ",")
}

three_vertex_search_input <- function() {
    Z <- rbind(c(1, 2, -1), c(2, 0, 1))
    list(S = crossprod(Z) / nrow(Z), n = nrow(Z),
         D = rbind(c(4, 0.3, -1), c(0.3, 2, 0.6), c(-1, 0.6, 3)))
}

test_that("a witness for the relabelled example 3.11 starts at vertex 3", {
    triangle <- rbind(c(0, 9, 4), c(9, 0, 4), c(4, 4, 0))
    check <- check_symcer(c(10, 20, 30), triangle)

    expect_true(check$is_symcer)
    expect_equal(check$vertex_order[1L], 3L)
    expect_identical(sort(check$vertex_order), 1:3)
})

test_that("example 3.12 violates (M2) within its only diagonal block", {
    edges <- rbind(c(0, 1, 3, 4, 3, 2), c(1, 0, 2, 3, 4, 3),
                   c(3, 2, 0, 1, 3, 4), c(4, 3, 1, 0, 2, 3),
                   c(3, 4, 3, 2, 0, 1), c(2, 3, 4, 3, 1, 0))
    check <- check_symcer(rep(1, 6), edges)

    expect_identical(check$is_symcer, FALSE)
    expect_null(check$vertex_order)
})

test_that("(M2) excludes cross-block colors in the cyclic orbit coloring", {
    cyclic <- matrix(0, 6, 6)
    cyclic[1:3, 1:3] <- 1 - diag(3)
    cyclic[4:6, 4:6] <- 2 * (1 - diag(3))
    cyclic[1:3, 4:6] <- outer(0:2, 0:2, function(i, j) 3 + (j - i) %% 3)
    cyclic[4:6, 1:3] <- t(cyclic[1:3, 4:6])

    expect_true(check_symcer(rep(c(1, 2), each = 3), cyclic)$is_symcer)
})

test_that("a chordless four-cycle has no models and still validates its inputs", {
    cycle4 <- rbind(c(0, 1, 0, 1), c(1, 0, 1, 0), c(0, 1, 0, 1), c(1, 0, 1, 0))
    empty <- enumerate_symcer_colorings(cycle4, diag(4), 2, 3, diag(4))
    input <- three_vertex_search_input()
    all_models <- enumerate_symcer_models(input$S, input$n, 3, input$D)

    expect_false(check_symcer(1:4, cycle4)$is_symcer)
    expect_equal(nrow(empty), 0L)
    expect_identical(names(empty), names(all_models))

    asymmetric <- cycle4
    asymmetric[1, 2] <- 0
    expect_error(check_symcer(1:4, asymmetric), "edge_colors must be a symmetric")
    expect_error(enumerate_symcer_colorings(cycle4, diag(3), 2, 3, diag(4)),
                 "S must be a finite numeric 4 by 4 matrix")
})

test_that("exhaustive search agrees with all vertex and edge partitions", {
    input <- three_vertex_search_input()
    all_models <- enumerate_symcer_models(input$S, input$n, 3, input$D)
    expect_equal(nrow(enumerate_symcer_models(diag(1), input$n, 3, diag(1))), 1L)
    expect_equal(nrow(enumerate_symcer_models(diag(2), input$n, 3, diag(2))), 4L)
    expect_equal(nrow(all_models), 37L)
    expect_true(all(all_models$status == "ok"))

    keys <- mapply(coloring_key, all_models$vertex_colors, all_models$edge_colors)
    expect_identical(anyDuplicated(keys), 0L)
    partitions3 <- list(c(1L, 1L, 1L), c(1L, 1L, 2L), c(1L, 2L, 1L),
                        c(1L, 2L, 2L), 1:3)
    fixed_keys <- character()

    # The eight labelled supports have four shapes, indexed by edge count.
    for (mask in 0:7) {
        adjacency <- matrix(FALSE, 3, 3)
        adjacency[upper.tri(adjacency)] <- as.logical(intToBits(mask)[1:3])
        adjacency <- adjacency | t(adjacency)
        fixed <- enumerate_symcer_colorings(adjacency, input$S, input$n, 3, input$D)
        count <- c(5, 4, 3, 11)[sum(adjacency) / 2 + 1L]
        expect_equal(nrow(fixed), count)
        expect_true(all(vapply(fixed$edge_colors, function(e) all((e > 0) == adjacency),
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
                    expected <- c(expected, coloring_key(vertices, edges))
                }
            }
        }
        found <- unname(mapply(coloring_key, fixed$vertex_colors, fixed$edge_colors))
        expect_identical(sort(found), sort(expected))
        fixed_keys <- c(fixed_keys, found)
    }
    expect_identical(sort(unname(keys)), sort(unname(fixed_keys)))
})

test_that("the catalogue and fallback both find a color spanning two later blocks", {
    # Color 1 has degrees 2 and 1 in the first block and reaches both singletons.
    vertices <- c(1L, 1L, 2L, 3L)
    edges <- matrix(0L, 4L, 4L)
    edges[1L, 3:4] <- edges[2L, 3L] <- 1L
    edges[3L, 4L] <- 2L
    edges <- edges + t(edges)
    graph <- edges > 0L

    fixed <- enumerate_symcer_colorings(graph, diag(4), 2, 3, diag(4))
    found <- unname(mapply(coloring_key, fixed$vertex_colors, fixed$edge_colors))
    expect_true(coloring_key(vertices, edges) %in% found)

    fallback <- character()
    visit_symcer_colorings(graph, function(v, e, order) {
        fallback <<- c(fallback, coloring_key(v, e))
    }, catalogue = NULL)
    expect_identical(found, fallback)
})

test_that("the regular edge classes cover K5 in seven ways", {
    catalogue <- make_edge_catalogue(5L)
    classes <- catalogue$classes(rep(1L, 5L), list(1:5))
    sizes <- list()
    visit_edge_covers(1:10, classes, function(labels) {
        sizes[[length(sizes) + 1L]] <<- tabulate(labels)
    })

    expect_length(sizes, 7L)
    expect_identical(sizes[[1L]], 10L)
    expect_true(all(vapply(sizes[-1L], identical, logical(1), c(5L, 5L))))
})

test_that("the fixed-graph catalogue budget counts present edges", {
    support <- matrix(FALSE, 6L, 6L)
    support[1:5, 1:5] <- !diag(TRUE, 5L)
    expect_false(is.null(make_edge_catalogue(6L, support)))

    support[5L, 6L] <- support[6L, 5L] <- TRUE
    expect_null(make_edge_catalogue(6L, support))
    expect_null(make_edge_catalogue(6L))
})

test_that("models rebuilt in the reported order reproduce both scores", {
    # Nondiagonal D and S distinguish a permutation from its inverse.
    input <- three_vertex_search_input()
    all_models <- enumerate_symcer_models(input$S, input$n, 3, input$D)

    for (i in seq_len(nrow(all_models))) {
        idx <- all_models$vertex_order[[i]]
        expect_identical(sort(idx), 1:3)
        vertices <- all_models$vertex_colors[[i]][idx]
        model <- symcer_model(match(vertices, unique(vertices)),
                              all_models$edge_colors[[i]][idx, idx, drop = FALSE])
        score <- normalizer_ratio(model, input$S[idx, idx], input$n, 3,
                                  input$D[idx, idx], log = TRUE)
        expect_equal(score, all_models$log_ratio[i], tolerance = 1e-10)
        expect_equal(exp(score), all_models$ratio[i], tolerance = 1e-10)
    }
})

test_that("two isolated vertices retain the model with an improper prior", {
    isolated <- enumerate_symcer_colorings(matrix(0, 2, 2), diag(2), 2, 1, diag(2))
    tied <- vapply(isolated$vertex_colors, function(x) x[1L] == x[2L], logical(1))

    expect_equal(sum(tied), 1L)
    expect_equal(sum(!tied), 1L)
    expect_equal(isolated$status[tied], "improper_prior")
    expect_equal(isolated$status[!tied], "ok")
    expect_true(is.na(isolated$ratio[tied]))
    expect_true(is.na(isolated$log_ratio[tied]))
    expect_true(is.finite(isolated$log_ratio[!tied]))
})
