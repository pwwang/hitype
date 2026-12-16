# Implicit invariants audit tests. See docs/invariants.md.
# Counterexample invariants wrap the expectation that documents the
# violation in expect_failure(), so the suite stays green while the
# counterexample is present.

test_that("INV-1 hitype_score keeps markers aligned with their weights when a marker is absent from exprs", {
    exprs <- rbind(
        A = c(1, 1, 1, 1),
        B = c(5, 5, 0, 0)
    )
    colnames(exprs) <- paste0("c", 1:4)
    gs <- list(list(
        T1 = list(
            markers = c("A", "MISSING", "B"),
            weights = c(1, 2, 3)
        ),
        T2 = list(
            markers = c("A", "B"),
            weights = c(1, -1)
        )
    ))
    scores <- suppressWarnings(
        hitype_score(exprs, gs, use_sensitivity = FALSE, norm = "weight")
    )[[1]]
    b <- exprs["B", ]
    expected_T1 <- 3 * ((b - mean(b)) / sd(b)) / (1 + 2 + 3)
    expect_failure(
        expect_equal(
            as.numeric(scores["T1", ]),
            as.numeric(expected_T1),
            ignore_attr = TRUE
        )
    )
})

test_that("INV-2 zero-variance genes are scored as zero and never yield NA", {
    exprs <- rbind(
        A = c(1, 1, 1, 1),
        B = c(5, 10, 0, 2),
        C = c(2, 3, 4, 5)
    )
    colnames(exprs) <- paste0("c", 1:4)
    gs <- list(list(
        T1 = list(markers = c("A", "B"), weights = c(1, 2)),
        T2 = list(markers = c("A", "C"), weights = c(1, -1))
    ))
    scores <- hitype_score(
        exprs, gs,
        scaled = FALSE, norm = "weight", use_sensitivity = FALSE
    )[[1]]
    expect_false(anyNA(scores))
    z <- t(scale(t(exprs)))
    z[is.na(z)] <- 0
    expected_T1 <- colSums(z[c("A", "B"), , drop = FALSE] * c(1, 2)) / 3
    expected_T2 <- colSums(z[c("A", "C"), , drop = FALSE] * c(1, -1)) / 2
    expect_equal(as.numeric(scores["T1", ]), as.numeric(expected_T1))
    expect_equal(as.numeric(scores["T2", ]), as.numeric(expected_T2))
})

test_that("INV-3 hitype_assign_level matches cells by name, not position", {
    scores <- matrix(
        c(
            5, 2, 1,
            4, 6, 1,
            2, 3, 7
        ),
        nrow = 3,
        dimnames = list(c("T1", "T2", "T3"), paste0("c", 1:3))
    )
    clusters <- c(c1 = "a", c2 = "a", c3 = "b")
    r1 <- hitype_assign_level(clusters, scores, top = 2)
    r2 <- hitype_assign_level(
        clusters[c(3, 2, 1)],
        scores[, c(3, 2, 1), drop = FALSE],
        top = 2
    )
    key <- function(x) {
        x <- as.data.frame(x)
        x <- x[order(x$Cluster, x$CellType), , drop = FALSE]
        rownames(x) <- NULL
        x
    }
    expect_equal(key(r1), key(r2))
    c1 <- hitype_assign_level(clusters, scores, mode = "cell")
    c2 <- hitype_assign_level(
        clusters[c(3, 2, 1)],
        scores[, c(3, 2, 1), drop = FALSE],
        mode = "cell"
    )
    expect_equal(key(c1), key(c2))
})

test_that("INV-4 hitype_score_models folds center/scale and scores sparse like dense", {
    models <- list(
        method = "lr",
        level = 1L,
        features = c("G1", "G2", "G3"),
        center = c(G1 = 1, G2 = 2, G3 = 3),
        scale = c(G1 = 2, G2 = 4, G3 = 0.5),
        coefs = list(
            A = c("(Intercept)" = 0.5, G1 = 2, G2 = 1, G3 = -1),
            B = c("(Intercept)" = -0.25, G1 = -1, G2 = 3, G3 = 0.5)
        )
    )
    X <- matrix(
        c(
            1, 2, 3,
            4, 5, 6
        ),
        nrow = 3,
        dimnames = list(c("G1", "G2", "G3"), c("x", "y"))
    )
    res <- hitype_score_models(X, models)
    expected_A <- 0.5 +
        2 * (X["G1", ] - 1) / 2 +
        1 * (X["G2", ] - 2) / 4 +
        (-1) * (X["G3", ] - 3) / 0.5
    expected_B <- -0.25 +
        (-1) * (X["G1", ] - 1) / 2 +
        3 * (X["G2", ] - 2) / 4 +
        0.5 * (X["G3", ] - 3) / 0.5
    expect_equal(as.numeric(res$scores[, "A"]), as.numeric(expected_A))
    expect_equal(as.numeric(res$scores[, "B"]), as.numeric(expected_B))
    # a feature missing from exprs contributes exactly 0
    Xmissing <- X[c("G1", "G3"), , drop = FALSE]
    res_missing <- hitype_score_models(Xmissing, models)
    Xcenter <- X
    Xcenter["G2", ] <- 2
    expect_equal(
        res_missing$scores,
        hitype_score_models(Xcenter, models)$scores
    )
    # row order of exprs does not affect scores
    expect_equal(
        hitype_score_models(X[c(3, 1, 2), , drop = FALSE], models)$scores,
        res$scores
    )
    # sparse input accepted by the input check should score like dense
    dense_scores <- res$scores
    sparse_res <- tryCatch(
        hitype_score_models(Matrix::Matrix(X, sparse = TRUE), models)$scores,
        error = function(e) e
    )
    expect_failure(expect_equal(sparse_res, dense_scores))
})

test_that("INV-5 compile_weights output round-trips through gs_prepare", {
    gs <- list(
        T1 = list(markers = c("G1", "G2", "G3"), weights = c(1, 1, 1)),
        T2 = list(markers = c("G2", "G4"), weights = c(1, 1))
    )
    wdf <- data.frame(
        output_node = c("T1", "T1", "T1", "T2", "T2", "T2"),
        feature = c("G1", "G2", "G3", "G2", "G4", "G1"),
        value = c(2.5, -1.5, 0, -3.2, 4.7, 0.0001),
        stringsAsFactors = FALSE
    )
    decoded <- function(x) gs_prepare(x)$gene_sets[[1]]

    cw <- hitype:::compile_weights(
        wdf, gs, 1,
        format = "universal", drop_zero = TRUE
    )
    dec <- decoded(cw)
    expect_equal(dec$T1$markers, c("G1", "G2"))
    expect_equal(dec$T1$weights, c(2.5, -1.5))
    expect_equal(dec$T2$markers, c("G2", "G4"))
    expect_equal(dec$T2$weights, c(-3.2, 4.7))

    cw0 <- hitype:::compile_weights(
        wdf, gs, 1,
        format = "universal", drop_zero = FALSE
    )
    dec0 <- decoded(cw0)
    expect_equal(dec0$T1$markers, c("G1", "G2", "G3"))
    expect_equal(dec0$T1$weights, c(2.5, -1.5, 0))

    cwdb <- hitype:::compile_weights(
        wdf, gs, 1,
        format = "db", drop_zero = FALSE
    )
    decdb <- decoded(cwdb)
    expect_equal(decdb$T1$markers, c("G1", "G2", "G3"))
    expect_equal(decdb$T2$markers, c("G2", "G4"))
    expect_true(all(abs(decdb$T1$weights[1:2]) %in% 1:5))
    expect_true(decdb$T1$weights[1] > 0)
    expect_true(decdb$T1$weights[2] < 0)
    expect_equal(decdb$T1$weights[3], 0)
    expect_true(all(abs(decdb$T2$weights) %in% 1:5))
    expect_true(decdb$T2$weights[1] < 0)
    expect_true(decdb$T2$weights[2] > 0)
})

test_that("INV-6 train_weights bundle center/scale are cached before the test split", {
    set.seed(42)
    types <- paste0("T", 1:3)
    markers <- data.frame(
        cell_type = rep(types, each = 3),
        gene = paste0("G", 1:9),
        stringsAsFactors = FALSE
    )
    exprs <- matrix(
        rnorm(9 * 24, 0, 0.5),
        nrow = 9,
        dimnames = list(paste0("G", 1:9), paste0("c", 1:24))
    )
    for (i in 1:3) {
        cells <- ((i - 1) * 8 + 1):(i * 8)
        genes <- paste0("G", ((i - 1) * 3 + 1):(i * 3))
        exprs[genes, cells] <- exprs[genes, cells] + 2
    }
    clusters <- setNames(rep(types, each = 8), colnames(exprs))
    r_full <- suppressWarnings(train_weights(
        markers, exprs,
        clusters = clusters, method = "lr",
        data_split = c(1), return_models = TRUE,
        seed = 7, run_weights_on_test = FALSE
    ))
    r_split <- suppressWarnings(train_weights(
        markers, exprs,
        clusters = clusters, method = "lr",
        data_split = c(0.5, 0.3, 0.2), return_models = TRUE,
        seed = 7, run_weights_on_test = FALSE
    ))
    m1 <- r_full$models
    m2 <- r_split$models
    expect_identical(m1$features, m2$features)
    expect_identical(m1$center, m2$center)
    expect_identical(m1$scale, m2$scale)
    expect_identical(names(m1$center), m1$features)
    expect_identical(names(m1$scale), m1$features)
    expect_equal(m1$center, rowMeans(exprs))
    expect_equal(m1$scale, apply(exprs, 1, sd))
})

test_that("INV-7 train_weights test-set evaluation uses the held-out cells' true clusters", {
    markers <- data.frame(
        cell_type = c("T1", "T1", "T2", "T2"),
        gene = c("G1", "G2", "G3", "G4"),
        stringsAsFactors = FALSE
    )
    exprs <- matrix(
        seq_len(4 * 10) / 10,
        nrow = 4,
        dimnames = list(paste0("G", 1:4), paste0("c", 1:10))
    )
    clusters <- setNames(rep(c("T1", "T2"), each = 5), colnames(exprs))
    out <- capture.output(suppressWarnings(train_weights(
        markers, exprs,
        clusters = clusters, method = "uniform",
        data_split = c(0.5, 0.3, 0.2),
        run_weights_on_test = TRUE, seed = 5
    )))
    expect_failure(expect_false(any(grepl("\\bNA\\b", out))))
})

test_that("INV-8 find_markers matches clusters to cells by name", {
    genes <- paste0("g", 1:6)
    cells_a <- paste0("a", 1:6)
    cells_b <- paste0("b", 1:6)
    exprs <- matrix(
        0,
        nrow = 6, ncol = 12,
        dimnames = list(genes, c(cells_a, cells_b))
    )
    exprs["g1", cells_a] <- 5
    exprs["g2", cells_a] <- 4
    exprs["g3", cells_b] <- 5
    exprs["g4", cells_b] <- 4
    exprs["g5", ] <- 1
    exprs["g6", ] <- 0.2
    clusters <- setNames(
        c(rep("A", 6), rep("B", 6)),
        colnames(exprs)
    )
    m1 <- suppressWarnings(
        find_markers(exprs, clusters, method = "fc", top = 5)
    )
    m2 <- suppressWarnings(
        find_markers(
            exprs,
            clusters[rev(seq_along(clusters))],
            method = "fc", top = 5
        )
    )
    expect_equal(m1, m2)
    perm <- c(12, 1, 7, 2, 8, 3, 9, 4, 10, 5, 11, 6)
    m3 <- suppressWarnings(
        find_markers(
            exprs[, perm, drop = FALSE],
            clusters[perm],
            method = "fc", top = 5
        )
    )
    sorter <- function(x) {
        x <- as.data.frame(x)
        x <- x[order(x$cell_type, x$direction, x$gene), , drop = FALSE]
        rownames(x) <- NULL
        x
    }
    expect_equal(sorter(m3), sorter(m1))
    expect_setequal(m1$gene[m1$cell_type == "A"], c("g1", "g2"))
    expect_setequal(m1$gene[m1$cell_type == "B"], c("g3", "g4"))
})
