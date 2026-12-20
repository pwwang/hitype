test_that("hitype_score_zero_variance_finite", {
    set.seed(20261216)
    n_cases <- 20
    for (case in seq_len(n_cases)) {
        n_types <- sample(2:4, 1)
        shared <- prop_genes(sample(1:3, 1), prefix = "C")
        n_cells <- sample(5:12, 1)
        cells <- prop_cells(n_cells)
        gid <- 0L
        gs_level <- list()
        all_genes <- shared
        for (ct in sprintf("CT%02d", seq_len(n_types))) {
            k <- sample(2:4, 1)
            own <- sprintf("G%03d", (gid + 1):(gid + k))
            gid <- gid + k
            all_genes <- c(all_genes, own)
            gs_level[[ct]] <- list(
                markers = c(shared, own),
                weights = c(rep(-1, length(shared)), rep(1, k))
            )
        }
        exprs <- prop_expr_matrix(all_genes, cells)
        exprs[shared, ] <- stats::runif(1, 0, 10)
        scores <- suppressWarnings(
            hitype_score(exprs, list(gs_level), scaled = FALSE)
        )
        expect_equal(length(scores), 1)
        score_mat <- as.matrix(scores[[1]])
        expect_equal(dim(score_mat), c(n_types, n_cells))
        expect_true(all(is.finite(score_mat)))
        expect_equal(rownames(score_mat), names(gs_level))
        expect_equal(colnames(score_mat), cells)
    }
})

test_that("train_weights_zero_variance_dropped", {
    set.seed(20261216)
    n_cases <- 10
    for (case in seq_len(n_cases)) {
        cells <- prop_cells(12)
        clusters <- stats::setNames(rep(c("CT1", "CT2"), each = 6), cells)
        const_gene <- sprintf("ZC%02d", case)
        genes <- c("G1", "G2", "G3", "G4", "H1", "H2", const_gene)
        exprs <- prop_expr_matrix(genes, cells, 0, 1)
        exprs["G1", clusters == "CT1"] <- exprs["G1", clusters == "CT1"] + 10
        exprs["G2", clusters == "CT1"] <- exprs["G2", clusters == "CT1"] + 10
        exprs["G3", clusters == "CT2"] <- exprs["G3", clusters == "CT2"] + 10
        exprs["G4", clusters == "CT2"] <- exprs["G4", clusters == "CT2"] + 10
        exprs[const_gene, ] <- 3
        db <- data.frame(
            cellName = c("CT1", "CT2"),
            geneSymbolmore1 = c(
                paste(c("G1", "G2", const_gene), collapse = ","),
                paste(c("G3", "G4", const_gene), collapse = ",")
            ),
            geneSymbolmore2 = c("H1", "H2"),
            stringsAsFactors = FALSE
        )
        data <- NULL
        expect_warning(
            data <- hitype:::prepare_data_for_training(
                db, exprs, clusters = clusters
            ),
            "no variance"
        )
        expect_false(const_gene %in% colnames(data$z))
        expect_false(anyNA(data$z))
        expect_true(all(vapply(
            data$gs,
            function(x) !const_gene %in% x$markers,
            logical(1)
        )))
        w <- NULL
        expect_warning(
            w <- train_weights(
                db,
                exprs,
                clusters = clusters,
                method = "correlation",
                data_split = c(1)
            ),
            "no variance"
        )
        expect_true(is.data.frame(w))
        expect_gt(nrow(w), 0)
        expect_false(const_gene %in% w$gene)
        expect_true(all(is.finite(w$weight)))
        expect_setequal(unique(w$cell_type), c("CT1", "CT2"))
    }
})

test_that("train_weights_seurat_learned_weights", {
    skip_if_not_installed("Seurat")
    set.seed(20261216)
    n_cases <- 10
    for (case in seq_len(n_cases)) {
        cells <- prop_cells(16)
        genes <- c("G1", "G2", "G3", "G4", "G5", "G6")
        counts <- prop_expr_matrix(genes, cells, 1, 2)
        counts[c("G1", "G2", "G3"), 1:8] <-
            counts[c("G1", "G2", "G3"), 1:8] + 30
        counts[c("G4", "G5", "G6"), 9:16] <-
            counts[c("G4", "G5", "G6"), 9:16] + 30
        obj <- prop_make_seurat(counts)
        types <- factor(rep(c("CT1", "CT2"), each = 8), levels = c("CT1", "CT2"))
        names(types) <- cells
        Seurat::Idents(obj) <- types
        db <- data.frame(
            cellName = c("CT1", "CT2"),
            geneSymbolmore1 = c("G1,G2,G3", "G4,G5,G6"),
            geneSymbolmore2 = c("G4,G5,G6", "G1,G2,G3"),
            stringsAsFactors = FALSE
        )
        w <- suppressWarnings(train_weights(
            db,
            obj,
            method = "correlation",
            data_split = c(1),
            format = "universal"
        ))
        expect_true(is.data.frame(w))
        expect_setequal(unique(w$cell_type), c("CT1", "CT2"))
        own <- list(CT1 = c("G1", "G2", "G3"), CT2 = c("G4", "G5", "G6"))
        for (ct in names(own)) {
            sub <- w[w$cell_type == ct & w$gene %in% own[[ct]], , drop = FALSE]
            expect_equal(nrow(sub), length(own[[ct]]))
            expect_true(all(sub$direction == "positive"))
            expect_true(all(is.finite(sub$weight) & sub$weight > 0))
        }
        expect_gt(length(unique(w$weight)), 1)
    }
})

test_that("runhitype_layer_addressing", {
    skip_if_not_installed("Seurat")
    expect_true("layer" %in% names(formals(RunHitype.Seurat)))
    expect_false("slot" %in% names(formals(RunHitype.Seurat)))
    set.seed(20261216)
    n_cases <- 10
    for (case in seq_len(n_cases)) {
        cells <- prop_cells(10)
        genes <- c("G1", "G2", "G3", "G4", "G5", "G6")
        counts <- prop_expr_matrix(genes, cells, 1, 100)
        counts[c("G1", "G2"), 1:5] <- counts[c("G1", "G2"), 1:5] * 20
        counts[c("G3", "G4"), 6:10] <- counts[c("G3", "G4"), 6:10] * 20
        obj <- prop_make_seurat(counts)
        db <- data.frame(
            cellName = c("CT1", "CT2"),
            geneSymbolmore1 = c("G1,G2,G5", "G3,G4,G6"),
            geneSymbolmore2 = c("G6", "G5"),
            stringsAsFactors = FALSE
        )
        gs <- suppressWarnings(gs_prepare(db))
        counts_layer <- Seurat::GetAssayData(obj, layer = "counts")
        scores <- suppressWarnings(hitype_score(
            counts_layer, gs, scaled = FALSE, norm = "sqrt",
            use_sensitivity = TRUE
        ))
        clusters <- Seurat::Cells(obj)
        names(clusters) <- clusters
        assign_res <- hitype_assign(
            clusters, scores, gs = gs, fallback = "Unknown",
            threshold = NULL
        )
        lw <- function(l) 1 / (10 ^ (l - 1))
        sm <- summary(assign_res, level_weights = lw, make_unique = FALSE)
        expected <- as.character(sm$CellType[match(clusters, sm$Cluster)])
        res <- suppressWarnings(RunHitype(obj, gs, layer = "counts"))
        expect_equal(as.character(res$hitype), expected)
        res_default <- suppressWarnings(RunHitype(obj, gs))
        expect_length(res_default$hitype, length(cells))
    }
})
