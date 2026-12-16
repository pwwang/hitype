test_that("gs_prepare_marker_suffix_sign", {
    set.seed(20261216)
    n_cases <- 20
    for (case in seq_len(n_cases)) {
        n_ct <- sample(2:4, 1)
        ct_names <- sprintf("CT%02d", seq_len(n_ct))
        m1 <- list()
        m2 <- list()
        expected <- list()
        gid <- 0L
        for (ct in ct_names) {
            k <- sample(2:5, 1)
            genes <- sprintf("G%03d", (gid + 1):(gid + k))
            gid <- gid + k
            sufs <- vapply(seq_len(k), function(i) prop_rand_suffix(), "")
            m1[[ct]] <- paste0(genes, sufs)
            neg_k <- sample(1:3, 1)
            neg_genes <- sprintf("G%03d", (gid + 1):(gid + neg_k))
            gid <- gid + neg_k
            m2[[ct]] <- paste(neg_genes, collapse = ",")
            w <- vapply(sufs, prop_token_weight, numeric(1))
            expected[[ct]] <- c(
                stats::setNames(w, genes),
                stats::setNames(rep(-1, neg_k), neg_genes)
            )
        }
        db <- data.frame(
            cellName = ct_names,
            geneSymbolmore1 = vapply(m1, paste, "", collapse = ","),
            geneSymbolmore2 = unlist(m2),
            stringsAsFactors = FALSE
        )
        gs <- suppressWarnings(gs_prepare(db))
        expect_equal(length(gs$gene_sets), 1)
        expect_setequal(names(gs$gene_sets[[1]]), ct_names)
        for (ct in ct_names) {
            got <- gs$gene_sets[[1]][[ct]]
            expect_false(any(grepl("[+*\\-]$", got$markers)))
            expect_setequal(got$markers, names(expected[[ct]]))
            expect_equal(length(got$markers), length(unique(got$markers)))
            got_w <- stats::setNames(got$weights, got$markers)
            expect_equal(
                got_w[names(expected[[ct]])],
                expected[[ct]],
                tolerance = 1e-12,
                ignore_attr = TRUE
            )
        }
    }
})

test_that("gs_prepare_level_suffix_merging", {
    set.seed(20261216)
    n_cases <- 15
    for (case in seq_len(n_cases)) {
        n_levels <- sample(1:2, 1)
        rows <- list()
        expected_markers <- list()
        pid <- 0L
        nid <- 0L
        for (lev in seq_len(n_levels)) {
            n_types <- sample(2:4, 1)
            types <- sprintf("L%dCT%02d", lev, seq_len(n_types))
            for (ct in types) {
                n_rows <- sample(1:3, 1)
                ct_genes <- character()
                for (r in seq_len(n_rows)) {
                    k <- sample(1:3, 1)
                    pos <- sprintf("P%03d", (pid + 1):(pid + k))
                    pid <- pid + k
                    neg_k <- sample(1:2, 1)
                    neg <- sprintf("N%03d", (nid + 1):(nid + neg_k))
                    nid <- nid + neg_k
                    ct_genes <- c(ct_genes, pos, neg)
                    rows[[length(rows) + 1]] <- data.frame(
                        cellName = ct,
                        level = lev,
                        nextLevels = "",
                        geneSymbolmore1 = paste(pos, collapse = ","),
                        geneSymbolmore2 = paste(neg, collapse = ","),
                        stringsAsFactors = FALSE
                    )
                }
                expected_markers[[as.character(lev)]][[ct]] <- ct_genes
            }
        }
        db <- do.call(rbind, rows)
        gs <- suppressWarnings(gs_prepare(db))
        expect_equal(length(gs$gene_sets), n_levels)
        for (lev in seq_len(n_levels)) {
            gs_names <- names(gs$gene_sets[[lev]])
            expect_false(any(grepl("\\.\\.", gs_names)))
            expected_lev <- expected_markers[[as.character(lev)]]
            expect_setequal(gs_names, names(expected_lev))
            for (ct in names(expected_lev)) {
                expect_setequal(
                    gs$gene_sets[[lev]][[ct]]$markers,
                    expected_lev[[ct]]
                )
            }
        }
    }
})
