# Deterministic generators and helpers for property tests.
# Pure function definitions only; tests set the seed before generating cases.

prop_genes <- function(n, prefix = "G") {
    sprintf("%s%03d", prefix, seq_len(n))
}

prop_cells <- function(n) {
    sprintf("c%03d", seq_len(n))
}

prop_expr_matrix <- function(genes, cells, low = 0, high = 10) {
    matrix(
        stats::runif(length(genes) * length(cells), low, high),
        nrow = length(genes),
        dimnames = list(genes, cells)
    )
}

prop_make_seurat <- function(counts) {
    obj <- suppressWarnings(Seurat::CreateSeuratObject(
        counts = counts, min.cells = 0, min.features = 0
    ))
    suppressWarnings(Seurat::NormalizeData(obj, verbose = FALSE))
}

prop_rand_suffix <- function() {
    sample(c("", "+", "++", "+++", "-", "--", "*"), 1)
}

prop_token_weight <- function(suffix) {
    if (suffix == "") {
        1
    } else if (startsWith(suffix, "+")) {
        nchar(suffix) + 1
    } else if (startsWith(suffix, "-")) {
        -nchar(suffix)
    } else {
        0
    }
}
