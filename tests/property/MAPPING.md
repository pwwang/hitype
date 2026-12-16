# Property-test mapping for hitype

- Repo: hitype
- Branch: property-tests
- Base: origin/master
- Run command: `cd /home/pwwang/github/.r-opt-run/hitype/prop && /home/pwwang/miniconda3/bin/Rscript --vanilla -e 'testthat::test_local("/home/pwwang/github/.r-opt-run/hitype/prop", filter="property", reporter="summary", stop_on_failure=FALSE)'`
- Test count: 6
- Pre-fix verification: each test was run in a detached worktree at its primary fix's parent commit (see tests/property/verification.json for the raw outcomes).
- Pre-fix outcomes: {'failed_pre_fix': 6}

## Per-test invariants

### `tests/testthat/test-property-gs_prepare.R::gs_prepare_marker_suffix_sign`

- Invariant: Marker tokens with trailing +, -, or * suffixes decode to signed weights (n+1, -n, 0) with the suffix stripped, and geneSymbolmore2 markers get negative weights.
- Primary fix: `e02dd8e8498f1a8e0af5b95b17b1df94dc339280` (Fix negaive genes not counted)
- Pre-fix commit: `120527e3421cc8f8f22f1416e221d04eef11ebdd`
- Pre-fix demonstration: confirmed: FAILED at pre-fix 120527e342
- Related commits: `e02dd8e8498f1a8e0af5b95b17b1df94dc339280`

### `tests/testthat/test-property-gs_prepare.R::gs_prepare_level_suffix_merging`

- Invariant: gs_prepare merges all rows per cell type at each level under the unsuffixed cell-type name (no '..level' suffix remains in gene set names).
- Primary fix: `f365e0e971f1e99d286ab788ad9b0131186e7b76` (Fix cell names with suffices)
- Pre-fix commit: `aa4406f7da8490b817d49f2a6016215baaf777a5`
- Pre-fix demonstration: confirmed: FAILED at pre-fix aa4406f7da
- Related commits: `f365e0e971f1e99d286ab788ad9b0131186e7b76`

### `tests/testthat/test-property-scoring_training.R::hitype_score_zero_variance_finite`

- Invariant: hitype_score returns finite, non-NA scores for all cell types and cells even when shared marker genes have zero variance across cells.
- Primary fix: `84f3ab5f6d4d7e6b9576bbcad9f2608ef85d1cfa` (fix: address zero variance issues in `train_weights()` and `hitype_score()` to prevent silent failures and ensure proper scoring)
- Pre-fix commit: `8efb986effd859e447c79b8b49b1e5ac5f2457f9`
- Pre-fix demonstration: confirmed: FAILED at pre-fix 8efb986eff
- Related commits: `84f3ab5f6d4d7e6b9576bbcad9f2608ef85d1cfa`

### `tests/testthat/test-property-scoring_training.R::train_weights_zero_variance_dropped`

- Invariant: prepare_data_for_training and train_weights drop zero-variance markers with a warning and produce finite weights for the remaining markers.
- Primary fix: `84f3ab5f6d4d7e6b9576bbcad9f2608ef85d1cfa` (fix: address zero variance issues in `train_weights()` and `hitype_score()` to prevent silent failures and ensure proper scoring)
- Pre-fix commit: `8efb986effd859e447c79b8b49b1e5ac5f2457f9`
- Pre-fix demonstration: confirmed: FAILED at pre-fix 8efb986eff
- Related commits: `84f3ab5f6d4d7e6b9576bbcad9f2608ef85d1cfa`

### `tests/testthat/test-property-scoring_training.R::train_weights_seurat_learned_weights`

- Invariant: train_weights on a Seurat object learns non-degenerate weights consistent with the cell-type labels (own markers positive) instead of collapsing to uniform midpoints.
- Primary fix: `7c1feaaee0e298f6b6ac8e6a54dfc375fa12a13c` (fix: correct cluster labeling in train_weights() with Seurat input so weights are actually learned)
- Pre-fix commit: `4aed89977140aab5efc8fda8e245fbd5d956e314`
- Pre-fix demonstration: confirmed: FAILED at pre-fix 4aed899771
- Related commits: `7c1feaaee0e298f6b6ac8e6a54dfc375fa12a13c`

### `tests/testthat/test-property-scoring_training.R::runhitype_layer_addressing`

- Invariant: RunHitype accepts a `layer` argument (not `slot`) and scores the layer passed to GetAssayData.
- Primary fix: `ef475a3a89423a684083699f50ed1be2a7a53dbd` (fix: update parameter name from 'slot' to 'layer' in RunHitype documentation and function)
- Pre-fix commit: `dd5c9ba598d59721e2374e07311f993e269d5685`
- Pre-fix demonstration: confirmed: FAILED at pre-fix dd5c9ba598
- Related commits: `ef475a3a89423a684083699f50ed1be2a7a53dbd`

## Per-commit mapping

| sha | date | module | subject | test / reason |
|---|---|---|---|---|
| 034c92e1f0 | 2026-09-16 | - | fix: update pbmc data loading method in tests to use SeuratData::LoadData | unmapped: tests only: switched pbmc3k loading in test-train_weights.R to SeuratData::LoadData (plus DESCRIPTION dependency). |
| 8851582a31 | 2026-09-08 | - | fix: fix checks | unmapped: build/check metadata only: .Rbuildignore, DESCRIPTION, README.Rmd and test-seurat_ext.R adjustments for R CMD check. |
| 84f3ab5f6d | 2026-09-08 | R/hitype_score.R | fix: address zero variance issues in `train_weights()` and `hitype_score()` to prevent silent failures and ensure proper scoring | tests/testthat/test-property-scoring_training.R::hitype_score_zero_variance_finite |
| 7c1feaaee0 | 2026-09-08 | R/train_weights.R | fix: correct cluster labeling in train_weights() with Seurat input so weights are actually learned | tests/testthat/test-property-scoring_training.R::train_weights_seurat_learned_weights |
| 0787e5e041 | 2026-09-08 | - | Fix CI: pak can't resolve GitHub-only Suggests packages in DESCRIPTION (#1) | unmapped: CI only: pak dependency resolution in GitHub Actions workflow, DESCRIPTION Remotes and _pkgdown.yml. |
| 03eb899989 | 2026-01-16 | - | fix: add requireNamespace checks for ifnb and keras in vignettes | unmapped: docs only: vignette articles requireNamespace guards. |
| 6a09a5bea8 | 2026-01-16 | - | fix: update actions/checkout version from v3 to v4 in CI workflow | unmapped: CI only: actions/checkout version bump in workflow. |
| f995c24d03 | 2026-01-16 | - | fix: add Seurat::UpdateSeuratObject call in vignette examples | unmapped: docs/CI only: vignette UpdateSeuratObject example calls and workflow. |
| ef475a3a89 | 2026-01-16 | R/seurat_ext.R | fix: update parameter name from 'slot' to 'layer' in RunHitype documentation and function | tests/testthat/test-property-scoring_training.R::runhitype_layer_addressing |
| dd5c9ba598 | 2026-01-16 | - | Fix RoxygenNote version in DESCRIPTION | unmapped: docs metadata only: RoxygenNote version in DESCRIPTION. |
| 4f03e0d0d0 | 2023-08-28 | - | Fix DESCRIPTION | unmapped: package metadata only: DESCRIPTION edits. |
| b032330e32 | 2023-08-28 | - | Fix DESCRIPTION | unmapped: package metadata only: DESCRIPTION edits. |
| 044ff3f325 | 2023-08-28 | - | Fix DESCRIPTION | unmapped: package metadata only: DESCRIPTION edits. |
| 97864cd580 | 2023-08-25 | - | Fix pkgdown in CI | unmapped: CI only: pkgdown workflow configuration. |
| 35a2a645e2 | 2023-08-25 | - | Fix pkgdown in CI | unmapped: CI only: pkgdown workflow configuration. |
| a8379d59bb | 2023-08-25 | - | Fix cache deps in CI | unmapped: CI only: workflow dependency cache configuration. |
| abe76dadea | 2023-08-21 | - | Try fixing CI | unmapped: CI only: GitHub Actions workflow adjustments. |
| e02dd8e849 | 2023-08-16 | R/gs_prepare.R | Fix negaive genes not counted | tests/testthat/test-property-gs_prepare.R::gs_prepare_marker_suffix_sign |
| f365e0e971 | 2023-08-16 | R/gs_prepare.R | Fix cell names with suffices | tests/testthat/test-property-gs_prepare.R::gs_prepare_level_suffix_merging |
| ae86127968 | 2023-08-16 | - | Fix DESCRIPTION for deps | unmapped: build metadata only: DESCRIPTION dependencies, README.Rmd and workflow. |
