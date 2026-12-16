# Property tests for hitype

These tests encode general invariants restored by historical bug fixes in
`hitype` (marker suffix decoding, level-suffix merging, zero-variance marker
handling in scoring/training, Seurat cluster labels in weight training, and
the `RunHitype` `layer` argument). Each test is deterministic and offline.

Shared base-R generators live in `tests/testthat/helper-property.R`; every
test calls `set.seed(20261216)` and asserts its invariant over 10-20 random
cases built with `sample()`, `runif()` and `sprintf()`.

Run from the package root:

```
Rscript --vanilla -e 'testthat::test_local(".", filter = "property", reporter = "summary", stop_on_failure = FALSE)'
```

The mapping from fix commits to tests is in `tests/property/mapping.json`.
