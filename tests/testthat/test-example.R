test_that("example data load in the package format", {
  for (k in c("barcode", "oligo")) {
    S <- mb_example_data(k)
    expect_true(all(c("cid", "allele", "bc") %in% names(S$d)))
    expect_equal(S$meta$level, k)
    expect_equal(data.table::uniqueN(S$d$cid), 2000L)
    expect_setequal(unique(S$d$allele), c("ref", "alt"))
    K <- S$meta$nrep
    expect_true(all(c(paste0("dna_", seq_len(K)), paste0("rna_", seq_len(K))) %in% names(S$d)))
    expect_true(nzchar(S$meta$source))
  }
})

test_that("example data fall in the expected branches of the guide", {
  fb <- mb_features(mb_example_data("barcode")); fo <- mb_features(mb_example_data("oligo"))
  expect_equal(fb$level, "barcode"); expect_gt(fb$median_bc, 1)
  expect_equal(fo$level, "oligo"); expect_gte(fo$nrep, 3)
  rb <- mb_recommend(mb_example_data("barcode")); ro <- mb_recommend(mb_example_data("oligo"))
  expect_true(nrow(rb$methods) >= 1); expect_true(nrow(ro$methods) >= 1)
  expect_true("mpralm" %in% ro$methods$method)
})
