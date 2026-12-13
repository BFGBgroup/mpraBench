# 自动安装的依赖检查（不联网）
test_that("every method of the guide has its packages listed", {
  g <- data.table::fread(system.file("extdata", "guide_table.tsv", package = "mpraBench"))
  w <- unique(vapply(g$method, mpraBench:::.mb_wrapper, ""))
  base_only <- c("fisher", "lm_logratio", "lm_empirical")
  expect_true(all(setdiff(w, base_only) %in% names(mpraBench:::.mb_tool_pkgs)))
})
test_that("the dependency walk finds missing packages and passes installed ones", {
  expect_length(mpraBench:::.mb_missing(c("stats", "data.table")), 0)
  expect_equal(mpraBench:::.mb_missing("noSuchPackage123"), "noSuchPackage123")
  d <- mpraBench:::.mb_parse_deps(c("R (>= 4.1), limma (>= 3.60.0),\n mpra", NA))
  expect_equal(d$pkg, c("R", "limma", "mpra")); expect_equal(d$ver, c("4.1", "3.60.0", NA))
})
test_that("Bioconductor releases match the R version", {
  expect_equal(mpraBench:::.mb_bioc_versions("4.4"), c("3.20", "3.19"))
  expect_equal(mpraBench:::.mb_bioc_versions("4.7")[1], "3.26")
})
test_that("the Bioconductor release in use is read from BiocGenerics", {
  lb <- file.path(tempdir(), "fakelib"); dir.create(file.path(lb, "BiocGenerics", "Meta"), recursive = TRUE)
  expect_true(is.na(mpraBench:::.mb_bioc_used(lb)))
  d <- c(Package = "BiocGenerics", Version = "0.50.0", Built = "4.4.0")
  write.dcf(as.list(d), file.path(lb, "BiocGenerics", "DESCRIPTION"))
  saveRDS(list(DESCRIPTION = d, Built = list(R = getRversion())), file.path(lb, "BiocGenerics", "Meta", "package.rds"))
  expect_equal(mpraBench:::.mb_bioc_used(lb), "3.19")
})
test_that("an installation problem stops the run with its own message", {
  expect_error(mpraBench:::.mb_stop("no mirror"), "no mirror", class = "mb_install_error")
})
test_that("QuASAR and atMPRA are shipped, and mpraBench imports no method package", {
  for (f in mpraBench:::.mb_local) expect_true(nzchar(system.file("pkgs", f, package = "mpraBench")))
  imp <- mpraBench:::.mb_parse_deps(utils::packageDescription("mpraBench")$Imports)$pkg
  expect_setequal(imp, c("data.table", "graphics", "grDevices", "stats", "tools", "utils"))
})
test_that("the guide reports why an installation failed", {
  op <- options(mpraBench.lib = file.path(tempdir(), "nolib")); on.exit(options(op))
  testthat::local_mocked_bindings(.mb_need = function(pkgs) mpraBench:::.mb_stop("no mirror for ", pkgs[1]), .package = "mpraBench")
  S <- mb_toy_data(n_var = 60, n_bc = 30, K = 3, seed = 1)
  expect_error(suppressWarnings(mb_guide(S, method = "lmm", out_dir = file.path(tempdir(), "gfail"))), "no mirror for lmerTest")
})
test_that("packages that load are accepted, whatever R they were built under", {
  expect_true(mpraBench:::.mb_loads(c("stats", "data.table"), .libPaths()))
  expect_false(mpraBench:::.mb_loads("noSuchPackage123", .libPaths()))
})
