# Installation of the method packages. mpraBench itself only imports data.table, so it installs with one command from
# any source. The packages of the methods (CRAN, Bioconductor and two GitHub-only packages shipped in inst/pkgs) are
# installed by mpraBench the first time a method needs them, into a library of its own, so that packages already
# installed by the user are never changed.

.mb_tool_pkgs <- list(mpralm = c("mpra", "limma", "statmod"), mpralm_dnapool = c("mpra", "limma", "statmod"),
  MPRAnalyze_full = c("MPRAnalyze", "BiocParallel"), MPRAnalyze_fullb = c("MPRAnalyze", "BiocParallel"), MPRAnalyze_scale = c("MPRAnalyze", "BiocParallel"),
  atMPRA = "atMPRA", atMPRAall = "atMPRA", MPRAmodel = "DESeq2", lmm = "lmerTest", limma_unw = c("limma", "statmod"))
.mb_guide_pkgs <- c("mpra", "limma", "statmod", "lmerTest", "MPRAnalyze", "BiocParallel", "DESeq2", "atMPRA")
.mb_local <- c(QuASAR = "QuASAR_0.1.tar.gz", atMPRA = "atMPRA_1.7_nodata.tar.gz")   # shipped in inst/pkgs, in installation order

# Bioconductor releases for each R version, newest first. Fixed here because the lookup in other installers can pick a
# release without Windows or macOS binaries for the running R.
.mb_bioc_versions <- function(rv = paste(R.version$major, sub("\\..*", "", R.version$minor), sep = ".")) {
  m <- list("4.3" = c("3.18", "3.17"), "4.4" = c("3.20", "3.19"), "4.5" = c("3.22", "3.21"), "4.6" = c("3.24", "3.23"))
  if (rv %in% names(m)) m[[rv]] else { k <- (as.integer(sub(".*\\.", "", rv)) - 6L) * 2L + 24L; paste0("3.", c(k, k - 1L, k - 2L)) }
}

.mb_state <- new.env(parent = emptyenv()); .mb_state$ok <- character(); .mb_state$loads <- list()
.mb_stop <- function(...) stop(structure(class = c("mb_install_error", "error", "condition"), list(message = paste0(...), call = NULL)))

# Bioconductor release already in use, read from BiocGenerics (0.52 belongs to 3.20); NA if there is none
.mb_bioc_used <- function(libs = .libPaths()) {
  f <- suppressWarnings(tryCatch(as.character(utils::packageVersion("BiocGenerics", lib.loc = libs)), error = function(e) NA_character_))
  if (is.na(f)) return(NA_character_)
  paste0("3.", 18L + (as.integer(strsplit(f, "[.-]")[[1]][2]) - 48L) %/% 2L)
}

.mb_lib <- function() {
  d <- getOption("mpraBench.lib", file.path(tools::R_user_dir("mpraBench", "data"), paste0("library-", R.version$major, ".", sub("\\..*", "", R.version$minor))))
  normalizePath(d, winslash = "/", mustWork = FALSE)
}

.mb_parse_deps <- function(s) {   # "a (>= 1.0), b" -> data.frame(pkg, ver)
  s <- trimws(unlist(strsplit(paste(stats::na.omit(s), collapse = ","), ",")))
  s <- s[nzchar(s)]
  data.frame(pkg = trimws(sub("\\(.*", "", s)), ver = ifelse(grepl(">=", s), gsub("[^0-9.-]", "", sub(".*>=", "", s)), NA_character_))
}

# Can these packages be loaded? Tried in a separate R process, so nothing is loaded into this session.
.mb_loads <- function(pkgs, libs) {
  key <- paste(c(sort(pkgs), libs), collapse = "|"); if (!is.null(.mb_state$loads[[key]])) return(.mb_state$loads[[key]])
  f <- tempfile(fileext = ".R"); on.exit(unlink(f), add = TRUE)
  writeLines(c(sprintf(".libPaths(%s)", paste(deparse(libs), collapse = "")), sprintf("ok <- vapply(%s, requireNamespace, NA, quietly = TRUE)", paste(deparse(pkgs), collapse = "")),
               "cat(if (all(ok)) 'MB_LOADS_OK')"), f)
  o <- suppressWarnings(tryCatch(system2(file.path(R.home("bin"), "Rscript"), c("--no-init-file", shQuote(f)), stdout = TRUE, stderr = FALSE), error = function(e) ""))
  .mb_state$loads[[key]] <- any(grepl("MB_LOADS_OK", o, fixed = TRUE)); .mb_state$loads[[key]]
}

# Walks the dependencies of pkgs over the installed packages (first library wins, as in library()) without loading
# anything, and returns the packages that are missing or too old. Packages built under another R version are kept if they load.
.mb_missing <- function(pkgs, libs = .libPaths()) {
  ip <- utils::installed.packages(libs, noCache = TRUE, fields = c("Depends", "Imports", "LinkingTo", "biocViews"))
  # Bioconductor packages of a release that does not belong to this R version are not used (mpraBench installs its own set)
  u <- .mb_bioc_used(libs); if (!is.na(u) && !u %in% .mb_bioc_versions()) ip <- ip[is.na(ip[, "biocViews"]), , drop = FALSE]
  ip <- ip[!duplicated(ip[, "Package"]), , drop = FALSE]; rownames(ip) <- ip[, "Package"]
  rv <- paste(R.version$major, sub("\\..*", "", R.version$minor), sep = ".")
  todo <- data.frame(pkg = pkgs, ver = NA_character_); seen <- character(); bad <- character(); other <- character()
  while (nrow(todo)) {
    p <- todo$pkg[1]; v <- todo$ver[1]; todo <- todo[-1, , drop = FALSE]
    if (p == "R") next
    if (!p %in% rownames(ip)) { bad <- union(bad, p); next }
    if (!is.na(v) && utils::compareVersion(ip[p, "Version"], v) < 0) bad <- union(bad, p)
    if (p %in% seen) next
    seen <- c(seen, p)
    if (ip[p, "Priority"] %in% "base") next
    if (!startsWith(ip[p, "Built"], paste0(rv, "."))) other <- union(other, p)
    todo <- rbind(todo, .mb_parse_deps(ip[p, c("Depends", "Imports", "LinkingTo")]))
  }
  if (length(other) && !length(bad) && !.mb_loads(other, libs)) bad <- other
  bad
}

.mb_repos <- function() {
  cr <- getOption("repos"); cr <- unname(cr[names(cr) == "CRAN" & grepl("^(https?|file)://", cr)])
  list(cran = unique(c(cr, "https://cloud.r-project.org", "https://mirrors.tuna.tsinghua.edu.cn/CRAN", "https://mirrors.ustc.edu.cn/CRAN")),
       bioc = unique(c(getOption("BioC_mirror"), "https://bioconductor.org", "https://mirrors.westlake.edu.cn/bioconductor", "https://bioconductor.posit.co")))
}

# The first mirror that answers with a usable index, for CRAN and for Bioconductor
.mb_pick_repos <- function(skip = character()) {
  r <- getOption("mpraBench.repos", .mb_repos()); typ <- if (.Platform$pkgType == "source") "source" else "binary"
  op <- options(timeout = 30); on.exit(options(op), add = TRUE)   # a blocked mirror must not hold up the next one
  has <- function(url, pkg) {
    if (url %in% skip) return(FALSE)
    a <- tryCatch(suppressWarnings(utils::available.packages(utils::contrib.url(url, typ), filters = list(), ignore_repos_cache = TRUE)), error = function(e) NULL)
    !is.null(a) && pkg %in% a[, "Package"]
  }
  cran <- Find(function(u) has(u, "lmerTest"), r$cran)
  bioc <- NULL
  vs <- .mb_bioc_versions(); u <- .mb_bioc_used(); if (u %in% vs) vs <- union(u, vs)   # stay with the release the user already has
  for (v in vs) { for (m in r$bioc) if (!m %in% skip && has(paste0(m, "/packages/", v, "/bioc"), "MPRAnalyze")) { bioc <- c(m, v); break }; if (length(bioc)) break }
  if (is.null(cran)) .mb_stop("No CRAN mirror could be reached; check the network connection or set options(repos = ) to a mirror that works for you")
  if (is.null(bioc)) .mb_stop("No Bioconductor mirror could be reached; check the network connection or set options(BioC_mirror = ) to a mirror that works for you")
  list(cran = cran, bioc = bioc, repos = c(CRAN = cran, stats::setNames(paste0(bioc[1], "/packages/", bioc[2], c("/bioc", "/data/annotation")), c("BioCsoft", "BioCann"))))
}

# Bioconductor packages of one release belong together. When the user has a release that fits this R version, only the
# missing packages are added from the same release. Otherwise the whole set the methods need goes into mpraBench's library, so that packages of different releases are never mixed.
.mb_with_bioc <- function(ext, need, repos, lib, release) {
  if (identical(.mb_bioc_used(), release)) return(ext)   # same release: only what is missing
  typ <- if (.Platform$pkgType == "source") "source" else "both"
  av <- function(r) { a <- lapply(if (typ == "both") c("binary", "source") else "source", function(ty) utils::available.packages(utils::contrib.url(r, ty)))
                      a <- do.call(rbind, a); a[!duplicated(a[, "Package"]), , drop = FALSE] }
  all <- suppressWarnings(av(repos)); bio <- suppressWarnings(av(repos[names(repos) != "CRAN"]))[, "Package"]
  clos <- union(need, unlist(tools::package_dependencies(need, db = all, which = c("Depends", "Imports", "LinkingTo"), recursive = TRUE)))
  if (!any(ext %in% bio)) return(ext)
  union(ext, setdiff(intersect(clos, bio), rownames(utils::installed.packages(lib, noCache = TRUE))))
}

.mb_need <- function(pkgs) {
  if (all(pkgs %in% .mb_state$ok)) return(invisible(TRUE))
  lib <- .mb_lib(); if (dir.exists(lib)) .libPaths(c(lib, .libPaths()))
  miss <- .mb_missing(pkgs)
  if (length(miss)) {
    message("mpraBench: installing the packages needed by ", paste(pkgs, collapse = ", "), " (first use only, a few minutes)\n  library: ", lib)
    dir.create(lib, recursive = TRUE, showWarnings = FALSE); .libPaths(c(lib, .libPaths()))
    op <- options(timeout = max(1200, getOption("timeout")), install.packages.compile.from.source = "never"); on.exit(options(op), add = TRUE)
    loc <- names(.mb_local); skip <- character()
    for (attempt in 1:4) {
      use_at <- "atMPRA" %in% pkgs
      need <- union(setdiff(pkgs, loc), if (use_at) c("coin", "MatchIt", "edgeR", "DESeq2", "mpra"))   # what comes from CRAN / Bioconductor
      ext <- setdiff(.mb_missing(need), loc)
      if (length(ext)) {
        R <- .mb_pick_repos(skip); message("  from ", R$cran, " and ", R$bioc[1], " (Bioconductor ", R$bioc[2], ")")
        ext <- .mb_with_bioc(ext, need, R$repos, lib, R$bioc[2])
        for (k in 1:6) {   # each round installs what the dependency walk still reports
          suppressWarnings(utils::install.packages(ext, lib = lib, repos = R$repos, quiet = TRUE))
          left <- setdiff(.mb_missing(need), loc)
          if (!length(left) || setequal(left, ext)) break
          ext <- left
        }
        if (length(left)) { message("  not installed yet: ", paste(left, collapse = ", "), "; trying another mirror"); skip <- c(skip, if (attempt %% 2) R$bioc[1] else R$cran); next }
      }
      if (use_at) for (p in loc) if (p %in% .mb_missing(p))
        utils::install.packages(system.file("pkgs", .mb_local[[p]], package = "mpraBench", mustWork = TRUE), lib = lib, repos = NULL, type = "source", quiet = TRUE)
      if (!length(.mb_missing(pkgs))) break
    }
    miss <- .mb_missing(pkgs)
    if (length(miss)) .mb_stop("mpraBench could not install: ", paste(miss, collapse = ", "), ". Check the network connection and run mb_setup() again")
    message("mpraBench: packages installed")
  }
  if (dir.exists(lib)) {   # Bioconductor packages loaded earlier in this session from another library, in an older version
    ip <- utils::installed.packages(lib, noCache = TRUE, fields = "biocViews"); ip <- ip[!is.na(ip[, "biocViews"]), , drop = FALSE]
    old <- intersect(loadedNamespaces(), ip[, "Package"])
    old <- old[vapply(old, function(p) utils::compareVersion(as.character(getNamespaceVersion(p)), ip[ip[, "Package"] == p, "Version"][1]) < 0, NA)]
    if (length(old)) .mb_stop("This R session already uses older versions of ", paste(old, collapse = ", "), ". Restart R, load mpraBench first and run the same command again")
  }
  .mb_state$ok <- union(.mb_state$ok, pkgs)
  invisible(TRUE)
}

#' Install the method packages in advance
#'
#' mpraBench installs the packages of a method the first time the method runs, so this call is optional. It is useful
#' before working offline. Packages that are already installed and recent enough are used as they are. Missing ones are
#' installed into a library of mpraBench's own (shown in the message, or set with `options(mpraBench.lib = )`), so the
#' user's library is not changed. CRAN and Bioconductor mirrors are tried in turn. QuASAR and atMPRA, which are only on
#' GitHub, are shipped with mpraBench.
#' @param methods method names from [mb_methods()]; the default covers every method the guide uses.
#' @return `TRUE` (invisibly).
#' @export
mb_setup <- function(methods = NULL) {
  bad <- setdiff(methods, names(.mb_tool_pkgs)); if (length(bad)) message("no automatic installation for: ", paste(bad, collapse = ", "))
  .mb_need(if (is.null(methods)) .mb_guide_pkgs else unique(unlist(.mb_tool_pkgs[methods])))
}

#' @rdname mb_setup
#' @param lib ignored, kept for scripts written for versions 0.3.1 and 0.3.2.
#' @export
mb_install_atmpra <- function(lib = NULL) .mb_need("atMPRA")
