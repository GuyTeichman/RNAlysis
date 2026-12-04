options(timeout = max(300, getOption("timeout")))

# --- BEGIN RNAlysis R library setup (keep identical in every *_install.R template) ---
# Under Rscript, R never offers to create the per-user library (R_LIBS_USER), so on a fresh installation it
# falls back to the system library, which is often read-only (e.g. "C:/Program Files/R/..."). When the default
# library is not writable, create the per-user library and install into it, as interactive R would offer to.
local({
    user_lib <- strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1]][1]
    if (!is.na(user_lib) && nzchar(user_lib) && file.access(.libPaths()[1], 2) != 0) {
        user_lib <- path.expand(user_lib)
        if (!dir.exists(user_lib)) {
            dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
        }
        if (dir.exists(user_lib)) {
            .libPaths(c(user_lib, .libPaths()))
        }
    }
})
# Without a compiler toolchain (Rtools on Windows, Xcode command line tools on macOS), a source release that is
# newer than the latest Windows/macOS binary build fails to compile. Install the (slightly older) binary instead.
if (Sys.info()[["sysname"]] %in% c("Windows", "Darwin") && !all(nzchar(Sys.which(c("make", "gcc"))))) {
    options(install.packages.compile.from.source = "never")
}
# --- END RNAlysis R library setup ---

if (("DESeq2" %in% rownames(installed.packages()) == FALSE) || (!require("DESeq2", quietly = TRUE))) {
    options(repos = c(CRAN="https://cloud.r-project.org/"))
    install.packages("png")
    pgks <- list("XML", "vctrs", "RCurl")
    for (pkg in pgks) {
        tryCatch(
            tryCatch(
            {install.packages(pkg)
            require(pkg)},
            warning = function(e) {
            install.packages(pkg, type = "binary")},
            error = function(e) {
            install.packages(pkg, type = "binary")}),
        error = function(e) {}
        )
}
    if (!require("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager")
        }
    BiocManager::install("DelayedArray",update=TRUE, ask=FALSE, force=TRUE)
    BiocManager::install("RSQLite",update=TRUE, ask=FALSE, force=TRUE)
    BiocManager::install("DESeq2",update=TRUE, ask=FALSE, force=TRUE)
    if (!requireNamespace("DESeq2", quietly = TRUE)) {
        stop("Failed to install DESeq2. The package is still unavailable.")
    }
}
