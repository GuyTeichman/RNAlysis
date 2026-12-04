options(timeout = max(300, getOption("timeout")))

# --- BEGIN RNAlysis R library setup (keep identical in every *_install.R template) ---
# Under Rscript, R never offers to create the per-user library (R_LIBS_USER), so on a fresh installation it
# falls back to the system library, which is often read-only (e.g. "C:/Program Files/R/..."). When the default
# library is not writable, create the per-user library and install into it, as interactive R would offer to.
local({
    is_writable <- function(lib) {
        if (.Platform$OS.type == "windows") {
            # same probe install.packages uses: file.access() is unreliable on Windows
            probe <- file.path(lib, paste0("_test_dir_", Sys.getpid()))
            ok <- isTRUE(dir.create(probe, showWarnings = FALSE))
            if (ok) unlink(probe, recursive = TRUE)
            ok
        } else {
            file.access(lib, 2) == 0
        }
    }
    user_lib <- strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1]][1]
    user_lib <- if (is.na(user_lib) || identical(user_lib, "NULL")) "" else path.expand(user_lib)
    # "NULL" deliberately disables the user library; never create a relative path inside the working directory
    is_absolute <- grepl("^(/|[A-Za-z]:[/\\]|[/\\]{2})", user_lib)
    if (is_absolute && !is_writable(.libPaths()[1])) {
        if (!dir.exists(user_lib)) {
            dir.create(user_lib, recursive = TRUE, showWarnings = FALSE)
        }
        if (dir.exists(user_lib)) {
            .libPaths(c(user_lib, .libPaths()))
        }
    }
})
# Most Windows users have no compiler toolchain (Rtools), so a source release that is newer than the latest
# Windows binary build fails to compile. Install the (slightly older) binary instead. (macOS already prefers the
# binary in this situation, and Linux installs from source.)
if (Sys.info()[["sysname"]] == "Windows") {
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
