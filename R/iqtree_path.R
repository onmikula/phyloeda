#' Locate the IQ-TREE 3 executable
#'
#' By default uses the binary bundled with the package. A different
#' installation can be used via the `path` argument, the option
#' `phyloeda.iqtree`, or the environment variable `IQTREE_BIN`.
#'
#' @param path Optional path to a user-supplied IQ-TREE executable.
#' @return Path to the executable.
#' @export
iqtree_path <- function(path = getOption("phyloeda.iqtree", Sys.getenv("IQTREE_BIN"))) {
  # user-supplied installation
  if (!is.null(path) && nzchar(path)) {
    path <- Sys.which(path)        # also accepts a bare name on PATH, e.g. "iqtree3"
    if (!nzchar(path)) stop("IQ-TREE executable not found: ", path)
    return(unname(path))
  }

  # bundled binary
  os   <- Sys.info()[["sysname"]]
  arch <- tolower(Sys.info()[["machine"]])

  file <- switch(os,
    Windows = "iqtree3.exe",
    Darwin  = "iqtree3",
    Linux   = if (arch %in% c("aarch64", "arm64")) "iqtree3_arm" else "iqtree3_intel",
    stop("No bundled IQ-TREE binary for ", os,
         "; set options(phyloeda.iqtree = '/path/to/iqtree3')")
  )

  path <- system.file("bin", file, package = "phyloeda", mustWork = TRUE)
  if (os != "Windows" && file.access(path, 1) != 0) Sys.chmod(path, "755")
  path
}

