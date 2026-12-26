## =====================================================
## 00_packages.R
## Check, install (if missing) and load all packages
## Run this before anything else.
## =====================================================

# The code uses the native pipe |>, which needs R >= 4.1
if (getRversion() < "4.1.0") {
  stop("This code requires R version 4.1.0 or later. You have ",
       getRversion(), ".")
}

# Packages needed to reproduce all results
required_pkgs <- c("survey", "quadprog", "osqp", "Matrix",
                   "lpSolve", "bench")

# Install any package that is not yet available
install_if_missing <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace,
                          logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    message("Installing missing packages: ",
            paste(missing, collapse = ", "))
    install.packages(missing,
                     repos = "https://cloud.r-project.org",
                     dependencies = NA)
  }
  invisible(missing)
}

install_if_missing(required_pkgs)

# Load the required packages; stop with a clear message if any fails
for (pkg in required_pkgs) {
  ok <- suppressPackageStartupMessages(
    require(pkg, character.only = TRUE, quietly = TRUE)
  )
  if (!ok) stop("Package '", pkg, "' could not be loaded.")
}

# Record package versions for reproducibility
message("R ", getRversion(), "; ",
        paste(sprintf("%s %s", required_pkgs,
                      sapply(required_pkgs, function(p)
                        as.character(packageVersion(p)))),
              collapse = ", "))
