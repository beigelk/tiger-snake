###############################################################################
# File:     msigdbr_cache.R
# Purpose:  Download msigdbr's MSigDB gene sets once, into the pipeline's
#           cache folder, when a module env is set up
#
# Description:
#   msigdbr >= 26 keeps no gene sets in the package: on first use it
#   downloads them from Zenodo into tools::R_user_dir("msigdbr", "cache"),
#   which is <R_USER_CACHE_DIR>/R/msigdbr. get_msigdb_pathways() (fgsea.R)
#   points R_USER_CACHE_DIR at analysis.fgsea.msigdbr_cache (default
#   resources/msigdbr in the pipeline folder). fetch_msigdbr_cache() fills
#   that folder from env_r.post.R, so jobs on compute nodes without internet
#   need no download. It does nothing outside the pipeline folder (image
#   builds) or with an msigdbr that has no download step.
#
# Usage:    source("workflow/lib/R/msigdbr_cache.R"); fetch_msigdbr_cache()
###############################################################################

#' Download the MSigDB gene sets into the pipeline's msigdbr cache
#'
#' @param cache_dir Folder (default resources/msigdbr, or the
#'   TIGER_MSIGDBR_CACHE environment variable).
#' @return TRUE when the gene sets are in the cache, FALSE when skipped.
fetch_msigdbr_cache <- function(cache_dir = Sys.getenv("TIGER_MSIGDBR_CACHE", "resources/msigdbr")) {
  if (!file.exists(file.path("config", "config.schema.yaml"))) {
    message("Not in the pipeline folder: the MSigDB gene sets are downloaded on first use instead")
    return(invisible(FALSE))
  }
  if (!requireNamespace("msigdbr", quietly = TRUE) || utils::packageVersion("msigdbr") < "26.0.0") {
    message("msigdbr < 26 has no gene-set download; nothing to cache")
    return(invisible(FALSE))
  }
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  Sys.setenv(R_USER_CACHE_DIR = normalizePath(cache_dir))
  message("Downloading the MSigDB gene sets into ", tools::R_user_dir("msigdbr", "cache"))
  ok <- tryCatch({
    h <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
    nrow(h) > 0
  }, error = function(e) {
    message("Could not download the MSigDB gene sets: ", conditionMessage(e),
            "\nThe fgsea jobs will try again (they need internet then), or use GMT files in analysis.fgsea.collections.")
    FALSE
  })
  if (ok) message("MSigDB gene sets cached")
  invisible(ok)
}
