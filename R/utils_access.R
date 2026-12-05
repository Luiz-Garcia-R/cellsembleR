# ============================================================================ #
#               ### Internal helpers for rna_project access ###                #
# ============================================================================ #

# ============================================================================
# Generic project object accessor
# ============================================================================
#' @keywords internal

.cs_get_from_container <- function(container,
                                   name = NULL) {

  if (is.null(container)) {
    stop("Container not found.")
  }

  if (!is.list(container)) {
    stop("Container must be a list.")
  }

  if (!is.null(name)) {

    if (is.null(names(container)) || !name %in% names(container)) {
      stop(paste0("Field '", name, "' not found in container."))
    }

    return(container[[name]])
  }

  container
}

# ============================================================================
# Expression matrix
# ============================================================================
#' @keywords internal

.cs_get_expr <- function(project) {

  .cs_get_from_container(
    project$data$normalized_data,
    "expr_matrix"
  )
}

# ============================================================================
# Metadata
# ============================================================================
#' @keywords internal

.cs_get_meta <- function(project) {

  .cs_get_from_container(
    project$data$normalized_data,
    "metadata"
  )
}

# ============================================================================
# Gene annotation
# ============================================================================
#' @keywords internal

.cs_get_gene_annot <- function(project) {

  .cs_get_from_container(
    project$input$imp_data,
    "gene_annotation"
  )
}
