# The apb-catalog sets the reader looks fields up in, among those the result answers
.apb_lfqdata_sets <- c(
  "apb_alpha",
  "abundance_alpha",
  "confidence_alpha",
  "evidence_alpha",
  "obs_annotation_alpha",
  "fasta_peptides_alpha",
  "fasta_proteins_alpha"
)

# The column name of a field: a `v:` name without its prefix, `X` the primary layer's name, a key as it is
.apb_column <- function(name, primary = NULL) {
  if (identical(name, "X")) {
    return(primary)
  }
  sub("^v:", "", name)
}

#' Read one level of an APB2 result into LFQData
#'
#' Reads the fields it is given, and no others, from one level of an APB2 result through apbCatalogR's
#' \code{DataCatalog}: each field is a catalog key (\code{"protein_assignment"}, \code{"intensity"},
#' \code{"q_value"}, \code{"is_proteotypic"}, \code{"group"}) or, with the prefix \code{v:}, the level's own name
#' (\code{"v:Protein_Q_Value"}); as in AnnData, \code{"X"} is the level's primary layer, which its own name does not
#' reach. The run is the file and sample name. The \code{columns} are carried into the
#' long table unconfigured, for filters such as \code{LFQData$filter_proteotypic()}. The record of the returned
#' \code{LFQData} starts with this read.
#'
#' @param result path to an APB2 result, or the value of \code{apbCatalogR::read_parsed_levels()}
#' @param level level name, e.g. \code{"peptidoform_ion"}, \code{"peptide"} or \code{"protein"}
#' @param hierarchy named character: hierarchy name to var field, e.g.
#'   \code{c(protein_Id = "protein_assignment", peptide_Id = "peptide")}
#' @param response layer field of the intensities, e.g. \code{"intensity"}, or \code{"X"}, the primary layer, in the
#'   long table under the result's name for it
#' @param factors named character: factor name to obs field, e.g. \code{c(group. = "group")}
#' @param ident_q_value layer field of the q-values, or \code{NULL}
#' @param nr_children var field of the child count, e.g. \code{"peptide_count"}, or \code{NULL}: every feature
#'   counts 1, as \code{prolfqua::build_lfqdata()} sets it
#' @param columns named character: column name to var field, e.g.
#'   \code{c(proteotypic = "is_proteotypic", species = "fasta_matching_organisms")}
#' @return LFQData
#' @export
#' @examples
#' results <- tempfile()
#' utils::untar(
#'   system.file("extdata", "test-bundle", "results.tar.gz", package = "apbCatalogR"),
#'   exdir = results
#' )
#' lfq <- LFQData_from_apb(
#'   file.path(results, "edge-prolfquapp.parquet"),
#'   level = "peptidoform_ion",
#'   hierarchy = c(protein_Id = "protein_assignment", peptide_Id = "peptide", precursor_Id = "peptidoform_ion"),
#'   response = "intensity",
#'   factors = c(group. = "group"),
#'   ident_q_value = "q_value"
#' )
#' lfq$data_long()
LFQData_from_apb <- function(
  result,
  level,
  hierarchy,
  response,
  factors,
  ident_q_value = NULL,
  nr_children = NULL,
  columns = character()
) {
  path <- if (is.character(result)) result else NA_character_
  if (is.character(result)) {
    result <- apbCatalogR::read_parsed_levels(result)
  }
  sets <- intersect(.apb_lfqdata_sets, apbCatalogR::DataCatalog$answering_sets(result))
  catalog <- do.call(apbCatalogR::DataCatalog$new, c(list(result), as.list(sets)))
  fields <- catalog$levels[[level]]
  if (is.null(fields)) {
    stop("the result has no level '", level, "'; levels: ", paste(names(result$levels), collapse = ", "))
  }

  var_fields <- c(hierarchy, if (!is.null(nr_children)) c(nr_children = nr_children), columns)
  primary <- result$levels[[level]]$uns$apb$storage$primary_layer
  long <- .apb_long(fields, factors, var_fields, c(response, ident_q_value), primary)
  if (is.null(nr_children)) {
    long$nr_children <- 1L
  }
  config <- .apb_configuration(hierarchy, .apb_column(response, primary), factors, ident_q_value)

  lfq <- prolfqua::LFQData$new(long, config)
  lfq$get_record()$add_step(
    "LFQData_from_apb",
    list(
      path = path,
      level = level,
      hierarchy = hierarchy,
      response = response,
      factors = factors,
      ident_q_value = ident_q_value,
      nr_children = nr_children,
      columns = columns
    )
  )
  lfq
}

# The long table of a level: one row per run and feature, with the run as file and sample name, the factors from obs,
# the var fields and the layers
.apb_long <- function(fields, factors, var_fields, layer_fields, primary) {
  runs <- fields$obs_names
  n_runs <- length(runs)
  n_features <- length(fields$var_names)
  run <- rep(seq_len(n_runs), times = n_features)
  feature <- rep(seq_len(n_features), each = n_runs)
  long <- tibble::tibble(raw.file = runs[run], sampleName = runs[run])
  for (name in names(factors)) {
    long[[name]] <- fields$obs[[factors[[name]]]][run]
  }
  for (name in names(var_fields)) {
    long[[name]] <- fields$var[[var_fields[[name]]]][feature]
  }
  for (field in layer_fields) {
    values <- if (identical(field, "X")) fields$X else fields$layers[[field]]
    long[[.apb_column(field, primary)]] <- as.vector(values)
  }
  long
}

# The AnalysisConfiguration of the long table .apb_long() builds; `response` is the response column
.apb_configuration <- function(hierarchy, response, factors, ident_q_value) {
  config <- prolfqua::AnalysisConfiguration$new()
  config$file_name <- "raw.file"
  config$sample_name <- "sampleName"
  config$hierarchy <- stats::setNames(as.list(names(hierarchy)), names(hierarchy))
  config$hierarchy_depth <- 1
  config$factors <- stats::setNames(as.list(names(factors)), names(factors))
  config$factor_depth <- length(factors)
  config$ident_q_value <- if (is.null(ident_q_value)) character() else .apb_column(ident_q_value)
  config$nr_children <- "nr_children"
  config$set_response(response)
  config
}
