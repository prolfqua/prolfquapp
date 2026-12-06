#' Create an example DEAnalyse object from simulated data
#'
#' Builds a complete DEAnalyse R6 object using simulated peptide data.
#' Useful for vignette defaults, examples, and testing.
#'
#' @param Nprot number of simulated proteins (default 100)
#' @return a \code{DEAnalyse} R6 object with contrasts computed and annotated
#' @export
#' @examples
#' dea <- example_deanalyse(Nprot = 10)
#' dea$contrast_results[[dea$default_model]]$get_contrasts()
#'
example_deanalyse <- function(Nprot = 100) {
  pep <- prolfqua::sim_lfq_data(level = "peptide", n_proteins = Nprot)
  # raw intensities, as quantification software reports them (the simulator returns log2 values)
  pep$data$abundance <- 2^pep$data$abundance
  pep$config$is_response_transformed <- FALSE
  pep <- prolfqua::LFQData$new(pep$data, pep$config)

  pA <- data.frame(protein_Id = unique(pep$data_long()$protein_Id))
  pA$description <- paste0(pA$protein_Id, "_description")
  children <- pep$get_summariser()$summarize_hierarchy()
  pA <- dplyr::left_join(
    pA,
    dplyr::select(children, "protein_Id", nrPeptides = "nr_child_exp"),
    by = "protein_Id"
  )
  pA <- ProteinAnnotation$new(pep, row_annot = pA, description = "description")

  # A unique temp dir keeps consumers (e.g. DEAReportGenerator) from creating output in the working directory.
  GRP2 <- make_DEA_config_R6(PATH = tempfile("prolfquapp-example-"), model = "lm_impute")
  # The simulated effects sit below 1; use a threshold the data can clear so significance panels are not empty.
  GRP2$processing_options$diff_threshold <- 0.4
  GRP2$processing_options$transform <- "robscale"
  # B-fabric identifiers, so example renders show a Workunit/Project/Order context.
  GRP2$project_spec$project_Id <- 3000
  GRP2$project_spec$order_Id <- 6200
  GRP2$project_spec$workunit_Id <- 23000
  contrasts <- c("AVsC" = "group_A - group_Ctrl", "BVsC" = "group_B - group_Ctrl")

  data_prep <- ProteinDataPrep$new(pep, pA, GRP2)
  data_prep$cont_decoy_summary()
  data_prep$aggregate()
  data_prep$transform_data()

  deanalyse <- data_prep$build_deanalyse(contrasts)
  deanalyse$build_default()
  deanalyse$get_annotated_contrasts()
  deanalyse$filter_contrasts()

  deanalyse
}

#' Create an example QC_generator object from simulated data
#'
#' Builds a QC_generator R6 object with simulated peptide data and
#' fake FASTA-derived columns (protein_length, nr_tryptic_peptides)
#' so that IBAQ computation works. Useful for vignette defaults and testing.
#'
#' @param Nprot number of simulated proteins (default 100)
#' @return a \code{QC_generator} R6 object
#' @export
#' @examples
#' pap <- example_qc_generator(Nprot = 10)
#' pap$get_prot_data()
#'
example_qc_generator <- function(Nprot = 100) {
  res <- sim_data_protAnnot(Nprot = Nprot)
  GRP2 <- make_DEA_config_R6(PATH = tempfile("prolfquapp-example-"))
  GRP2$set_zipdir_name()
  dir.create(GRP2$get_zipdir(), showWarnings = FALSE, recursive = TRUE)
  pap <- QC_generator$new(res$lfqdata, res$pannot, GRP2)
  pap$get_prot_data()
  pap
}
