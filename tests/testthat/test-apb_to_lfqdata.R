apb_test_result <- function(name) {
  results <- withr::local_tempdir(.local_envir = parent.frame())
  utils::untar(system.file("extdata", "test-bundle", "results.tar.gz", package = "apbCatalogR"), exdir = results)
  file.path(results, name)
}

hierarchy <- c(protein_Id = "protein_assignment", peptide_Id = "peptide", precursor_Id = "peptidoform_ion")

test_that("LFQData_from_apb reads the named fields only, one row per run and feature", {
  path <- apb_test_result("edge-prolfquapp.parquet")
  result <- apbCatalogR::read_parsed_levels(path)
  adata <- result$levels$peptidoform_ion
  lfq <- LFQData_from_apb(
    path,
    level = "peptidoform_ion",
    hierarchy = hierarchy,
    response = "intensity",
    factors = c(group. = "group"),
    ident_q_value = "q_value"
  )
  data <- lfq$data_long()
  expect_setequal(
    names(data),
    c("raw.file", "sampleName", "group.", names(hierarchy), "nr_children", "intensity", "q_value")
  )
  expect_true(all(data$nr_children == 1L))
  expect_equal(nrow(data), nrow(adata$obs) * nrow(adata$var))
  expect_equal(lfq$hierarchy_keys(), names(hierarchy))
  expect_equal(lfq$response(), "intensity")
  expect_equal(lfq$get_config()$ident_q_value, "q_value")
  expect_equal(lfq$factor_keys(), "group.")
  catalog <- apbCatalogR::DataCatalog$new(result, "apb_alpha", "abundance_alpha")
  intensity <- catalog$levels$peptidoform_ion$layers[["intensity"]]
  first <- data[data$raw.file == rownames(adata$obs)[1] & data$precursor_Id == adata$var$ProForma_ion[2], ]
  expect_equal(first$intensity, unname(intensity[1, 2]))
})

test_that("LFQData_from_apb carries the extra columns and records the read", {
  path <- apb_test_result("edge-fasta.parquet")
  lfq <- LFQData_from_apb(
    path,
    level = "peptidoform_ion",
    hierarchy = hierarchy,
    response = "v:Precursor_Quantity",
    factors = c(run = "v:Run"),
    columns = c(species = "fasta_matching_organisms")
  )
  data <- lfq$data_long()
  expect_true("species" %in% names(data))
  expect_true("Precursor_Quantity" %in% names(data))
  expect_equal(lfq$response(), "Precursor_Quantity")
  steps <- prolfqua::settings(lfq)
  expect_equal(steps$call, c("LFQData$new", "LFQData_from_apb"))
  expect_equal(utils::tail(steps, 1)$args[[1]]$columns, c(species = "fasta_matching_organisms"))
})

test_that("LFQData_from_apb names the levels when the level is missing", {
  path <- apb_test_result("edge-prolfquapp.parquet")
  expect_error(
    LFQData_from_apb(
      path,
      "protein",
      hierarchy = c(protein_Id = "protein_assignment"),
      response = "intensity",
      factors = c(group. = "group")
    ),
    "no level 'protein'"
  )
})

test_that("LFQData_from_apb reads X, the primary layer, under the result's name for it", {
  path <- apb_test_result("edge-prolfquapp.parquet")
  adata <- apbCatalogR::read_parsed_levels(path)$levels$peptidoform_ion
  primary <- adata$uns$apb$storage$primary_layer
  lfq <- LFQData_from_apb(
    path,
    level = "peptidoform_ion",
    hierarchy = hierarchy,
    response = "X",
    factors = c(group. = "group")
  )
  expect_equal(lfq$response(), primary)
  expect_equal(lfq$data_long()[[primary]], as.vector(adata$X))
})
