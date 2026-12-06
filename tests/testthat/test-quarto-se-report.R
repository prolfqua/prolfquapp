test_package_path <- function() {
  wd <- normalizePath(getwd(), mustWork = TRUE)
  current <- wd
  repeat {
    description <- file.path(current, "DESCRIPTION")
    if (file.exists(description)) {
      desc <- read.dcf(description)
      if (identical(unname(desc[1, "Package"]), "prolfquapp")) {
        return(current)
      }
    }
    parent <- dirname(current)
    if (identical(parent, current)) {
      break
    }
    current <- parent
  }
  package_path <- normalizePath(
    file.path(system.file(package = "prolfquapp"), ".."),
    mustWork = TRUE
  )
  if (!file.exists(file.path(package_path, "DESCRIPTION"))) {
    package_path <- normalizePath(
      system.file(package = "prolfquapp"),
      mustWork = TRUE
    )
  }
  package_path
}

# Directory holding the Quarto report sources.
# Prefers the source `vignettes/` (dev / load_all); falls back to the installed
# `doc/`, where the vignette machinery ships the same sources.
test_report_source_dir <- function() {
  package_path <- test_package_path()
  source_vignette_dir <- file.path(package_path, "vignettes")
  marker <- "Grp2Analysis_V2_SE_tabset.qmd"
  if (file.exists(file.path(source_vignette_dir, marker))) {
    return(normalizePath(source_vignette_dir, mustWork = TRUE))
  }
  installed_doc <- system.file("doc", package = "prolfquapp")
  if (nzchar(installed_doc) && file.exists(file.path(installed_doc, marker))) {
    return(normalizePath(installed_doc, mustWork = TRUE))
  }
  ""
}

# The current package as a loadable *source* tree, or "" if only an installed
# copy is reachable (e.g. under R CMD check). Used to render the report against
# the working-tree code via the qmd's `prolfquapp_source_path` parameter.
test_source_tree <- function() {
  package_path <- test_package_path()
  r_dir <- file.path(package_path, "R")
  if (dir.exists(r_dir) && length(list.files(r_dir, pattern = "[.]R$")) > 0) {
    return(package_path)
  }
  ""
}

test_that("DEAResultReader reconstructs LFQData objects from SummarizedExperiment", {
  skip_on_cran()

  dea <- prolfquapp::example_deanalyse(Nprot = 20)
  reporter <- prolfquapp::DEAReportGenerator$new(dea, dea$prolfq_app_config)
  se <- reporter$make_SummarizedExperiment()
  expect_contains(SummarizedExperiment::assayNames(se), "nr_children")

  report <- prolfquapp::DEAResultReader$new(se)

  # Enrichment consumers read the identifier column from the artifact rather
  # than guessing which annotation column holds it.
  expect_equal(
    report$metadata$identifier_key,
    dea$rowAnnot$cleaned_ids
  )
  expect_true(
    report$metadata$identifier_key %in%
      colnames(SummarizedExperiment::rowData(se)[["annotation"]])
  )
  expect_s3_class(report$lfq_raw, "LFQData")
  expect_s3_class(report$lfq_transformed, "LFQData")
  expect_gt(nrow(report$lfq_raw$data_long()), 0)
  expect_gt(nrow(report$lfq_transformed$data_long()), 0)
  expect_gt(nrow(report$lfq_raw$data_wide(as.matrix = TRUE)$data), 0)
  expect_gt(nrow(report$lfq_transformed$data_wide(as.matrix = TRUE)$data), 0)
  expect_s3_class(report$lfq_raw$get_plotter(), "LFQDataPlotter")
  expect_s3_class(report$lfq_raw$get_summariser(), "LFQDataSummariser")
  expect_s3_class(report$lfq_transformed$get_stats(), "LFQDataStats")
  expect_contains(colnames(report$contrast_table), "protein_Id")
  expect_contains(colnames(report$contrast_table), "contrast")
  child_counts <- report$lfq_raw$get_summariser()$hierarchy_counts_sample(
    value = "long",
    nr_children = 2
  )
  expect_gt(nrow(child_counts), 0)

  # Column roles travel with the artifact, so the reader resolves them without
  # knowing which modelling backend ran.
  expect_s3_class(report$contrast_config, "ContrastConfiguration")
  expect_true(report$contrast_config$has_pvalue())
  expect_equal(report$feature_id, "protein_Id")
  expect_s3_class(report$contrasts, "ContrastsTable")
  expect_s3_class(report$get_plotter(), "ContrastsPlotter")
  significant <- report$significant(FDR_threshold = 0.25, diff_threshold = 0.5)
  expect_contains(colnames(significant), colnames(report$contrast_table))
  expect_lte(nrow(significant), nrow(report$contrast_table))
})

test_that("DEAResultReader drops padded empty contrast rows", {
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(
      rawData = matrix(
        1:6,
        nrow = 3,
        dimnames = list(c("P1", "P2", "P3"), c("S1", "S2"))
      ),
      transformedData = matrix(
        1:6,
        nrow = 3,
        dimnames = list(c("P1", "P2", "P3"), c("S1", "S2"))
      )
    ),
    colData = S4Vectors::DataFrame(
      sampleName = c("S1", "S2"),
      group = c("A", "B")
    ),
    metadata = list(
      feature_keys = "protein_Id",
      analysis_configuration_raw = list(sample_name = "sampleName", factors = list(group = "group")),
      analysis_configuration = list(sample_name = "sampleName", factors = list(group = "group"))
    )
  )
  SummarizedExperiment::rowData(se)[["annotation"]] <- data.frame(
    protein_Id = c("P1", "P2", "P3"),
    row.names = c("P1", "P2", "P3")
  )
  SummarizedExperiment::rowData(se)[["constrast_A"]] <- data.frame(
    protein_Id = c("P1", "P2", NA_character_),
    contrast = c("A", "A", NA_character_),
    estimate = c(1, -1, NA_real_),
    FDR = c(0.01, 0.2, NA_real_),
    model_name = c("TableTest", "TableTest", NA_character_)
  )

  report <- prolfquapp::DEAResultReader$new(se)

  expect_equal(nrow(report$contrast_table), 2)
  expect_equal(sum(is.na(report$contrast_table$contrast)), 0)
  expect_equal(sum(is.na(report$contrast_table$protein_Id)), 0)
})

test_that("DEAResultReader resolves SAINT column roles", {
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(
      rawData = matrix(
        1:6,
        nrow = 3,
        dimnames = list(c("P1", "P2", "P3"), c("S1", "S2"))
      ),
      transformedData = matrix(
        1:6,
        nrow = 3,
        dimnames = list(c("P1", "P2", "P3"), c("S1", "S2"))
      )
    ),
    colData = S4Vectors::DataFrame(
      sampleName = c("S1", "S2"),
      group = c("A", "B")
    ),
    metadata = list(
      feature_keys = "protein_Id",
      analysis_configuration_raw = list(sample_name = "sampleName", factors = list(group = "group")),
      analysis_configuration = list(sample_name = "sampleName", factors = list(group = "group")),
      default_model = "saint",
      contrast_configuration = prolfqua::r6_extract_values(
        prolfqua::ContrastConfiguration$new(
          feature_id = "protein_Id",
          contrast_col = "Bait",
          effect_col = "log2_EFCs",
          score_col = "SaintScore",
          pvalue_col = NA_character_,
          fdr_col = "BFDR",
          supports_dea_qc = FALSE,
          needs_saint_annotation = TRUE,
          significance_directional = TRUE
        )
      )
    )
  )
  SummarizedExperiment::rowData(se)[["annotation"]] <- data.frame(
    protein_Id = c("P1", "P2", "P3"),
    row.names = c("P1", "P2", "P3")
  )
  SummarizedExperiment::rowData(se)[["constrast_PPE4"]] <- data.frame(
    protein_Id = c("P1", "P2", "P3"),
    model_name = c("ContrastSaint", NA_character_, "ContrastSaint"),
    Bait = c("PPE4", NA_character_, "PPE4"),
    log2_EFCs = c(1, NA_real_, -1),
    SaintScore = c(0.9, NA_real_, 0.2),
    BFDR = c(0.01, NA_real_, 0.8)
  )

  report <- prolfquapp::DEAResultReader$new(se)

  # Rows without a bait estimate are padding on the feature axis.
  expect_equal(report$contrast_table$protein_Id, c("P1", "P3"))
  expect_equal(sum(is.na(report$contrast_table$Bait)), 0)

  expect_false(report$contrast_config$has_pvalue())
  expect_s3_class(report$contrasts, "ContrastsTable")
  # Filtering is one-sided for SAINT, so the negative log2_EFCs row is out
  # even though its BFDR passes.
  significant <- report$significant(FDR_threshold = 0.05, diff_threshold = 0.5)
  expect_equal(significant$protein_Id, "P1")
  plotter <- report$get_plotter()
  expect_s3_class(plotter, "ContrastsPlotter")
  # The volcano panel is keyed by the backend's FDR column, so the report must
  # look it up through the configuration and not under the literal name "FDR".
  expect_equal(names(plotter$volcano()), "BFDR")
})

test_that("SAINT column roles survive the AnnData round trip", {
  skip_if_not_installed("anndataR")
  skip_if_not_installed("rhdf5")

  dea <- prolfquapp::example_deanalyse(Nprot = 12)
  reporter <- prolfquapp::DEAReportGenerator$new(dea, dea$prolfq_app_config)
  se <- reporter$make_SummarizedExperiment()
  # A backend without a p-value, as SAINT reports its contrasts.
  S4Vectors::metadata(se)$contrast_configuration$pvalue_col <- ""

  path <- tempfile(fileext = ".h5ad")
  prolfquapp:::write_summarized_experiment_h5ad(se, path)
  report <- prolfquapp::DEAResultReader$new(path)

  expect_equal(report$contrast_config$pvalue_col, "")
  expect_false(report$contrast_config$has_pvalue())
})

test_that("SE Quarto tabset report renders with reconstructed LFQData", {
  skip_on_cran()
  skip_if(Sys.which("quarto") == "", "Quarto CLI not installed")
  skip_if_not_installed("DT")
  skip_if_not_installed("gridExtra")
  skip_if_not_installed("plotly")

  dea <- prolfquapp::example_deanalyse(Nprot = 12)
  reporter <- prolfquapp::DEAReportGenerator$new(dea, dea$prolfq_app_config)
  se <- reporter$make_SummarizedExperiment()

  report_source_dir <- test_report_source_dir()
  skip_if(!nzchar(report_source_dir), "Quarto report sources not available")

  workdir <- file.path(tempdir(), "quarto_se_report_test")
  unlink(workdir, recursive = TRUE)
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  # The pipeline renders this report from the AnnData artifact, so the render
  # test reads that too; the helper test below covers the .rds input.
  artifact_file <- prolfquapp:::write_summarized_experiment_h5ad(
    se,
    file.path(workdir, "AnnData.h5ad")
  )

  report_file <- "Grp2Analysis_V2_SE_tabset.qmd"
  file.copy(
    file.path(report_source_dir, report_file),
    workdir,
    overwrite = TRUE
  )
  # Stage the FGCZ assets and render via fgcz_render (the same path the runtime
  # report helper uses): fgcz_render copies _metadata.yml / fgcz.scss /
  # fgcz_header_quarto.html / fgcz-plot-finder.html from the installed
  # fgczQuartoTemplate package next to the qmd, so no _extensions/ tree is needed.
  execute_params <- list(artifact_file = normalizePath(artifact_file))
  source_tree <- test_source_tree()
  if (nzchar(source_tree)) {
    skip_if_not_installed("devtools")
    execute_params$prolfquapp_source_path <- source_tree
  }

  oldwd <- setwd(workdir)
  on.exit(setwd(oldwd), add = TRUE)

  render_result <- tryCatch(
    fgczQuartoTemplate::fgcz_render(
      input = report_file,
      buttons = FALSE,
      execute_params = execute_params
    ),
    error = function(e) e
  )
  if (inherits(render_result, "error")) {
    message("fgcz_render failed:\n", conditionMessage(render_result))
  }
  expect_false(inherits(render_result, "error"))
  html_file <- sub("[.]qmd$", ".html", report_file)
  expect_equal(file.exists(html_file), TRUE)
  html <- paste(readLines(html_file, warn = FALSE), collapse = "\n")
  expect_match(html, "fgcz-banner", fixed = TRUE)
  expect_match(html, "panel-tabset", fixed = TRUE)
  expect_match(html, "Feature Detection", fixed = TRUE)
  expect_match(html, "Differential Abundance", fixed = TRUE)
  expect_match(html, "Result Table", fixed = TRUE)
  expect_match(html, "prolfquapp-overview-cards", fixed = TRUE)
  expect_match(html, "Samples", fixed = TRUE)
  expect_match(html, "Groups", fixed = TRUE)
  expect_match(html, "Proteins", fixed = TRUE)
  expect_equal(grepl("Protein Identification", html, fixed = TRUE), FALSE)
})

# The render helpers render from the installed doc/ (shipped via
# vignettes/.install_extras), which is absent under devtools::load_all / test,
# so these skip unless the package was installed with vignettes built.
test_that("internal SE Quarto report helper renders HTML", {
  skip_on_cran()
  skip_if(Sys.which("quarto") == "", "Quarto CLI not installed")
  skip_if_not_installed("DT")
  skip_if_not_installed("gridExtra")
  skip_if_not_installed("plotly")
  skip_if(
    system.file("doc/Grp2Analysis_V2_SE_tabset.qmd", package = "prolfquapp") == "",
    "Report sources not installed in doc/ (needs a vignette-built install)."
  )

  dea <- prolfquapp::example_deanalyse(Nprot = 12)
  reporter <- prolfquapp::DEAReportGenerator$new(dea, dea$prolfq_app_config)
  se <- reporter$make_SummarizedExperiment()

  workdir <- file.path(tempdir(), "quarto_se_report_helper_test")
  unlink(workdir, recursive = TRUE)
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  se_file <- file.path(workdir, "SummarizedExperiment.rds")
  saveRDS(se, se_file)

  html_file <- prolfquapp:::render_quarto_se_report(
    artifact_file = se_file,
    output_dir = workdir,
    output_file = "helper-report.html"
  )

  expect_equal(file.exists(html_file), TRUE)
  html <- paste(readLines(html_file, warn = FALSE), collapse = "\n")
  expect_match(html, "fgcz-banner", fixed = TRUE)
  expect_match(
    html,
    "Differential Expression Analysis (Tabbed Report)",
    fixed = TRUE
  )
  expect_match(html, "Feature Detection", fixed = TRUE)
  expect_match(html, "Result Table", fixed = TRUE)
  expect_match(html, "fgcz-pf-toolbar", fixed = TRUE)
})

test_that("internal DEA Quarto report helper renders HTML", {
  skip_on_cran()
  skip_if(Sys.which("quarto") == "", "Quarto CLI not installed")
  skip_if_not_installed("DT")
  skip_if_not_installed("plotly")
  skip_if(
    system.file("doc/Grp2Analysis_V2_R6.qmd", package = "prolfquapp") == "",
    "Report sources not installed in doc/ (needs a vignette-built install)."
  )

  dea <- prolfquapp::example_deanalyse(Nprot = 12)

  workdir <- file.path(tempdir(), "quarto_dea_report_helper_test")
  unlink(workdir, recursive = TRUE)
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  deanalyse_file <- file.path(workdir, "DEAnalyse.rds")
  saveRDS(dea, deanalyse_file)

  html_file <- prolfquapp:::render_quarto_dea_report(
    deanalyse_file = deanalyse_file,
    output_dir = workdir,
    output_file = "helper-dea-report.html"
  )

  expect_equal(file.exists(html_file), TRUE)
  html <- paste(readLines(html_file, warn = FALSE), collapse = "\n")
  expect_match(html, "fgcz-banner", fixed = TRUE)
  expect_match(html, "Differential Expression Analysis", fixed = TRUE)
  expect_match(html, "fgcz-pf-toolbar", fixed = TRUE)
})

test_that("DiffExpQC Quarto report declares report provenance metadata", {
  report_source_dir <- test_report_source_dir()
  skip_if(!nzchar(report_source_dir), "Quarto report sources not available")

  qmd <- paste(
    readLines(
      file.path(report_source_dir, "DiffExpQC_R6_tabset.qmd"),
      warn = FALSE
    ),
    collapse = "\n"
  )

  expect_match(qmd, "fgcz-report-metadata", fixed = TRUE)
  expect_match(qmd, "data-order-id", fixed = TRUE)
  expect_match(qmd, "data-workunit-id", fixed = TRUE)
  expect_match(qmd, "# Overview", fixed = TRUE)
  expect_match(qmd, "# Session Info", fixed = TRUE)
  expect_match(qmd, "## Report provenance", fixed = TRUE)
  expect_match(qmd, "## R session info", fixed = TRUE)
  expect_match(qmd, ".report_provenance_table", fixed = TRUE)
  expect_match(qmd, "sessionInfo()", fixed = TRUE)
})

test_that("all Quarto reports use the Overview and Session Info layout", {
  report_source_dir <- test_report_source_dir()
  skip_if(!nzchar(report_source_dir), "Quarto report sources not available")

  report_visual_abstracts <- c(
    "Grp2Analysis_V2_R6.qmd" = "differential-expression.png",
    "Grp2Analysis_V2_SE_tabset.qmd" = "differential-expression-tabset.png",
    "DiffExpQC_R6_tabset.qmd" = "differential-expression-qc.png",
    "QC_ProteinAbundances_tabset.qmd" = "protein-abundances.png",
    "QCandSSE_tabset.qmd" = "quality-control-sample-size.png"
  )
  for (report_file in names(report_visual_abstracts)) {
    qmd <- paste(
      readLines(file.path(report_source_dir, report_file), warn = FALSE),
      collapse = "\n"
    )
    expect_match(qmd, "# Overview", fixed = TRUE, info = report_file)
    expect_match(
      qmd,
      ".report_overview_cards",
      fixed = TRUE,
      info = report_file
    )
    expect_match(
      qmd,
      sprintf(
        'system.file("report-assets", "%s", package = "prolfquapp")',
        report_visual_abstracts[[report_file]]
      ),
      fixed = TRUE,
      info = report_file
    )
    expect_match(qmd, "# Session Info", fixed = TRUE, info = report_file)
    expect_match(qmd, "## Report provenance", fixed = TRUE, info = report_file)
    expect_match(qmd, "## R session info", fixed = TRUE, info = report_file)
  }
})

test_that("visual abstracts are runtime assets rather than vignette extras", {
  source_vignette_dir <- file.path(test_package_path(), "vignettes")
  skip_if_not(
    file.exists(file.path(source_vignette_dir, ".install_extras")),
    "Source vignette extras are not available"
  )

  extra_files <- readLines(
    file.path(source_vignette_dir, ".install_extras"),
    warn = FALSE
  )
  visual_abstract_sources <- file.path(
    source_vignette_dir,
    prolfquapp:::.quarto_visual_abstract_names
  )

  expect_equal(
    basename(extra_files) %in% prolfquapp:::.quarto_visual_abstract_names,
    rep(FALSE, length(extra_files))
  )
  expect_equal(
    file.exists(visual_abstract_sources),
    rep(FALSE, length(visual_abstract_sources))
  )
})

test_that("visual abstracts are available as runtime report assets", {
  visual_abstract_paths <- system.file(
    "report-assets",
    prolfquapp:::.quarto_visual_abstract_names,
    package = "prolfquapp"
  )

  expect_equal(
    file.exists(visual_abstract_paths),
    rep(TRUE, length(prolfquapp:::.quarto_visual_abstract_names))
  )
})

test_that("vendored FGCZ Quarto assets match the installed template", {
  source_vignette_dir <- file.path(test_package_path(), "vignettes")
  asset_names <- c(
    "_metadata.yml",
    "fgcz.scss",
    "fgcz_header_quarto.html",
    "fgcz-plot-finder.html"
  )
  skip_if_not(
    all(file.exists(file.path(source_vignette_dir, asset_names))),
    "Source Quarto assets are not available"
  )

  source_hashes <- unname(tools::md5sum(
    fgczQuartoTemplate::fgcz_quarto_dir(asset_names)
  ))
  vendored_hashes <- unname(tools::md5sum(
    file.path(source_vignette_dir, asset_names)
  ))

  expect_equal(vendored_hashes, source_hashes)
})
