test_that("index href helper creates relative links for Windows paths", {
  result_dir <- "E:\\CD_output\\prolfqua_dea_results\\run\\DEA_20260507"
  report_file <- paste0(
    result_dir,
    "\\Results WU\\DE WUp31230_o37713_Lipidomics_pos_export.html"
  )

  expect_equal(
    prolfquapp:::.index_relative_href(report_file, result_dir),
    "./Results%20WU/DE%20WUp31230_o37713_Lipidomics_pos_export.html"
  )

  mixed_separator_file <- paste0(
    "E:/CD_output/prolfqua_dea_results/run/DEA_20260507/",
    "Results_WU/QC.html"
  )
  expect_equal(
    prolfquapp:::.index_relative_href(mixed_separator_file, result_dir),
    "./Results_WU/QC.html"
  )
})

test_that("index href helper handles mixed absolute and relative paths", {
  result_dir <- file.path(tempdir(), "DEA index mixed paths")
  result_subdir <- file.path(result_dir, "Results_WU_1")
  dir.create(result_subdir, showWarnings = FALSE, recursive = TRUE)
  on.exit(unlink(result_dir, recursive = TRUE), add = TRUE)

  report_file <- file.path(result_subdir, "DE_WU1.html")
  file.create(report_file)

  oldwd <- setwd(dirname(result_dir))
  on.exit(setwd(oldwd), add = TRUE)

  expect_equal(
    prolfquapp:::.index_relative_href(
      normalizePath(report_file, mustWork = TRUE),
      basename(result_dir)
    ),
    "./Results_WU_1/DE_WU1.html"
  )
})

test_that("write_index_html does not emit absolute local paths", {
  skip_if(Sys.which("quarto") == "", "Quarto CLI not installed")
  skip_if_not_installed("DT")
  skip_if_not_installed("fgczQuartoTemplate")

  result_dir <- file.path(tempdir(), "DEA index test")
  result_subdir <- file.path(result_dir, "Results WU")
  dir.create(result_subdir, showWarnings = FALSE, recursive = TRUE)
  on.exit(unlink(result_dir, recursive = TRUE), add = TRUE)

  links <- list(
    dea_file = file.path(result_subdir, "DE WU.html"),
    qc_file = file.path(result_subdir, "QC WU.html"),
    quarto_file = file.path(result_subdir, "DE WU quarto.html"),
    data_files = list(
      xlsx_file = file.path(result_subdir, "DE WU.xlsx"),
      ibaq_file = "",
      ora_files = list("contrast ORA" = file.path(result_subdir, "contrast ORA.txt")),
      gsea_files = list("contrast GSEA" = file.path(result_subdir, "contrast GSEA.rnk"))
    )
  )
  vapply(
    c(
      links$dea_file,
      links$qc_file,
      links$quarto_file,
      links$data_files$xlsx_file,
      links$data_files$ora_files[[1]],
      links$data_files$gsea_files[[1]]
    ),
    file.create,
    logical(1)
  )

  prolfquapp::write_index_html(links, result_dir)
  html <- paste(
    readLines(file.path(result_dir, "index.html"), warn = FALSE),
    collapse = "\n"
  )

  expect_match(html, "Results%20WU/DE%20WU.html", fixed = TRUE)
  expect_match(html, "HTML reports", fixed = TRUE)
  expect_match(html, "Excel workbooks and their contents", fixed = TRUE)
  expect_match(html, "ORA input gene lists", fixed = TRUE)
  expect_match(html, "GSEA rank files", fixed = TRUE)
  expect_match(html, "Feature identifiers and annotation", fixed = TRUE)
  expect_equal(
    grepl(prolfquapp:::.path_to_url_path(result_dir), html, fixed = TRUE),
    FALSE
  )
})

test_that(".join_annotation preserves every quant/result row and never multiplies", {
  annotation <- data.frame(
    protein_Id = c("P1", "P2", "P3"),
    description = c("a", "b", "c"),
    stringsAsFactors = FALSE
  )
  # x has several rows per protein (e.g. per-contrast / long format)
  x <- data.frame(
    protein_Id = c("P1", "P1", "P2", "P3", "P3"),
    contrast = c("c1", "c2", "c1", "c1", "c2"),
    estimate = 1:5,
    stringsAsFactors = FALSE
  )
  res <- prolfquapp:::.join_annotation(annotation, x, "protein_Id")
  expect_equal(nrow(res), nrow(x)) # no row dropped, no row multiplied
  expect_true(all(c("description", "contrast", "estimate") %in% colnames(res)))
  expect_equal(sort(res$estimate), 1:5)
})

test_that(".join_annotation keeps result rows lacking annotation (NA enrich)", {
  annotation <- data.frame(protein_Id = "P1", description = "a", stringsAsFactors = FALSE)
  x <- data.frame(protein_Id = c("P1", "P2"), v = c(10, 20), stringsAsFactors = FALSE)
  res <- prolfquapp:::.join_annotation(annotation, x, "protein_Id")
  expect_equal(nrow(res), 2)
  expect_true(is.na(res$description[res$protein_Id == "P2"]))
})

test_that(".join_annotation errors when annotation is not unique (safety net)", {
  annotation <- data.frame(protein_Id = c("P1", "P1"), description = c("a", "b"), stringsAsFactors = FALSE)
  x <- data.frame(protein_Id = "P1", v = 1, stringsAsFactors = FALSE)
  expect_error(
    prolfquapp:::.join_annotation(annotation, x, "protein_Id"),
    "not unique"
  )
})

test_that(".join_annotation propagates protein annotation to every PTM site", {
  annotation <- data.frame(
    protein_Id = c("P1", "P2"),
    description = c("a", "b"),
    stringsAsFactors = FALSE
  )
  x <- data.frame(
    protein_Id = c("P1", "P1", "P2"),
    site = c("s1", "s2", "s1"),
    contrast = "c1",
    estimate = c(1, 2, 3),
    stringsAsFactors = FALSE
  )
  res <- prolfquapp:::.join_annotation(annotation, x, "protein_Id")
  expect_equal(nrow(res), nrow(x))
  expect_equal(res$site, x$site)
  expect_equal(res$description, c("a", "a", "b"))
  expect_equal(grep("^site\\.", colnames(res), value = TRUE), character())
})

test_that(".join_annotation never joins on a coincidentally-shared value column", {
  # `avg_abundance` is shared by name but is NOT a hierarchy key -> must not be a join
  # key (else the mismatch would break enrichment). Joins on protein_Id only.
  annotation <- data.frame(
    protein_Id = c("P1", "P2"),
    avg_abundance = c(99, 99),
    description = c("a", "b"),
    stringsAsFactors = FALSE
  )
  x <- data.frame(
    protein_Id = c("P1", "P2"),
    avg_abundance = c(1, 2),
    estimate = c(5, 6),
    stringsAsFactors = FALSE
  )
  res <- prolfquapp:::.join_annotation(annotation, x, "protein_Id")
  expect_equal(nrow(res), 2)
  # enrichment succeeds despite avg_abundance differing (avg_abundance was not a join key)
  expect_equal(res$description[res$protein_Id == "P1"], "a")
})

test_that(".map_enrichment_ids joins peptide-level results on the protein annotation's keys", {
  results <- data.frame(
    protein_Id = c("P1", "P1", "P2"),
    peptide_Id = c("a", "b", "c"),
    contrast = "A_vs_B"
  )
  row_annot <- data.frame(protein_Id = c("P1", "P2"), IDcolumn = c("G1", "G2"))
  mapped <- prolfquapp:::.map_enrichment_ids(results, row_annot, c("protein_Id", "peptide_Id"), "IDcolumn")
  expect_equal(mapped$IDcolumn, c("G1", "G1", "G2"))
})

test_that(".feature_annotation gives each peptide its keys and its protein's annotation", {
  row_annot <- data.frame(protein_Id = c("P1", "P2"), gene_name = c("G1", "G2"))
  keys <- data.frame(protein_Id = c("P1", "P1", "P2"), peptide_Id = c("a", "b", "c"))
  annotation <- prolfquapp:::.feature_annotation(row_annot, keys, c("P2~lfq~c", "P1~lfq~a"))
  expect_equal(annotation$peptide_Id, c("c", "a"))
  expect_equal(annotation$gene_name, c("G2", "G1"))
  expect_equal(rownames(annotation), c("P2~lfq~c", "P1~lfq~a"))
})
