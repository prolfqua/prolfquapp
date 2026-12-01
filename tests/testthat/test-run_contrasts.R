csv_s1 <- system.file(
  "application/contrasts/scenario1_single_factor.csv",
  package = "prolfquapp"
)
csv_s2 <- system.file(
  "application/contrasts/scenario2_two_factor.csv",
  package = "prolfquapp"
)

# --- run_contrasts_single -----------------------------------------------------

test_that("run_contrasts_single adds CONTROL column", {
  skip_if(nchar(csv_s1) == 0, "scenario1 CSV not installed")

  result <- prolfquapp::run_contrasts_single(csv_s1, control = "WT")
  expect_true("CONTROL" %in% colnames(result))
  expect_true(all(result$CONTROL[result$group == "WT"] == "C"))
  expect_true(all(result$CONTROL[result$group != "WT"] == "T"))
})

test_that("run_contrasts_single with explicit group column", {
  skip_if(nchar(csv_s1) == 0, "scenario1 CSV not installed")

  result <- prolfquapp::run_contrasts_single(
    csv_s1,
    control = "WT",
    group = "group"
  )
  expect_true("CONTROL" %in% colnames(result))
  expect_equal(sum(result$CONTROL == "C"), 3)
})

test_that("run_contrasts_single errors on invalid control level", {
  skip_if(nchar(csv_s1) == 0, "scenario1 CSV not installed")

  expect_error(
    prolfquapp::run_contrasts_single(csv_s1, control = "NONEXISTENT"),
    "not found"
  )
})

test_that("run_contrasts_single errors on missing file", {
  expect_error(
    prolfquapp::run_contrasts_single("/no/such/file.csv", control = "WT")
  )
})

# --- run_contrasts_twofactor --------------------------------------------------

test_that("run_contrasts_twofactor adds contrast columns", {
  skip_if(nchar(csv_s2) == 0, "scenario2 CSV not installed")

  result <- prolfquapp::run_contrasts_twofactor(
    csv_s2,
    f1 = "treatment",
    f2 = "time"
  )
  expect_true("ContrastName" %in% colnames(result))
  expect_true("Contrast" %in% colnames(result))

  ct <- dplyr::distinct(result[
    !is.na(result$ContrastName),
    c("ContrastName", "Contrast")
  ])
  expect_gt(nrow(ct), 0)
  expect_true(any(grepl("interaction", ct$ContrastName, ignore.case = TRUE)))
})

test_that("run_contrasts_twofactor without interactions", {
  skip_if(nchar(csv_s2) == 0, "scenario2 CSV not installed")

  result <- prolfquapp::run_contrasts_twofactor(
    csv_s2,
    f1 = "treatment",
    f2 = "time",
    interactions = FALSE
  )
  ct <- dplyr::distinct(result[
    !is.na(result$ContrastName),
    c("ContrastName", "Contrast")
  ])
  expect_false(any(grepl("interaction", ct$ContrastName, ignore.case = TRUE)))
})

test_that("run_contrasts_twofactor decreasing reverses the contrast direction", {
  csv <- withr::local_tempfile(fileext = ".tsv")
  annot <- data.frame(
    file = paste0("s", 1:8),
    genotype = rep(c("PKD1", "WT"), each = 4),
    sex = rep(c("F", "M"), times = 4)
  )
  write.table(annot, csv, sep = "\t", row.names = FALSE, quote = FALSE)

  contrast_names <- function(decreasing) {
    result <- prolfquapp::run_contrasts_twofactor(csv, f1 = "genotype", f2 = "sex", decreasing = decreasing)
    result$ContrastName[!is.na(result$ContrastName)]
  }
  expect_contains(contrast_names(FALSE), "WT_vs_PKD1")
  expect_contains(contrast_names(TRUE), c("PKD1_vs_WT", "PKD1_vs_WT_at_F", "PKD1_vs_WT_at_M"))
})

test_that("run_contrasts_twofactor contrasts match the groups read_annotation derives from levels with '-'", {
  csv <- withr::local_tempfile(fileext = ".csv")
  annot <- data.frame(
    file = paste0("s", 1:8, ".raw"),
    name = paste0("s", 1:8),
    bait = rep(c("CONTROL", "PPE4"), each = 4),
    genotype = rep(c("PE5-PPE4", "wt"), times = 4)
  )
  readr::write_csv(annot, csv)

  result <- prolfquapp::run_contrasts_twofactor(csv, f1 = "bait", f2 = "genotype")
  expect_setequal(result$Group, c("CONTROL_PE5_PPE4", "CONTROL_wt", "PPE4_PE5_PPE4", "PPE4_wt"))
  expect_contains(result$Contrast, "G_PPE4_PE5_PPE4 - G_CONTROL_PE5_PPE4")

  contrasts <- prolfquapp::read_annotation(result)$contrasts
  contrast_groups <- unlist(lapply(contrasts, function(x) all.vars(str2lang(x))))
  expect_true(all(contrast_groups %in% paste0("G_", result$Group)))
})

test_that("run_contrasts_twofactor turns levels with operators, separators and comment signs into groups", {
  csv <- withr::local_tempfile(fileext = ".csv")
  levels <- c("A:B", "x&y", "50%", "a,b", "pH=7", "a#1", "IL6 + TNF")
  annot <- data.frame(
    file = paste0("s", seq_len(2 * length(levels)), ".raw"),
    name = paste0("s", seq_len(2 * length(levels))),
    bait = rep(c("CONTROL", "PPE4"), each = length(levels)),
    genotype = rep(levels, times = 2)
  )
  readr::write_csv(annot, csv)

  result <- prolfquapp::run_contrasts_twofactor(csv, f1 = "bait", f2 = "genotype", interactions = FALSE)
  expect_contains(
    result$Group,
    c("PPE4_A_B", "PPE4_x_y", "PPE4_50_", "PPE4_a_b", "PPE4_pH_7", "PPE4_a_1", "PPE4_IL6_TNF")
  )

  contrasts <- prolfquapp::read_annotation(result)$contrasts
  for (contrast in contrasts) {
    expect_true(all(all.vars(str2lang(contrast)) %in% paste0("G_", result$Group)), label = contrast)
  }
})

test_that("run_contrasts_twofactor keeps numeric levels in numeric order and renames negative ones", {
  csv <- withr::local_tempfile(fileext = ".csv")
  annot <- data.frame(
    file = paste0("s", 1:12, ".raw"),
    time = rep(c(-1, 2, 10), times = 4),
    genotype = rep(c("KO", "WT"), each = 6)
  )
  readr::write_csv(annot, csv)

  result <- prolfquapp::run_contrasts_twofactor(csv, f1 = "time", f2 = "genotype", interactions = FALSE)
  expect_contains(result$ContrastName, c("2_vs__1", "10_vs_2"))
  expect_contains(result$Group, "_1_KO")
})

test_that("run_contrasts_twofactor errors when two levels become the same group", {
  csv <- withr::local_tempfile(fileext = ".csv")
  annot <- data.frame(
    file = paste0("s", 1:4, ".raw"),
    bait = c("CONTROL", "CONTROL", "PPE4", "PPE4"),
    genotype = c("PE5-PPE4", "PE5_PPE4", "PE5-PPE4", "PE5_PPE4")
  )
  readr::write_csv(annot, csv)

  expect_error(
    prolfquapp::run_contrasts_twofactor(csv, f1 = "bait", f2 = "genotype"),
    "'PE5-PPE4', 'PE5_PPE4' become identical"
  )
})

test_that("an annotation with more contrasts than samples is read back with every sample and every contrast", {
  csv <- withr::local_tempfile(fileext = ".csv")
  out <- withr::local_tempfile(fileext = ".csv")
  genotypes <- c("G13v1", "PE5-PPE4", "wt")
  annot <- data.frame(
    file = paste0("s", 1:6, ".raw"),
    name = paste0("s", 1:6),
    genotype = rep(genotypes, times = 2),
    bait = rep(c("CONTROL", "PPE4"), each = 3),
    CONTROL = rep(c("C", "T"), each = 3)
  )
  readr::write_csv(annot, csv)

  # 3 main + 6 level-specific + 3 interaction contrasts for 6 samples
  prolfquapp::write_annotation_file(prolfquapp::run_contrasts_twofactor(csv, f1 = "genotype", f2 = "bait"), out)
  res <- prolfquapp::read_annotation(prolfquapp::read_table_data(out))
  expect_identical(res$annot$file, annot$file)
  expect_length(res$contrasts, 12)
  for (contrast in res$contrasts) {
    expect_true(all(all.vars(str2lang(contrast)) %in% paste0("G_", res$annot$Group)), label = contrast)
  }
})

test_that("run_contrasts_twofactor errors on missing columns", {
  skip_if(nchar(csv_s1) == 0, "scenario1 CSV not installed")

  expect_error(
    prolfquapp::run_contrasts_twofactor(csv_s1, f1 = "nope", f2 = "nope2"),
    "not found"
  )
})
