test_that("get_uniprot_id_from_fasta_header() extracts accessions of sp and tr headers", {
  df <- data.frame(
    protein_Id = c("sp|P12345|PROT1_HUMAN", "sp|Q67890|PROT2_HUMAN", "tr|A0A0A0|PROT3_HUMAN", "NOFASTA_ID"),
    value = 1:4
  )
  res <- get_uniprot_id_from_fasta_header(df, idcolumn = "protein_Id")
  expect_equal(res$UniprotID[match(df$protein_Id, res$protein_Id)], c("P12345", "Q67890", "A0A0A0", NA))
  expect_equal(nrow(res), 4)
})

test_that("get_uniprot_id_from_fasta_header() warns when no header is a FASTA header", {
  expect_warning(
    get_uniprot_id_from_fasta_header(data.frame(protein_Id = "not-an-accession")),
    "No SwissProt"
  )
})
