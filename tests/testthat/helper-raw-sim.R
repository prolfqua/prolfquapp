# Simulated data as raw intensities, the input the pipeline expects from quantification software;
# prolfqua's simulator returns log2 values marked as transformed.
raw_sim_lfq_data <- function(level = "protein", n_proteins = 10, with_missing = TRUE) {
  sim <- prolfqua::sim_lfq_data(level = level, n_proteins = n_proteins, with_missing = with_missing)
  sim$data$abundance <- 2^sim$data$abundance
  sim$config$is_response_transformed <- FALSE
  sim
}
