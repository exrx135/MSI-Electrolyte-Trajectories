args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
  stop("Usage: Rscript export_parameters.R <V318 frozen state RDS> <output JSON>")
}

expected_md5 <- "89f684d00680fafc30577d677fee6a30"
if (!identical(unname(tools::md5sum(args[1])), expected_md5)) {
  stop("The supplied file differs from the study's frozen V318 state.")
}
state <- readRDS(args[1])
stopifnot(
  state$schema == "V318_recovered_V295_G3_S01",
  state$G == 3L,
  state$degree == 2L,
  state$completion_parameters_iteration == 162L,
  state$score_parameters_iteration == 163L,
  state$gbmt_version == "0.1.4",
  identical(state$variables, c("msi_z", "sodium_z", "potassium_z", "chloride_z", "bicarbonate_z")),
  identical(names(state$raw_center), state$variables),
  identical(names(state$raw_scale), state$variables),
  identical(dim(state$Xmat), c(12L, 3L)),
  length(state$prior) == 3L
)

parameters <- list(
  schema = "msi-electrolyte-frozen-v1",
  model = "V318_recovered_V295_G3_S01",
  state_md5 = expected_md5,
  features = sub("_z$", "", state$variables),
  design = unname(state$Xmat),
  center = unname(state$raw_center),
  scale = unname(state$raw_scale),
  prior = unname(state$prior),
  completion_beta = unname(state$completion_beta),
  completion_sigma = unname(state$completion_Sigma),
  score_beta = unname(state$score_beta),
  score_sigma = unname(state$score_Sigma)
)
jsonlite::write_json(parameters, args[2], auto_unbox = TRUE, digits = NA, pretty = TRUE)
