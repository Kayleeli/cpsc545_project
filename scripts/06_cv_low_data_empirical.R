# compare pwm and dinucleotide models with grouped training cv

for (name in c("data_processing", "sequence_utils", "pwm_model", "dinucleotide_model",
  "cross_validation", "model_evaluation", "fast_evaluation")) {
  source(file.path("R", paste0(name, ".R")))
}
cfg <- read_config(Sys.getenv("CTCF_CONFIG", "config/config.yaml"))
stopifnot(nzchar(Sys.setlocale("LC_COLLATE", cfg$evaluation$collation)))
run_fast_comparison(cfg, output_dir = cfg$paths$comparison, families = "baseline")
