fam <- "Arial"
theme_report <- function() {
  theme_classic(base_size = 7, base_family = fam) +
    theme(
      axis.text = element_text(size = 6, colour = "black"),
      axis.title = element_text(size = 7),
      axis.line = element_line(linewidth = 0.3),
      axis.ticks = element_line(linewidth = 0.3),
      axis.ticks.length = unit(1.5, "pt"),
      legend.text = element_text(size = 6),
      legend.title = element_blank(),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.position = "top",
      strip.background = element_blank(),
      strip.text = element_text(size = 6),
      plot.tag = element_text(size = 8, face = "bold"),
      plot.margin = margin(3, 3, 3, 3, "pt")
    )
}

pal <- palette.colors(8, "Okabe-Ito")
cols <- setNames(pal[c(5, 6, 7, 2, 4)], c("PWM", "Markov", "Combined", "BayesianPWM", "BayesianDinucleotide"))
lty <- c(PWM = "solid", Markov = "dashed", Combined = "dotted", BayesianPWM = "dotdash", BayesianDinucleotide = "longdash")
nms <- c(
  PWM = "PWM", Markov = "Dinucleotide", Combined = "Mixture",
  BayesianPWM = "Bayesian\nPWM", BayesianDinucleotide = "Bayesian\ndinucleotide"
)
pch <- c(PWM = 16, Markov = 17, Combined = 15, BayesianPWM = 18, BayesianDinucleotide = 25)

figure_dir <- function(group) {
  run <- Sys.getenv("CTCF_RUN_DIR", "results/runs/reference")
  base <- if (run == "results/runs/reference") "results" else run
  file.path(base, "final_results", "figures", group)
}

# git checkouts may translate line endings in archived csv files
matches_csv_hash <- function(path, expected) {
  if (unname(tools::md5sum(path)) == expected) return(TRUE)
  bytes <- readBin(path, "raw", n = file.size(path))
  lf <- gsub("\r\n", "\n", rawToChar(bytes), fixed = TRUE)
  tmp <- tempfile()
  on.exit(unlink(tmp))
  any(vapply(c(lf, gsub("\n", "\r\n", lf, fixed = TRUE)), function(txt) {
    writeBin(charToRaw(txt), tmp)
    unname(tools::md5sum(tmp)) == expected
  }, logical(1), USE.NAMES = FALSE))
}
