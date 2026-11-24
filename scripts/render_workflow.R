# render the workflow as a static png using base r
# run from the repository root with rscript --vanilla scripts/render_workflow.R
output <- "doc/workflow_dag.png"
png(output, width = 2000, height = 2400, res = 180)
par(mar = c(0, 0, 0, 0), family = "sans", xaxs = "i", yaxs = "i")
plot.new()
plot.window(xlim = c(0, 1), ylim = c(0, 1))

# draw one card with its title and separate lines of detail
card <- function(left, bottom, right, top, title, details, fill, border) {
  rect(left, bottom, right, top, col = fill, border = border, lwd = 1.6)
  text((left + right) / 2, top - 0.018, title, font = 2, cex = 1.05)
  text((left + right) / 2, (bottom + top) / 2 - 0.012,
    paste(details, collapse = "\n"), cex = 0.94)
}

# connect major stages with a small number of arrows
connect <- function(x, from, to) {
  arrows(x, from, x, to, length = 0.09, col = "#675243", lwd = 1.8)
}

text(0.5, 0.978, "CTCF scientific workflow", font = 2, cex = 1.6)
card(0.04, 0.85, 0.72, 0.945, "1. Input data",
  c("ENCODE K562 peaks", "GRCh38 reference", "Fixed JASPAR CTCF motif"),
  "#f7f1e5", "#a3844d")
connect(0.38, 0.85, 0.831)
card(0.04, 0.70, 0.72, 0.83, "2. Sequence preparation",
  c("Positive windows and GC-matched negatives", "Quality control and overlap grouping",
    "Duplicate checks", "Chromosome-based train/test split"), "#f1ede9", "#675243")
connect(0.38, 0.70, 0.677)

# keep five model cards inside the training-only stage
rect(0.04, 0.267, 0.72, 0.675, col = "#faf8f5", border = "#675243", lwd = 1.6)
text(0.38, 0.652, "3. Training and CV", font = 2, cex = 1.15)
text(0.38, 0.62, "Training chromosomes only\nShared subsamples and fixed JASPAR alignment", cex = 0.96)
card(0.065, 0.505, 0.365, 0.585, "PWM",
  "Independent base probabilities", "#faeee5", "#a85017")
card(0.395, 0.505, 0.695, 0.585, "Dinucleotide",
  "Adjacent-base dependencies", "#faeee5", "#a85017")
card(0.065, 0.41, 0.365, 0.49, "Bayesian PWM",
  c("Base probabilities", "shrunk toward JASPAR"), "#faeee5", "#a85017")
card(0.395, 0.41, 0.695, 0.49, "Bayesian dinucleotide",
  c("Initial base and transitions", "shrunk toward JASPAR"), "#faeee5", "#a85017")
card(0.18, 0.32, 0.58, 0.395, "Probability mixture",
  "Combines PWM and dinucleotide", "#faeee5", "#a85017")
text(0.38, 0.291, "Grouped 5-fold CV: fit on fold-training rows, score validation rows", cex = 0.85)

# reserve the test partition on its own path until final evaluation
card(0.765, 0.385, 0.98, 0.65, "Separate test set",
  c("Reserved chromosomes", "No shared regions", "No duplicate windows", "across train and test", "",
    "Never used for fitting", "Never used to choose", "motifs or parameters"), "#eaf3ed", "#47765a")
arrows(0.72, 0.738, 0.873, 0.738, length = 0.09, col = "#47765a", lwd = 1.8)
connect(0.873, 0.738, 0.653)
connect(0.38, 0.267, 0.246)
card(0.04, 0.175, 0.72, 0.244, "Select, refit and freeze (planned)",
  "Choose settings using CV and refit on the training subsample", "#eff0f6", "#838baa")
connect(0.38, 0.175, 0.156)
card(0.04, 0.085, 0.72, 0.154, "4. Final evaluation (planned)",
  c("Frozen models and reserved test windows", "Scan both strands and calculate AUROC and AUPRC"),
  "#eff0f6", "#838baa")
segments(0.873, 0.385, 0.873, 0.12, col = "#47765a", lwd = 1.8)
arrows(0.873, 0.12, 0.723, 0.12, length = 0.09, col = "#47765a", lwd = 1.8)
connect(0.38, 0.085, 0.068)
card(0.04, 0.005, 0.72, 0.066, "5. Results",
  "Compare models across training sizes and produce figures and tables", "#f6ebe7", "#722710")
dev.off()
message("saved ", output)
