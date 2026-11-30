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
