source("renv/activate.R")

# keep the known patch-version notice quiet while preserving other warnings
if (getRversion() == "4.5.0") {
  globalCallingHandlers(warning = function(w) {
    if (grepl("^package .+ was built under R version 4[.]5[.]3$", conditionMessage(w))) {
      tryInvokeRestart("muffleWarning")
    }
  })
}
