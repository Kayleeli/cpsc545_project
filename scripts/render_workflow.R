# render the same mermaid source used by the preview
# run from the repository root after installing mermaid cli
source <- readLines("doc/workflow_dag.md", encoding = "UTF-8", warn = FALSE)
start <- which(source == "```mermaid")
if (length(start) != 1L) stop("expected one mermaid diagram in the workflow document")
end <- which(seq_along(source) > start & source == "```")[1L]
if (is.na(end)) stop("the mermaid diagram needs a closing fence")
input <- tempfile(fileext = ".mmd")
writeLines(source[seq.int(start + 1L, end - 1L)], input, useBytes = TRUE)

# use an existing browser when supplied, otherwise use the cli default
options <- c("-i", shQuote(input), "-o", "doc/workflow_dag.png",
  "-b", "white", "-w", "1800", "-s", "3")
theme <- tempfile(fileext = ".json")
jsonlite::write_json(list(theme = "default", themeVariables = list(
  clusterBkg = "#fcfcfc", clusterBorder = "#777777", fontFamily = "Arial",
  fontSize = "16px"), flowchart = list(nodeSpacing = 20, rankSpacing = 40,
  padding = 16, wrappingWidth = 440)),
  theme, auto_unbox = TRUE)
options <- c(options, "-c", shQuote(theme))
browser <- Sys.getenv("MERMAID_BROWSER")
config <- tempfile(fileext = ".json")
if (nzchar(browser)) {
  jsonlite::write_json(list(executablePath = browser), config, auto_unbox = TRUE)
  options <- c(options, "-p", shQuote(config))
}

# allow a local cli installation without putting machine paths in the repo
cli <- Sys.getenv("MERMAID_CLI_JS")
if (nzchar(cli)) {
  status <- system2("node", c(shQuote(cli), options))
} else {
  command <- Sys.which("mmdc")
  if (!nzchar(command)) stop("install mermaid cli as described in doc/workflow_dag.md")
  status <- system2(shQuote(command), options)
}
unlink(c(input, config, theme))
if (status != 0L) stop("mermaid rendering failed")
message("saved doc/workflow_dag.png from the original mermaid source")
