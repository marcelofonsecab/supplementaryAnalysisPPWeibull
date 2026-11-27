# Execute source("carregar.R") a partir desta pasta, ou use caminho absoluto.
.vida_ofiles <- lapply(sys.frames(), function(f) f$ofile)
.vida_ofiles <- Filter(function(f) is.character(f) && length(f) == 1L, .vida_ofiles)
.vida_ofile <- if (length(.vida_ofiles)) tail(.vida_ofiles, 1L)[[1L]] else NULL
if (is.null(.vida_ofile)) {
  .vida_arg <- grep("^--file=", commandArgs(), value = TRUE)
  .vida_ofile <- if (length(.vida_arg)) sub("^--file=", "", .vida_arg[1]) else "carregar.R"
}
.vida_raiz <- dirname(normalizePath(.vida_ofile, mustWork = TRUE))
for (.vida_f in sort(list.files(file.path(.vida_raiz, "R"), "\\.R$", full.names = TRUE))) {
  source(.vida_f, local = FALSE, encoding = "UTF-8")
}
options(vida.raiz = .vida_raiz)
rm(.vida_f, .vida_ofile, .vida_ofiles, .vida_raiz)
