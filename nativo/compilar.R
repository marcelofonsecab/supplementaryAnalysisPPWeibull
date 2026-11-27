# A partir da raiz de uma cópia do projeto: Rscript nativo/compilar.R
# Em RStudio: source("nativo/compilar.R", encoding = "UTF-8")
local({
  pasta <- normalizePath("nativo", mustWork = TRUE)
  antes <- setwd(pasta)
  on.exit(setwd(antes), add = TRUE)
  fontes <- sort(list.files(pattern = "\\.(c|cpp)$"))
  if (!all(c("init.c", "stats.c", "integracao.cpp") %in% fontes)) stop("Fontes nativos ausentes.")
  dll <- paste0("weibullmotor", .Platform$dynlib.ext)
  bin <- if (.Platform$OS.type == "windows") "R.exe" else "R"
  binario <- file.path(R.home("bin"), bin)
  flags <- Sys.getenv("PKG_CFLAGS", unset = "")
  on.exit(Sys.setenv(PKG_CFLAGS = flags), add = TRUE)
  Sys.setenv(PKG_CFLAGS = paste(flags, "-ffp-contract=off"))
  cppflags <- Sys.getenv("PKG_CXXFLAGS", unset = "")
  on.exit(Sys.setenv(PKG_CXXFLAGS = cppflags), add = TRUE)
  Sys.setenv(PKG_CXXFLAGS = paste(cppflags, "-ffp-contract=off"))
  status <- system2(binario, c("CMD", "SHLIB", "--preclean", "-o", dll, fontes))
  if (status != 0L || !file.exists(dll)) {
    stop("A compilação falhou. Confira as ferramentas de compilação do R.")
  }
  message("Biblioteca compilada: ", file.path(pasta, dll))
})
