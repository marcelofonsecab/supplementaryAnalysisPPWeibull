# Sem a opção, carregar.R utiliza as rotinas de referência do projeto.
if (identical(Sys.getenv("WEIBULL_NATIVO"), "1")) local({
  arquivos <- Filter(function(f) is.character(f) && length(f) == 1L,
                     lapply(sys.frames(), function(f) f$ofile))
  localizacao <- normalizePath(tail(arquivos, 1L)[[1]], mustWork = TRUE)
  pasta <- file.path(dirname(dirname(localizacao)), "nativo")
  dll <- normalizePath(file.path(pasta, paste0("weibullmotor", .Platform$dynlib.ext)),
                       mustWork = TRUE)
  if (!is.loaded("vida_fast_stats", PACKAGE = "weibullmotor")) {
    dyn.load(dll)
  } else if (!identical(normalizePath(getLoadedDLLs()[["weibullmotor"]][["path"]]), dll)) {
    stop("Reinicie o R para mudar a biblioteca nativa carregada.")
  }
  fontes <- sort(list.files(pasta, pattern = "\\.(c|cpp|R)$", full.names = TRUE))
  assinatura <- paste(unname(tools::md5sum(fontes)), collapse = "-")
  versao <- function() NULL
  body(versao) <- assinatura
  assign(".vida_versao_motor_nativo", versao, envir = .GlobalEnv)
  source(file.path(pasta, "resumos.R"), local = .GlobalEnv, encoding = "UTF-8")
})
