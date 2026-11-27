# Execute depois de aplicar_toledo.R, a partir da raiz do projeto.
source("carregar.R", encoding = "UTF-8")
source("figuras/tabelas_trabalho.R", encoding = "UTF-8")
pasta <- file.path("resultados", "toledo_pre_pos", "primeiro")
entrada <- file.path(pasta, "ajuste_completo.rds")
if (!file.exists(entrada)) stop("Execute primeiro aplicar_toledo.R.")
ajuste <- readRDS(entrada)
graficos_vida(ajuste, pasta = file.path(pasta, "graficos"), parametros = "alpha")
salvar_tabela_toledo(pasta)
source("figuras/comparar_curvas_toledo.R", encoding = "UTF-8")
salvar_comparacao_toledo(ajuste, file.path(pasta, "comparacoes_duas_curvas_ICr95"))
source("figuras/episodios_toledo.R", encoding = "UTF-8")
salvar_esquema_toledo(read.csv(file.path(dirname(pasta), "eventos_A1.csv")),
                     file.path(pasta, "graficos", "organizacao_dos_episodios.png"))
