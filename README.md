# Prioris de potência na inferência da distribuição Weibull com poucas falhas observadas

Material computacional da dissertação de Marcelo Barbosa Fonsêca (UFBA). O repositório contém o estudo de simulação e uma aplicação ilustrativa aos registros de manutenção de motores de Toledo (2014), utilizando prioris de potência normalizadas e calibração empírica pela divergência de Kullback–Leibler (KL).

## 1. Preparação

Baixe o repositório (Code → Download ZIP) ou clone-o. No RStudio, abra a pasta que contém `carregar.R`, `executar.R` e `dados_github.R` como diretório de trabalho. A execução de referência utilizou R 4.5.0 (veja `ambiente_R.txt`). Para os gráficos das simulações, instale uma vez:

```r
install.packages("ggplot2")
```
 
Não é necessário Python para reconstruir os dados, executar as análises ou gerar as figuras e tabelas em R.

## 2. Reproduzir os resultados da simulação já publicados

As partes binárias de até 20 MiB dos CSVs originais estão em `dados/simulacao/resumo_conjunto/` (8 partes) e `dados/simulacao/replicas_dados/` (2 partes). Mantenha cada manifesto e todos os fragmentos na pasta correspondente. Os fragmentos `.part` não são CSVs independentes.

Na raiz do repositório, execute:

```r
source("dados_github.R", encoding = "UTF-8")
juntar_dados()
Sys.setenv(WEIBULL_RESULTADOS = "resultados/completo")
source("gerar_resultados_simulacao.R", encoding = "UTF-8")
```

O procedimento reconstrói `resumo_conjunto.csv` e `replicas_dados.csv` em `resultados/completo/`, valida os tamanhos e MD5 e copia `plano_dos_90_cenarios.csv` para `cenarios_planejados.csv`. Arquivos já reconstruídos e idênticos são reutilizados; arquivos diferentes não são sobrescritos por padrão. As figuras e tabelas são geradas em `resultados/completo/dissertacao/`.

Não é necessário repetir as simulações para obter as figuras a partir desses resultados. Os mapas e gráficos de referência também estão disponíveis em [Compara4Betas](figuras/Compara4Betas), [Compara5KL](figuras/Compara5KL) e [ComparaSH_BETA_KL](figuras/ComparaSH_BETA_KL).

## 3. Executar novamente as simulações (opcional)

No terminal, a partir da raiz:

```sh
Rscript executar.R teste
Rscript gerar_resultados_simulacao.R resultados/teste
```

O teste utiliza quatro réplicas em dois cenários. A execução completa utiliza 90 cenários, 1.000 réplicas por cenário e os desenhos condicional e incondicional. Para preservar os resultados reconstruídos, utilize uma pasta distinta:

```r
Sys.setenv(WEIBULL_RODADA = "completo", WEIBULL_DESTINO = "resultados/reexecucao", WEIBULL_WORKERS = "2")
source("executar.R", encoding = "UTF-8")
Sys.setenv(WEIBULL_RESULTADOS = "resultados/reexecucao")
source("gerar_resultados_simulacao.R", encoding = "UTF-8")
```

A execução completa pode demandar recursos computacionais substanciais. O teste `Rscript executar.R zero` avalia amostras sem falhas nos cenários de teste. A aceleração opcional em C/C++ está descrita em [nativo/LEIA_ME.md](nativo/LEIA_ME.md).

## 4. Aplicação aos motores de Toledo

Fonte: Toledo (2014), Tabela A1, [tese da UFMG](https://hdl.handle.net/1843/BUOS-9KRG8A). Utiliza-se o primeiro evento de cada episódio, delimitado por preventivas. A amostra histórica reduzida contém 50 observações (35 falhas e 15 censuras), e a atual 20 (10 falhas e 10 censuras). A semente é 2026. Os tempos e indicadores originais foram preservados; a seleção atual prioriza censuras. Foram utilizadas as prioris de base Flat e Ramos.

A análise é ilustrativa: a seleção por indicador de falha, as hipóteses de independência e censura não informativa e as limitações de adequação da Weibull restringem a interpretação dos resultados.

### Consultar resultados de referência (sem recalcular)

- [Dados e resultados de Toledo](dados/toledo/)
- [Tabela 5.1 em CSV](dados/toledo/primeiro/tabela_toledo.csv) e [LaTeX](dados/toledo/primeiro/tabela_toledo.tex)
- [Medianas posteriores](dados/toledo/primeiro/tabela_medianas.csv), [EMV](dados/toledo/primeiro/emv.csv) e [calibração KL](dados/toledo/primeiro/alpha_KL.csv)
- [Figuras do Capítulo 5](figuras/Toledo/)

Para copiar os resultados de referência para a pasta local de trabalho e regenerar as figuras:

```r
source("restaurar_toledo.R", encoding = "UTF-8")
source("gerar_resultados_toledo.R", encoding = "UTF-8")
```

O restaurador não sobrescreve uma pasta existente. Se já existir `resultados/toledo_n50_n20_nomes/`, preserve-a com outro nome antes de restaurar.

### Reexecutar a inferência

Em vez da restauração acima, execute:

```r
source("aplicar_toledo.R", encoding = "UTF-8")
source("gerar_resultados_toledo.R", encoding = "UTF-8")
```

A saída fica em `resultados/toledo_n50_n20_nomes/`. Preserve previamente qualquer execução local. O script verifica se as amostras da configuração de referência coincidem com as publicadas. Os gráficos de linearização podem ser gerados separadamente:

```r
source("linearizacao_km_toledo.R", encoding = "UTF-8")
```

## 5. Organização dos arquivos

| Caminho | Conteúdo |
|---|---|
| `R/` | Núcleo inferencial, simulação e resumos |
| `dados/simulacao/` | Fragmentos e manifestos dos CSVs de simulação |
| `dados/toledo/` | Amostras, resultados e ajuste posterior de referência |
| `figuras/` | Figuras de referência e rotinas de geração |
| `dados_github.R` | Divisão e reconstrução binária em R base |
| `configuracao_estudo_completo.R` | Planejamento e configurações da simulação |
| `executar.R` | Execução da simulação |
| `aplicar_toledo.R` | Execução da aplicação reduzida |
| `gerar_resultados_*.R` | Geração de figuras e tabelas |
| `resultados/` | Saídas locais, não versionadas |

## 6. Dividir novamente um CSV (somente se necessário)

Os dados publicados já estão divididos. Para publicar uma nova versão, preserve os arquivos originais e use outra pasta inicialmente, evitando misturar partes antigas e novas:

```r
source("dados_github.R")
dividir_arquivo("resultados/completo/resumo_conjunto.csv", pasta = "dados_novos/simulacao", limite_mib = 20)
dividir_arquivo("resultados/completo/replicas_dados.csv", pasta = "dados_novos/simulacao", limite_mib = 20)
```

Após conferir a reconstrução da nova versão em uma pasta separada, substitua os diretórios completos correspondentes, incluindo seus manifestos. Nunca envie os CSVs grandes reconstruídos para o GitHub pelo navegador.

## 7. Referência

Fonsêca, M. B. (2026). *Prioris de potência na inferência da distribuição Weibull com poucas falhas observadas*. Dissertação de mestrado, Universidade Federal da Bahia.

A fonte dos registros de manutenção é citada na Seção 4. Os resultados são destinados à reprodução da análise acadêmica; não constituem recomendação operacional de manutenção.
