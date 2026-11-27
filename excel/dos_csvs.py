"""Exporta os arquivos da rodada para Excel, preservando os CSVs originais."""

import argparse
import csv
from pathlib import Path

from openpyxl import Workbook


ARQUIVOS = (
    "resumo_conjunto", "resumo_censura", "status_ajustes",
    "replicas_dados", "cenarios_planejados",
)
TEXTOS = {
    "base", "modelo", "desconto", "parametro", "desenho", "metodo", "tipo",
    "falhas_atuais", "metodo_calibracao_kl", "motivo", "motivo_kl",
    "erro_ajuste", "status_ajuste",
}
LIMITE_LINHAS = 1_048_576


def converter(valor, coluna):
    if valor == "":
        return None
    if coluna in TEXTOS:
        return valor
    if valor in {"TRUE", "FALSE"}:
        return valor == "TRUE"
    try:
        return int(valor)
    except ValueError:
        try:
            return float(valor)
        except ValueError:
            return valor


def exportar(pasta, destino):
    arquivos = [pasta / (nome + ".csv") for nome in ARQUIVOS]
    faltam = [str(arquivo) for arquivo in arquivos if not arquivo.is_file()]
    if faltam:
        raise FileNotFoundError("Arquivos ausentes: " + ", ".join(faltam))
    livro = Workbook(write_only=True)
    try:
        for nome, arquivo in zip(ARQUIVOS, arquivos):
            with arquivo.open(encoding="utf-8-sig", newline="") as stream:
                leitor = csv.DictReader(stream)
                if not leitor.fieldnames:
                    raise ValueError(f"CSV sem cabeçalho: {arquivo}")
                planilha = livro.create_sheet(nome)
                planilha.append(leitor.fieldnames)
                for i, linha in enumerate(leitor):
                    if i and i % (LIMITE_LINHAS - 1) == 0:
                        planilha = livro.create_sheet(f"{nome}_{1 + i // (LIMITE_LINHAS - 1)}")
                        planilha.append(leitor.fieldnames)
                    planilha.append([converter(linha[c], c) for c in leitor.fieldnames])
        livro.save(destino)
    finally:
        livro.close()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pasta", type=Path, help="Pasta com os CSVs da simulação")
    parser.add_argument("saida", type=Path, help="Arquivo Excel de saída")
    opcoes = parser.parse_args()
    exportar(opcoes.pasta, opcoes.saida)
