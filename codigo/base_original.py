"""Leitura da base ORIGINAL do TCC (Bloomberg), se você tiver o arquivo.

Coloque 'S&P 500 - Retornos.xlsx' em dados/. A planilha 'certa' tem os retornos simples diários de 177 colunas
(06/01/2000 a 20/09/2021). Onze empresas aparecem duas vezes (listagens UQ e UW da mesma ação, séries idênticas);
a função remove as duplicatas e devolve 166 empresas. Os dados da Bloomberg não são redistribuídos no repositório.
"""
import numpy as np
import pandas as pd
from dados_base import PASTA

ARQUIVO = PASTA / "S&P 500 - Retornos.xlsx"
CACHE = PASTA / "base_original.csv.gz"


def carregar_base_original(deduplicar=True):
    if CACHE.exists():
        ret = pd.read_csv(CACHE, index_col=0, parse_dates=True)
    else:
        bruto = pd.read_excel(ARQUIVO, sheet_name="certa", header=None)
        cab = bruto.iloc[0]
        cols = [j for j in range(2, bruto.shape[1]) if isinstance(cab[j], str)]
        ret = bruto.iloc[1:, cols].astype(float)
        ret.columns = [cab[j] for j in cols]
        ret.index = pd.to_datetime(bruto.iloc[1:, 1])
        ret.index.name = "data"
        ret.to_csv(CACHE, compression="gzip")
    if deduplicar:
        vistos, manter = set(), []
        for c in ret.columns:
            base = c.split()[0]
            if base not in vistos:
                vistos.add(base)
                manter.append(c)
        ret = ret[manter]
    ret.columns = [c.split()[0].replace("/", "-") for c in ret.columns]
    return ret
