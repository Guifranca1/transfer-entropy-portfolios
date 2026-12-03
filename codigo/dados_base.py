"""Leitura dos dados, retornos, composição histórica do S&P 500 e filtros de qualidade."""
from pathlib import Path
import numpy as np
import pandas as pd

RAIZ = Path(__file__).resolve().parent.parent
PASTA = RAIZ / "dados"
SAIDAS = RAIZ / "saidas"
INICIO = "2000-01-03"


def carregar():
    precos = pd.read_csv(f"{PASTA}/precos.csv.gz", index_col=0, parse_dates=True)
    idx = pd.read_csv(f"{PASTA}/indices.csv.gz", index_col=0, parse_dates=True)
    precos = precos.loc[INICIO:]
    idx = idx.loc[INICIO:]
    # dias de pregão = dias em que o S&P 500 tem cotação
    dias = idx["^GSPC"].dropna().index
    precos = precos.reindex(dias)
    idx = idx.reindex(dias)
    # retorno simples (eq. 1 da monografia); NaN quando o preço não existe
    ret = precos.pct_change(fill_method=None)
    ret = ret.iloc[1:]
    idx_ret = idx[["^GSPC", "^SP500TR"]].pct_change(fill_method=None).iloc[1:]
    rf = (idx["^IRX"].ffill() / 100 / 252).iloc[1:]       # taxa diária aproximada do T-bill
    return precos, ret, idx_ret, rf


def composicao():
    c = pd.read_csv(f"{PASTA}/composicao_sp500.csv")
    c["date"] = pd.to_datetime(c["date"])
    c["tickers"] = c["tickers"].str.split(",").map(lambda l: [t.strip().replace(".", "-") for t in l])
    return c.sort_values("date").reset_index(drop=True)


def membros_em(comp, data):
    """Membros do índice na data (última lista publicada até a data)."""
    linha = comp[comp["date"] <= data].iloc[-1]
    return linha["tickers"]


def periodo_no_indice(comp):
    first, last = {}, {}
    for d, ts in zip(comp["date"], comp["tickers"]):
        if d < pd.Timestamp(INICIO):
            continue
        for t in ts:
            first.setdefault(t, d)
            last[t] = d
    return first, last


def tickers_suspeitos(precos, comp, tolerancia_dias=7):
    """Ticker reaproveitado: o Yahoo só tem histórico a partir de uma data posterior à entrada no índice.
    Ex.: GENZ (Genzyme saiu em 2011; o GENZ do Yahoo começa em 2008 e é outra empresa)."""
    first, _ = periodo_no_indice(comp)
    sus = []
    for t, d0 in first.items():
        if t not in precos.columns:
            continue
        s = precos[t].dropna()
        if s.empty:
            continue
        if s.index[0] > max(d0, pd.Timestamp(INICIO)) + pd.Timedelta(days=tolerancia_dias):
            sus.append(t)
    return sorted(sus)


LISTA_NEGRA = {"EP"}   # série do Yahoo emendada com outra empresa (saltos diários de +100% a +409%)


def universo_replica(precos, comp, fim="2021-12-31"):
    """Regra do TCC: ativos que passaram pelo S&P 500 entre 2000 e 2021 e têm preço em todos os dias do período.
    Exclui as séries da LISTA_NEGRA, que são erro da base reconstruída (não existiam na base original)."""
    first, _ = periodo_no_indice(comp)
    janela = precos.loc[INICIO:fim]
    cand = [t for t, d in first.items() if d <= pd.Timestamp(fim) and t in janela.columns]
    completos = [t for t in cand if janela[t].notna().all() and t not in LISTA_NEGRA]
    return sorted(completos)
