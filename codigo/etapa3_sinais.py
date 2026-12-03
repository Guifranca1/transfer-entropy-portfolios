"""Etapa 3: sinais mensais de risco sistêmico (densidade da rede de TE e controles).

Em cada data de decisão t (pregão h = 252, 273, ...), só entram retornos ANTERIORES a h.
Uso: python etapa3_sinais.py [janela=252] [n_processos=2]
Cada data fica em saidas/etapa3/sinais_j{J}/t_XXX.json (reexecução reaproveita o que já existe).
"""
import os
import sys
import json
import numpy as np
import pandas as pd
from multiprocessing import Pool
from dados_base import carregar, composicao, INICIO, SAIDAS, LISTA_NEGRA
from metodos import rede_te_causal

K, NR, ALFA, PASSO, H0 = 3, 100, 0.05, 21, 252


def inicio_do_spell(comp, ticker, data):
    linhas = comp[comp["date"] <= data]
    inicio = None
    for d, ts in zip(linhas["date"][::-1], linhas["tickers"][::-1]):
        if ticker in ts:
            inicio = d
        else:
            break
    return inicio


def universo_em(h, ret, precos, comp, janela):
    """Mesmos filtros do backtest.py, com a janela informada."""
    data = ret.index[h - 1]
    membros = comp[comp["date"] <= data].iloc[-1]["tickers"]
    jan = ret.iloc[h - janela:h]
    eleg = []
    for t in membros:
        if t in LISTA_NEGRA or t not in ret.columns or jan[t].isna().any():
            continue
        if (jan[t] == 0).mean() > 0.20 or jan[t].std() * np.sqrt(252) < 0.05:
            continue
        prim = precos[t].first_valid_index()
        sp = inicio_do_spell(comp, t, data)
        if prim > max(sp, pd.Timestamp(INICIO)) + pd.Timedelta(days=7):
            continue
        eleg.append(t)
    return sorted(set(eleg))


def calcular(args):
    i, h, janela, pasta = args
    arq = f"{pasta}/t_{i:03d}.json"
    if os.path.exists(arq):
        return arq
    global _CACHE
    if "_CACHE" not in globals():
        _CACHE = (carregar(), composicao())
    (precos, ret, _, _), comp = _CACHE
    univ = universo_em(h, ret, precos, comp, janela)
    R = ret.iloc[h - janela:h][univ].values
    rede = rede_te_causal(R, K, NR, ALFA, np.random.default_rng(30000 + i))
    C = np.corrcoef(R, rowvar=False)
    iu = np.triu_indices(len(univ), 1)
    autov = np.sort(np.linalg.eigvalsh(np.cov(R, rowvar=False)))[::-1]
    n_ar = int(np.ceil(len(univ) / 5))
    out = {"i": i, "h": int(h), "data": str(ret.index[h - 1].date()), "n_ativos": len(univ),
           "densidade_te": rede["densidade"], "correlacao_media": float(C[iu].mean()),
           "absorption_ratio": float(autov[:n_ar].sum() / autov.sum())}
    json.dump(out, open(arq, "w"))
    print(f"{janela} {i:03d} {out['data']} N={len(univ)} D={out['densidade_te']:.4f}", flush=True)
    return arq


def main():
    janela = int(sys.argv[1]) if len(sys.argv) > 1 else 252
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    pasta = str(SAIDAS / "etapa3" / f"sinais_j{janela}")
    os.makedirs(pasta, exist_ok=True)
    _, ret, _, _ = carregar()
    hs = list(range(H0, len(ret), PASSO))
    with Pool(nproc) as p:
        for _ in p.imap_unordered(calcular, [(i, h, janela, pasta) for i, h in enumerate(hs)]):
            pass


if __name__ == "__main__":
    main()
