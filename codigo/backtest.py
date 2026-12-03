"""Backtest CORRIGIDO (walk-forward), 2000-2026, universo point-in-time do S&P 500.

Para cada rebalanceamento h (a cada 252 pregões):
  - estimação: os 252 pregões ANTERIORES a h (nenhum dado de h em diante);
  - universo: membros do índice no último dia da estimação, com preço em todos os dias da janela,
    excluindo tickers reaproveitados por outra empresa (regra de 'spell') e séries corrompidas (lista negra);
  - carteira mantida (buy-and-hold) nos 252 pregões seguintes.
Os pesos de cada janela ficam em saidas/janelas_k{K}_nr{NR}_passo{PASSO}/janela_XXX.npz (reexecução reaproveita o que já foi calculado).

Uso: python backtest.py [k_classes=3] [NR=100] [n_processos=2] [passo_rebalanceamento=63]
(janela de estimação sempre de 252 pregões; o passo define de quanto em quanto tempo a carteira é refeita)
"""
import os
import sys
import json
import numpy as np
import pandas as pd
from multiprocessing import Pool
from dados_base import carregar, composicao, INICIO, SAIDAS, LISTA_NEGRA
from metodos import (cov_amostral, cov_ledoit_wolf, cov_lete_original, cov_lete_corrigida,
                     rede_te_causal, carteiras_fronteira, projetar_psd)

JANELA = 252
NIVEIS = (0.0, 0.25, 0.5)            # GMV, moderada, tomadora (fração do caminho até a maior média passada)
FRACAO_PERIFERIA = 0.2

K = int(sys.argv[1]) if len(sys.argv) > 1 else 3
NR = int(sys.argv[2]) if len(sys.argv) > 2 else 100
NPROC = int(sys.argv[3]) if len(sys.argv) > 3 else 2
PASSO = int(sys.argv[4]) if len(sys.argv) > 4 else 63    # pregões entre rebalanceamentos
PASTA = str(SAIDAS / f"janelas_k{K}_nr{NR}_passo{PASSO}")


def inicio_do_spell(comp, ticker, data):
    linhas = comp[comp["date"] <= data]
    inicio = None
    for d, ts in zip(linhas["date"][::-1], linhas["tickers"][::-1]):
        if ticker in ts:
            inicio = d
        else:
            break
    return inicio


def universo_em(h, ret, precos, comp):
    data = ret.index[h - 1]
    membros = comp[comp["date"] <= data].iloc[-1]["tickers"]
    jan = ret.iloc[h - JANELA:h]
    elegiveis = []
    for t in membros:
        if t in LISTA_NEGRA or t not in ret.columns:
            continue
        if jan[t].isna().any():
            continue
        if (jan[t] == 0).mean() > 0.20 or jan[t].std() * np.sqrt(252) < 0.05:
            continue          # série parada ou corrompida (ex.: PARA no Yahoo, 45% de dias sem variação)
        prim = precos[t].first_valid_index()
        sp = inicio_do_spell(comp, t, data)
        if prim > max(sp, pd.Timestamp(INICIO)) + pd.Timedelta(days=7):
            continue          # o histórico do Yahoo começa depois da entrada no índice: provável outra empresa
        elegiveis.append(t)
    return sorted(set(elegiveis))


def calcular_janela(args):
    k_jan, h = args
    arq = f"{PASTA}/janela_{k_jan:03d}.npz"
    if os.path.exists(arq):
        return arq
    global _CACHE
    if "_CACHE" not in globals():
        _CACHE = (carregar(), composicao())
    (precos, ret, _, _), comp = _CACHE
    univ = universo_em(h, ret, precos, comp)
    R = ret.iloc[h - JANELA:h][univ].values
    mu = R.mean(0)
    rng = np.random.default_rng(1000 + k_jan)
    pesos = {}
    info = {}
    S_am = cov_amostral(R)
    for nome, H in (("Markowitz amostral", S_am), ("Ledoit-Wolf", cov_ledoit_wolf(R))):
        for q, w in zip(NIVEIS, carteiras_fronteira(H, mu, NIVEIS)):
            pesos[f"{nome}|{q}"] = w
    CLo, _ = cov_lete_original(R, rng)
    info["lete_original_autoval_neg"] = int((np.linalg.eigvalsh(CLo) < 0).sum())
    for q, w in zip(NIVEIS, carteiras_fronteira(CLo, mu, NIVEIS)):
        pesos[f"LETE original (sem look-ahead)|{q}"] = w
    CLc, inf = cov_lete_corrigida(R, K, NR, rng)
    info["lete_corrigida_autoval_neg_antes_psd"] = inf["autovalores_negativos"]
    for q, w in zip(NIVEIS, carteiras_fronteira(CLc, mu, NIVEIS)):
        pesos[f"LETE corrigida|{q}"] = w
    rede = rede_te_causal(R, K, NR, 0.05, rng)
    forca = rede["entrada"] + rede["saida"]
    n_per = max(10, int(FRACAO_PERIFERIA * len(univ)))
    perif = np.argsort(forca)[:n_per]
    w_sub = carteiras_fronteira(cov_ledoit_wolf(R[:, perif]), mu[perif], (0.0,))[0]
    w = np.zeros(len(univ))
    w[perif] = w_sub
    pesos["Periferia da rede TE causal|0.0"] = w
    pesos["1/N|0.0"] = np.ones(len(univ)) / len(univ)
    corr = np.corrcoef(R, rowvar=False)
    iu = np.triu_indices(len(univ), 1)
    info.update({"data_decisao": str(ret.index[h - 1].date()), "n_ativos": len(univ),
                 "densidade_rede_te": rede["densidade"], "forca_media_rede_te": float(forca.mean()),
                 "correlacao_media": float(corr[iu].mean()),
                 "mais_centrais": [univ[i] for i in np.argsort(-forca)[:5]]})
    np.savez(arq, h=h, passo=PASSO, univ=np.array(univ), nomes=np.array(list(pesos)), W=np.array([pesos[n] for n in pesos]),
             info=json.dumps(info))
    print(f"janela {k_jan:03d} ({info['data_decisao']}, {len(univ)} ativos) ok", flush=True)
    return arq


def main():
    os.makedirs(PASTA, exist_ok=True)
    _, ret, _, _ = carregar()
    hs = list(range(JANELA, len(ret), PASSO))
    tarefas = list(enumerate(hs))
    with Pool(NPROC) as p:
        for _ in p.imap_unordered(calcular_janela, tarefas):
            pass


if __name__ == "__main__":
    main()
