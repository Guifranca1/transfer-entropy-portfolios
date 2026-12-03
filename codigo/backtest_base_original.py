"""Backtest corrigido (walk-forward) aplicado à BASE ORIGINAL do TCC (166 empresas, 2000-2021).

Mesmos métodos e parâmetros de backtest.py; a diferença é o universo, que é fixo (as empresas da base original,
todas com preço de 2000 a 2021, ou seja, com viés de sobrevivência). Serve para mostrar que a conclusão
não depende da base reconstruída.
Uso: python codigo/backtest_base_original.py [k=3] [NR=100] [n_processos=2] [passo=63]
"""
import os
import sys
import json
import numpy as np
from multiprocessing import Pool
from dados_base import SAIDAS
from base_original import carregar_base_original
from metodos import (cov_amostral, cov_ledoit_wolf, cov_lete_original, cov_lete_corrigida,
                     rede_te_causal, carteiras_fronteira)

JANELA = 252
NIVEIS = (0.0, 0.25, 0.5)
FRACAO_PERIFERIA = 0.2
K = int(sys.argv[1]) if len(sys.argv) > 1 else 3
NR = int(sys.argv[2]) if len(sys.argv) > 2 else 100
NPROC = int(sys.argv[3]) if len(sys.argv) > 3 else 2
PASSO = int(sys.argv[4]) if len(sys.argv) > 4 else 63
PASTA = str(SAIDAS / f"original_k{K}_nr{NR}_passo{PASSO}")


def calcular(args):
    k_jan, h = args
    arq = f"{PASTA}/janela_{k_jan:03d}.npz"
    if os.path.exists(arq):
        return
    ret = carregar_base_original()
    univ = list(ret.columns)
    R = ret.iloc[h - JANELA:h].values
    mu = R.mean(0)
    rng = np.random.default_rng(1000 + k_jan)
    pesos = {}
    for nome, H in (("Markowitz amostral", cov_amostral(R)), ("Ledoit-Wolf", cov_ledoit_wolf(R))):
        for q, w in zip(NIVEIS, carteiras_fronteira(H, mu, NIVEIS)):
            pesos[f"{nome}|{q}"] = w
    for q, w in zip(NIVEIS, carteiras_fronteira(cov_lete_original(R, rng)[0], mu, NIVEIS)):
        pesos[f"LETE original (sem look-ahead)|{q}"] = w
    for q, w in zip(NIVEIS, carteiras_fronteira(cov_lete_corrigida(R, K, NR, rng)[0], mu, NIVEIS)):
        pesos[f"LETE corrigida|{q}"] = w
    rede = rede_te_causal(R, K, NR, 0.05, rng)
    forca = rede["entrada"] + rede["saida"]
    perif = np.argsort(forca)[:max(10, int(FRACAO_PERIFERIA * len(univ)))]
    w = np.zeros(len(univ))
    w[perif] = carteiras_fronteira(cov_ledoit_wolf(R[:, perif]), mu[perif], (0.0,))[0]
    pesos["Periferia da rede TE causal|0.0"] = w
    pesos["1/N|0.0"] = np.ones(len(univ)) / len(univ)
    iu = np.triu_indices(len(univ), 1)
    info = {"data_decisao": str(ret.index[h - 1].date()), "n_ativos": len(univ),
            "densidade_rede_te": rede["densidade"], "correlacao_media": float(np.corrcoef(R, rowvar=False)[iu].mean())}
    np.savez(arq, h=h, passo=PASSO, fonte="original", univ=np.array(univ), nomes=np.array(list(pesos)),
             W=np.array([pesos[n] for n in pesos]), info=json.dumps(info))
    print(f"janela {k_jan:03d} ({info['data_decisao']}) ok", flush=True)


if __name__ == "__main__":
    os.makedirs(PASTA, exist_ok=True)
    n = len(carregar_base_original())
    with Pool(NPROC) as p:
        list(p.imap_unordered(calcular, list(enumerate(range(JANELA, n, PASSO)))))
