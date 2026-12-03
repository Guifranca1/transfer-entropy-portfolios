"""Etapa 4, H2: índice de conectividade total de Diebold-Yilmaz (2012) como termômetro de crise.

10 grupos por agrupamento hierárquico (Ward) das séries padronizadas da janela; carteiras igualmente ponderadas;
VAR(1); decomposição generalizada (Pesaran-Shin) com horizonte 10. Mesmas datas e controles da Etapa 3.
Uso: python etapa4_dy.py calcular | avaliar
"""
import os
import sys
import glob
import json
import numpy as np
from multiprocessing import Pool
from scipy.cluster.hierarchy import linkage, fcluster
from dados_base import carregar, composicao, SAIDAS, RAIZ
from etapa3_sinais import universo_em

J, GRUPOS, HORIZ = 252, 10, 10
BASE = SAIDAS / "etapa3" / "sinais_j252"


def indice_dy(Y, H=HORIZ):
    """Conectividade total (%) de um VAR(1) com decomposição generalizada da variância."""
    X = np.column_stack([np.ones(len(Y) - 1), Y[:-1]])
    beta, *_ = np.linalg.lstsq(X, Y[1:], rcond=None)
    B = beta[1:].T
    E = Y[1:] - X @ beta
    S = E.T @ E / (len(E) - X.shape[1])
    n = len(S)
    num = np.zeros((n, n))
    den = np.zeros(n)
    Phi = np.eye(n)
    for _ in range(H):
        PS = Phi @ S
        num += PS ** 2 / np.diag(S)[None, :]
        den += np.diag(PS @ Phi.T)
        Phi = B @ Phi
    theta = num / den[:, None]
    theta = theta / theta.sum(axis=1, keepdims=True)
    return 100 * (theta.sum() - np.trace(theta)) / n


def tarefa(arq_base):
    base = json.load(open(arq_base))
    saidas = {v: SAIDAS / "etapa3" / f"sinais_j252_{v}" / os.path.basename(arq_base) for v in ("DY", "DYvol")}
    if all(a.exists() for a in saidas.values()):
        return
    global _AUX
    if "_AUX" not in globals():
        precos, ret, _, _ = carregar()
        _AUX = (precos, ret, composicao())
    precos, ret, comp = _AUX
    h = base["h"]
    univ = universo_em(h, ret, precos, comp, J)
    R = ret.iloc[h - J:h][univ].values
    Z = (R - R.mean(0)) / R.std(0)
    rotulos = fcluster(linkage(Z.T, method="ward"), GRUPOS, criterion="maxclust")
    G = np.column_stack([R[:, rotulos == g].mean(axis=1) for g in np.unique(rotulos)])
    for v, Y in (("DY", G), ("DYvol", np.abs(G))):
        out = dict(base)
        out["densidade_te"] = float(indice_dy(Y))       # mesmo campo usado pelos testes da Etapa 3
        out["n_grupos"] = int(G.shape[1])
        json.dump(out, open(saidas[v], "w"))


def avaliar():
    import etapa3_testes as e3
    import pandas as pd
    for v in ("DY", "DYvol"):
        saida = RAIZ / "resultados" / "etapa4" / f"h2_{v}"
        os.makedirs(saida, exist_ok=True)
        df, idx_ret, rf = e3.montar(f"252_{v}", "nivel")
        df.to_csv(saida / "sinais_e_alvos.csv")
        df[["D", "rho", "AR", "lrv21", "lrv63", "y_vol"]].corr().to_csv(saida / "correlacoes_sinais.csv")
        r1, coefs = e3.h1_volatilidade(df)
        coefs.to_csv(saida / "coeficientes_dentro_amostra.csv")
        tab, testes, _, _ = e3.h3_regra(df, idx_ret, rf)
        tab.to_csv(saida / "exploratorio_regra_protecao.csv")
        testes.to_csv(saida / "exploratorio_regra_protecao_testes.csv", index=False)
        json.dump(r1, open(saida / "resumo.json", "w"), indent=1, ensure_ascii=False)
        print(v, json.dumps(r1, ensure_ascii=False))
        print("corr com rho:", round(df[["D", "rho"]].corr().iloc[0, 1], 3), " D min/med/max:",
              df["D"].min().round(1), df["D"].median().round(1), df["D"].max().round(1))
        print(coefs.round(3).to_string())
        print(tab.round(3).to_string())


if __name__ == "__main__":
    if sys.argv[1] == "calcular":
        for v in ("DY", "DYvol"):
            os.makedirs(SAIDAS / "etapa3" / f"sinais_j252_{v}", exist_ok=True)
        with Pool(2) as p:
            list(p.imap_unordered(tarefa, sorted(glob.glob(str(BASE / "t_*.json")))))
    else:
        avaliar()
