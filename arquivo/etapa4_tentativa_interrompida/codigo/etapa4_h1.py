"""Etapa 4, H1: densidade e persistência das arestas com métodos condicionais (mesma amostra da Etapa 2).

Uso: python etapa4_h1.py calcular | avaliar
"""
import os
import sys
import json
import numpy as np
import pandas as pd
from multiprocessing import Pool
from dados_base import carregar, SAIDAS, RAIZ
from etapa2_h1 import PASTA as PASTA_E2, J, N_AMOSTRA, SEMENTE, t_media
from te_condicional import te_condicional_mercado, rede_mte_gaussiana, pcmci, granger_par_a_par, granger_condicional

NR = 39
PASTA = SAIDAS / "etapa4" / "h1"
METODOS = ["C0", "C1", "C2", "C3", "C4", "C5"]
NOMES = {"C0": "TE par a par (tercis)", "C1": "TE condicional ao mercado (tercis)",
         "C2": "TE multivariada gaussiana (IDTxl)", "C3": "PCMCI (ParCorr)", "C4": "Granger par a par",
         "C5": "Granger condicional (VAR)"}


def tarefa(args):
    plano, lado = args
    arq = PASTA / f"par{plano['par']:02d}_{lado}.npz"
    if arq.exists():
        return
    global _D
    if "_D" not in globals():
        _, ret, idx, _ = carregar()
        _D = (ret, idx["^SP500TR"].fillna(0))
    ret, mk = _D
    h = plano["h"][lado]
    R = ret.iloc[h - J:h][plano["acoes"]].values
    m = mk.reindex(ret.index[h - J:h]).fillna(0).values
    rng = np.random.default_rng(SEMENTE + 500 + 10 * plano["par"] + lado)
    _, p1 = te_condicional_mercado(R, m, NR, rng)
    A2, _ = rede_mte_gaussiana(R, m, NR, rng)
    np.savez(arq, C1=p1 <= 0.05, C2=A2 > 0, C3=pcmci(R, m) <= 0.05, C4=granger_par_a_par(R) <= 0.05,
             C5=granger_condicional(R, m) <= 0.05,
             C0=np.load(PASTA_E2 / f"par{plano['par']:02d}_{lado}.npz")["M0_p"] <= 0.05)
    print(f"par {plano['par']:02d} lado {lado} ok", flush=True)


def avaliar():
    pl = json.load(open(PASTA_E2 / "planos.json"))
    off = ~np.eye(N_AMOSTRA, dtype=bool)
    linhas = []
    for x in pl:
        z = [np.load(PASTA / f"par{x['par']:02d}_{l}.npz") for l in (0, 1)]
        for m in METODOS:
            e0, e1 = z[0][m][off], z[1][m][off]
            d1 = e1.mean()
            linhas.append({"par": x["par"], "metodo": m, "dens": 0.5 * (e0.mean() + d1),
                           "persistencia": e1[e0].mean() / d1 if e0.sum() and d1 else np.nan,
                           "arestas_w": int(e0.sum()), "repetidas": int((e0 & e1).sum())})
    df = pd.DataFrame(linhas)
    saida = RAIZ / "resultados" / "etapa4" / "h1"
    os.makedirs(saida, exist_ok=True)
    df.to_csv(saida / "por_par_de_janelas.csv", index=False)
    piv = df.pivot(index="par", columns="metodo", values="dens")
    tab = []
    for m in METODOS:
        d = df[df.metodo == m]
        dm, _, _ = t_media(d["dens"])
        per = d["persistencia"].dropna()
        pm, tp, pp = t_media(per - 1)
        tab.append({"metodo": m, "nome": NOMES[m], "densidade_media_%": 100 * dm, "persistencia_media": 1 + pm,
                    "n_pares_com_persistencia": len(per), "t_persist": tp,
                    "p_persist_unilateral": pp / 2 if tp > 0 else 1 - pp / 2,
                    "repetidas_total": int(d["repetidas"].sum()), "arestas_total": int(d["arestas_w"].sum())})
    tab = pd.DataFrame(tab)
    cond = tab.metodo.isin(["C1", "C2", "C3", "C5"])
    from etapa1 import holm
    tab.loc[cond, "p_persist_Holm"] = holm(tab.loc[cond, "p_persist_unilateral"].values)
    tab["passa_H1"] = cond & (tab["p_persist_Holm"] < 0.05) & (tab["persistencia_media"] > 1)
    comp = []
    for a, b in (("C1", "C0"), ("C5", "C4"), ("C2", "C4"), ("C3", "C4")):
        dm, t, p = t_media(piv[a] - piv[b])
        comp.append({"condicional": a, "par_a_par": b, "dif_densidade_pp": 100 * dm, "t": t, "p_bilateral": p})
    comp = pd.DataFrame(comp)
    tab.to_csv(saida / "h1_resumo.csv", index=False)
    comp.to_csv(saida / "h1_condicionar_reduz_densidade.csv", index=False)
    pd.set_option("display.width", 250)
    print(tab.round(4).to_string(index=False))
    print(comp.round(4).to_string(index=False))


if __name__ == "__main__":
    if sys.argv[1] == "calcular":
        os.makedirs(PASTA, exist_ok=True)
        pl = json.load(open(PASTA_E2 / "planos.json"))
        with Pool(2) as p:
            list(p.imap_unordered(tarefa, [(x, l) for x in pl for l in (0, 1)]))
    else:
        avaliar()
