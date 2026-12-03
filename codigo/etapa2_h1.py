"""Etapa 2, H1: densidade em excesso e persistência das arestas para as medidas M0-M4.

Pares de janelas anuais consecutivas, sem sobreposição; 30 ações elegíveis nas duas janelas, as mesmas para todas as medidas.
Uso: python etapa2_h1.py calcular [n_processos=2]   |   python etapa2_h1.py avaliar
"""
import os
import sys
import json
import numpy as np
import pandas as pd
import statsmodels.api as sm
from multiprocessing import Pool
from dados_base import carregar, composicao, SAIDAS, RAIZ
from etapa3_sinais import universo_em
from te_medidas import medida, medida_condicional

J, N_AMOSTRA, NR, SEMENTE = 252, 30, 39, 20261202
MEDIDAS = ["M0", "M1", "M2", "M3", "M4"]
NOMES = {"M0": "Retornos em tercis (referência)", "M1": "Volatilidade |r| em tercis", "M2": "Ordinal (m=3)",
         "M3": "Rényi (alfa=0,5)", "M4": "Kraskov (JIDT)"}
PASTA = SAIDAS / "etapa2" / "h1"


def planos():
    precos, ret, _, _ = carregar()
    comp = composicao()
    hs = list(range(J, len(ret) + 1, J))
    out = []
    for w in range(len(hs) - 1):
        a = universo_em(hs[w], ret, precos, comp, J)
        b = universo_em(hs[w + 1], ret, precos, comp, J)
        comuns = sorted(set(a) & set(b))
        amostra = sorted(np.random.default_rng(SEMENTE + w).choice(comuns, N_AMOSTRA, replace=False))
        out.append({"par": w, "h": [int(hs[w]), int(hs[w + 1])], "datas": [str(ret.index[hs[w] - 1].date()),
                    str(ret.index[hs[w + 1] - 1].date())], "acoes": list(amostra)})
    return out


def tarefa(args):
    plano, lado = args
    arq = PASTA / f"par{plano['par']:02d}_{lado}.npz"
    if arq.exists():
        return
    global _RET
    if "_RET" not in globals():
        _RET = carregar()[1]
    h = plano["h"][lado]
    R = _RET.iloc[h - J:h][plano["acoes"]].values
    res = {}
    for k, m in enumerate(MEDIDAS):
        TE, ETE, p = medida(R, m, NR, np.random.default_rng(SEMENTE + 100 * plano["par"] + 10 * lado + k))
        res[f"{m}_p"], res[f"{m}_ete"] = p, ETE
    np.savez(arq, **res)
    print(f"par {plano['par']:02d} lado {lado} ok", flush=True)


def calcular(nproc):
    os.makedirs(PASTA, exist_ok=True)
    arqp = PASTA / "planos.json"
    if not arqp.exists():
        json.dump(planos(), open(arqp, "w"), indent=1)
    pl = json.load(open(arqp))
    with Pool(nproc) as p:
        list(p.imap_unordered(tarefa, [(x, l) for x in pl for l in (0, 1)]))


def t_media(x, lags=1):
    m = sm.OLS(np.asarray(x), np.ones(len(x))).fit(cov_type="HAC", cov_kwds={"maxlags": lags})
    return float(m.params[0]), float(m.tvalues[0]), float(m.pvalues[0])


def avaliar():
    pl = json.load(open(PASTA / "planos.json"))
    off = ~np.eye(N_AMOSTRA, dtype=bool)
    linhas = []
    for x in pl:
        z = [np.load(PASTA / f"par{x['par']:02d}_{l}.npz") for l in (0, 1)]
        for m in MEDIDAS:
            e0, e1 = z[0][f"{m}_p"][off] <= 0.05, z[1][f"{m}_p"][off] <= 0.05
            d0, d1 = e0.mean(), e1.mean()
            pers = (e1[e0].mean() / d1) if e0.sum() > 0 and d1 > 0 else np.nan
            linhas.append({"par": x["par"], "data_fim_w": x["datas"][0], "medida": m, "dens_w": d0, "dens_w1": d1,
                           "excesso": 0.5 * (d0 + d1) - 0.05, "persistencia": pers,
                           "arestas_w": int(e0.sum()), "repetidas": int((e0 & e1).sum())})
    df = pd.DataFrame(linhas)
    saida = RAIZ / "resultados" / "etapa2" / "h1"
    os.makedirs(saida, exist_ok=True)
    df.to_csv(saida / "por_par_de_janelas.csv", index=False)
    piv = df.pivot(index="par", columns="medida", values="excesso")
    tab = []
    for m in MEDIDAS:
        exc, t_exc, p_exc = t_media(piv[m])
        per = df[df.medida == m]["persistencia"].dropna()
        mp, tp, pp = t_media(per - 1)
        lin = {"medida": m, "nome": NOMES[m], "excesso_medio_pp": 100 * exc, "t_excesso": t_exc,
               "persistencia_media": 1 + mp, "t_persist": tp, "p_persist_unilateral": pp / 2 if tp > 0 else 1 - pp / 2,
               "arestas_repetidas_total": int(df[df.medida == m]["repetidas"].sum()),
               "arestas_total": int(df[df.medida == m]["arestas_w"].sum())}
        if m != "M0":
            dm, td, pd_ = t_media(piv[m] - piv["M0"])
            lin.update({"dif_excesso_vs_M0_pp": 100 * dm, "t_dif": td,
                        "p_dif_unilateral": pd_ / 2 if td > 0 else 1 - pd_ / 2})
        tab.append(lin)
    tab = pd.DataFrame(tab)
    alt = tab["medida"] != "M0"
    ps = tab.loc[alt, "p_dif_unilateral"].values
    ordem = np.argsort(ps)
    holm = np.empty_like(ps)
    acum = 0
    for r, i in enumerate(ordem):
        acum = max(acum, min(1, (len(ps) - r) * ps[i]))
        holm[i] = acum
    tab.loc[alt, "p_dif_Holm"] = holm
    tab["passa_H1"] = alt & (tab["p_dif_Holm"] < 0.05) & (tab["p_persist_unilateral"] < 0.05) & (tab["persistencia_media"] > 1)
    tab.to_csv(saida / "h1_resumo.csv", index=False)
    pd.set_option("display.width", 250)
    print(tab.round(4).to_string(index=False))


def tarefa_cond(args):
    """Exploratório: M0, M1 e M3 com permutação condicional ao passado do alvo."""
    plano, lado = args
    arq = PASTA / f"par{plano['par']:02d}_{lado}_cond.npz"
    if arq.exists():
        return
    global _RET
    if "_RET" not in globals():
        _RET = carregar()[1]
    h = plano["h"][lado]
    R = _RET.iloc[h - J:h][plano["acoes"]].values
    res = {}
    for k, m in enumerate(("M0", "M1", "M3")):
        _, ETE, p = medida_condicional(R, m, NR, np.random.default_rng(SEMENTE + 7 + 100 * plano["par"] + 10 * lado + k))
        res[f"{m}c_p"], res[f"{m}c_ete"] = p, ETE
    np.savez(arq, **res)


def avaliar_cond():
    pl = json.load(open(PASTA / "planos.json"))
    with Pool(2) as p:
        list(p.imap_unordered(tarefa_cond, [(x, l) for x in pl for l in (0, 1)]))
    off = ~np.eye(N_AMOSTRA, dtype=bool)
    linhas = []
    for x in pl:
        z = [np.load(PASTA / f"par{x['par']:02d}_{l}_cond.npz") for l in (0, 1)]
        for m in ("M0c", "M1c", "M3c"):
            e0, e1 = z[0][f"{m}_p"][off] <= 0.05, z[1][f"{m}_p"][off] <= 0.05
            d1 = e1.mean()
            linhas.append({"par": x["par"], "medida": m, "excesso": 0.5 * (e0.mean() + d1) - 0.05,
                           "persistencia": e1[e0].mean() / d1 if e0.sum() and d1 else np.nan})
    df = pd.DataFrame(linhas)
    tab = []
    for m in ("M0c", "M1c", "M3c"):
        d = df[df.medida == m]
        e, te, _ = t_media(d["excesso"])
        pm, tp, pp = t_media(d["persistencia"].dropna() - 1)
        tab.append({"medida": m, "excesso_medio_pp": 100 * e, "t_excesso": te, "persistencia_media": 1 + pm,
                    "t_persist": tp, "p_persist_unilateral": pp / 2 if tp > 0 else 1 - pp / 2})
    tab = pd.DataFrame(tab)
    saida = RAIZ / "resultados" / "etapa2" / "h1"
    df.to_csv(saida / "exploratorio_permutacao_condicional_por_par.csv", index=False)
    tab.to_csv(saida / "exploratorio_permutacao_condicional.csv", index=False)
    print(tab.round(4).to_string(index=False))


if __name__ == "__main__":
    if sys.argv[1] == "calcular":
        calcular(int(sys.argv[2]) if len(sys.argv) > 2 else 2)
    elif sys.argv[1] == "condicional":
        avaliar_cond()
    else:
        avaliar()
