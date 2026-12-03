"""Etapa 5 (B): ações da B3.

python etapa5_b3.py h3   -> persistência das redes (TE em tercis, Granger, Granger + Ibovespa), 20 ações por par de anos
python etapa5_b3.py h4   -> carteiras de variância mínima (desenho da Etapa 1), MCS com perda diária
"""
import os
import sys
import json
import numpy as np
import pandas as pd
from arch.bootstrap import MCS
from dados_base import RAIZ
from te_medidas import medida
from redes_condicionadas import granger_bivariado, granger_mercado
from metodos import (cov_amostral, cov_ledoit_wolf, cov_ledoit_wolf_nao_linear, cov_lete_original,
                     cov_lete_corrigida, carteiras_fronteira)

J, PASSO, CUSTO, SEMENTE = 252, 63, 0.0010, 20261203
N_H3, NR_H3, NR_H4, K = 20, 39, 100, 3
LIMIAR_ERRO = float(os.environ.get("LIMIAR_ERRO", "0.50"))
REPS, BLOCO, NIVEL = 5000, 21, 0.10
DADOS = RAIZ / "dados" / "etapa5"
SAI = RAIZ / "resultados" / "etapa5"


def carregar_b3():
    P = pd.read_csv(DADOS / "precos_b3.csv.gz", index_col=0, parse_dates=True).dropna(how="all")
    R = P.pct_change(fill_method=None).iloc[1:]
    ind = pd.read_csv(DADOS / "indices_globais.csv.gz", index_col=0, parse_dates=True)
    ibov = ind["^BVSP|Close"].reindex(P.index).ffill().pct_change().iloc[1:].fillna(0)
    return R, ibov


def elegiveis(R, h):
    jan = R.iloc[h - J:h]
    ok = []
    for t in R.columns:
        x = jan[t]
        if x.isna().any() or (x == 0).mean() > 0.20 or x.std() * np.sqrt(252) < 0.05 or x.abs().max() > 0.50:
            continue
        ok.append(t)
    return ok


def t_media(x, lags=1):
    import statsmodels.api as sm
    m = sm.OLS(np.asarray(x, float), np.ones(len(x))).fit(cov_type="HAC", cov_kwds={"maxlags": lags})
    return float(m.params[0]), float(m.tvalues[0]), float(m.pvalues[0])


def h3():
    from etapa1 import holm
    R, ibov = carregar_b3()
    hs = list(range(J, len(R) + 1, J))
    off = ~np.eye(N_H3, dtype=bool)
    linhas = []
    for w in range(len(hs) - 1):
        comuns = sorted(set(elegiveis(R, hs[w])) & set(elegiveis(R, hs[w + 1])))
        if len(comuns) < N_H3:
            continue
        acoes = sorted(np.random.default_rng(SEMENTE + w).choice(comuns, N_H3, replace=False))
        E = {}
        for lado, h in enumerate((hs[w], hs[w + 1])):
            X = R.iloc[h - J:h][acoes].values
            m = ibov.iloc[h - J:h].values
            _, _, p = medida(X, "M0", NR_H3, np.random.default_rng(SEMENTE + 100 * w + lado))
            E[("M0", lado)] = p <= 0.05
            E[("G1", lado)] = granger_bivariado(X)
            E[("G2", lado)] = granger_mercado(X, m)
        for g in ("M0", "G1", "G2"):
            e0, e1 = E[(g, 0)][off], E[(g, 1)][off]
            linhas.append({"par": w, "inicio": str(R.index[hs[w] - J].date()), "n_comuns": len(comuns), "metodo": g,
                           "dens_w": e0.mean(), "dens_w1": e1.mean(),
                           "persistencia": e1[e0].mean() / e1.mean() if e0.sum() and e1.mean() else np.nan,
                           "repetidas": int((e0 & e1).sum()), "arestas_w": int(e0.sum())})
    df = pd.DataFrame(linhas)
    tab = []
    for g in ("M0", "G1", "G2"):
        d = df[df.metodo == g]
        mp, tp, pp = t_media(d["persistencia"].dropna() - 1)
        tab.append({"metodo": g, "n_pares": len(d), "densidade_%": 100 * d[["dens_w", "dens_w1"]].values.mean(),
                    "persistencia_media": 1 + mp, "t": tp, "p_unilateral": pp / 2 if tp > 0 else 1 - pp / 2,
                    "repetidas": int(d.repetidas.sum()), "arestas": int(d.arestas_w.sum())})
    tab = pd.DataFrame(tab)
    tab["p_Holm"] = holm(tab["p_unilateral"].values)
    tab["passa_H3"] = (tab["p_Holm"] < 0.05) & (tab["persistencia_media"] > 1)
    os.makedirs(SAI / "h3", exist_ok=True)
    df.to_csv(SAI / "h3" / "por_par_de_janelas.csv", index=False)
    tab.to_csv(SAI / "h3" / "resumo.csv", index=False)
    pd.set_option("display.width", 250)
    print(tab.round(4).to_string(index=False))


NOMES = ["Markowitz amostral", "Ledoit-Wolf", "Ledoit-Wolf não linear", "LETE original (sem look-ahead)",
         "LETE corrigida", "1/N"]


def h4():
    import avaliar as av
    R, _ = carregar_b3()
    janelas = []
    for k, h in enumerate(range(J, len(R) - 1, PASSO)):
        univ = elegiveis(R, h)
        X = R.iloc[h - J:h][univ].values
        mu = X.mean(0)
        rng = np.random.default_rng(SEMENTE + k)
        covs = [cov_amostral(X), cov_ledoit_wolf(X), cov_ledoit_wolf_nao_linear(X), cov_lete_original(X, rng)[0],
                cov_lete_corrigida(X, K, NR_H4, rng)[0]]
        W = [carteiras_fronteira(C, mu, (0.0,))[0] for C in covs] + [np.ones(len(univ)) / len(univ)]
        janelas.append({"k": k, "h": h, "passo": PASSO, "fonte": "b3", "univ": univ,
                        "nomes": [f"{n}|0.0" for n in NOMES], "W": np.array(W), "info": {"n": len(univ)}})
    av.CUSTO = CUSTO
    Rz = R.mask(R.abs() > LIMIAR_ERRO, 0.0).fillna(0.0)        # adendo 2: erros de preço na simulação
    diarios = pd.DataFrame({n: av.simular(janelas, Rz, f"{n}|0.0")[0] for n in NOMES})
    perdas = diarios ** 2
    mcs = MCS(perdas, size=NIVEL, reps=REPS, block_size=BLOCO, method="max", bootstrap="stationary", seed=SEMENTE)
    mcs.compute()
    pv = mcs.pvalues.iloc[:, 0].to_dict()
    tab = []
    for i, n in enumerate(NOMES):
        riq = (1 + diarios[n]).cumprod()
        W = [j["W"][i] for j in janelas]
        tab.append({"carteira": n, "vol_anual_%": 100 * diarios[n].std() * np.sqrt(252),
                    "perda_media_x1e6": 1e6 * perdas[n].mean(),
                    "retorno_anual_%_sem_desconto_CDI": 100 * (riq.iloc[-1] ** (252 / len(riq)) - 1),
                    "max_drawdown_%": 100 * (riq / riq.cummax() - 1).min(),
                    "ativos_efetivos": float(np.mean([1 / (w ** 2).sum() for w in W])),
                    "p_MCS": pv.get(n, np.nan), "no_MCS_10%": n in mcs.included})
    tab = pd.DataFrame(tab).set_index("carteira")
    sucesso = bool((tab.loc["LETE original (sem look-ahead)", "no_MCS_10%"] or tab.loc["LETE corrigida", "no_MCS_10%"])
                   and not tab.loc["Markowitz amostral", "no_MCS_10%"])
    sub = "h4" if LIMIAR_ERRO == 0.50 else f"h4_limiar{int(100 * LIMIAR_ERRO)}"
    os.makedirs(SAI / sub, exist_ok=True)
    tab.to_csv(SAI / sub / "metricas_mcs.csv")
    diarios.to_csv(SAI / sub / "retornos_diarios.csv.gz")
    n_univ = [j["info"]["n"] for j in janelas]
    json.dump({"sucesso": sucesso, "n_janelas": len(janelas), "n_dias": len(diarios),
               "universo_min_mediana_max": [int(min(n_univ)), int(np.median(n_univ)), int(max(n_univ))],
               "inicio": str(diarios.index[0].date())}, open(SAI / sub / "resumo.json", "w"), indent=1)
    pd.set_option("display.width", 250)
    print(tab.round(4).to_string())
    print("sucesso:", sucesso, "universo:", min(n_univ), int(np.median(n_univ)), max(n_univ))


if __name__ == "__main__":
    {"h3": h3, "h4": h4}[sys.argv[1]]()
