"""Etapa 5 (A): índices globais em fusos diferentes.

python etapa5_indices.py h1     -> rede de TE alinhada pelos fusos (janelas anuais) e comparação com a TE ingênua
python etapa5_indices.py h2     -> carteira de variância mínima dos 19 índices, MCS com perda semanal
"""
import os
import sys
import json
import numpy as np
import pandas as pd
from arch.bootstrap import MCS
from dados_base import RAIZ
from te_rapida import simbolizar_quantis, matriz_te_blas
from metodos import projetar_psd, para_correlacao, cov_amostral, cov_ledoit_wolf, cov_lete_corrigida, carteiras_fronteira

BLOCOS = {"A": ["^N225", "^HSI", "000001.SS", "^AXJO", "^KS11", "^TWII", "^BSESN", "^STI", "^JKSE"],
          "E": ["^FTSE", "^GDAXI", "^FCHI", "^IBEX", "^SSMI", "^AEX"],
          "M": ["^GSPC", "^GSPTSE", "^BVSP", "^MXX"]}
ORDEM = {"A": 0, "E": 1, "M": 2}
INDICES = [t for b in BLOCOS.values() for t in b]
BLOCO_DE = {t: b for b, ts in BLOCOS.items() for t in ts}
J, PASSO, NR, ALFA, CUSTO = 252, 63, 100, 0.05, 0.0010
REPS, BLOCO_SEM, NIVEL, SEMENTE = 5000, 4, 0.10, 20261203
DADOS = RAIZ / "dados" / "etapa5"
SAI = RAIZ / "resultados" / "etapa5"


def retornos_indices():
    ind = pd.read_csv(DADOS / "indices_globais.csv.gz", index_col=0, parse_dates=True)
    P = ind[[f"{t}|Close" for t in INDICES]]
    P.columns = INDICES
    dias = P["^GSPC"].dropna().index
    P = P.ffill().reindex(dias).ffill()                 # calendário do S&P 500; último fechamento disponível
    R = P.pct_change().iloc[1:]
    R = R.loc["2000-01-01":].dropna()
    return R


def antes(j, i):
    """Bloco da fonte j fecha antes do bloco do alvo i no mesmo dia."""
    return ORDEM[BLOCO_DE[INDICES[j]]] < ORDEM[BLOCO_DE[INDICES[i]]]


MASCARA_MESMO_DIA = np.array([[antes(j, i) for j in range(len(INDICES))] for i in range(len(INDICES))])


def te_alinhada(S, fontes=None):
    """TE[i, j]: fonte j -> alvo i, com a fonte no último fechamento anterior ao do alvo."""
    F = S if fontes is None else fontes
    lag = matriz_te_blas(S, "defasado", fontes=F)
    mesmo = matriz_te_blas(S, "contemporaneo", fontes=F)
    return np.where(MASCARA_MESMO_DIA, mesmo, lag), lag, mesmo


def significancia(S, rng, alinhada=True):
    TE = te_alinhada(S)[0] if alinhada else matriz_te_blas(S, "defasado")
    soma = np.zeros_like(TE)
    maiores = np.zeros_like(TE)
    T, N = S.shape
    for _ in range(NR):
        Sf = np.take_along_axis(S, np.argsort(rng.random((T, N)), axis=0), axis=0)
        X = te_alinhada(S, Sf)[0] if alinhada else matriz_te_blas(S, "defasado", fontes=Sf)
        soma += X
        maiores += X >= TE
    p = (maiores + 1) / (NR + 1)
    np.fill_diagonal(p, 1.0)
    return TE - soma / NR, p


def t_media(x, lags=1):
    import statsmodels.api as sm
    m = sm.OLS(np.asarray(x, float), np.ones(len(x))).fit(cov_type="HAC", cov_kwds={"maxlags": lags})
    return float(m.params[0]), float(m.tvalues[0]), float(m.pvalues[0])


def h1():
    R = retornos_indices()
    N = len(INDICES)
    off = ~np.eye(N, dtype=bool)
    hs = list(range(J, len(R) + 1, J))
    redes = {}
    linhas = []
    for w, h in enumerate(hs):
        S = simbolizar_quantis(R.iloc[h - J:h].values, 3)
        rng = np.random.default_rng(SEMENTE + w)
        ete_a, p_a = significancia(S, rng, True)
        ete_n, p_n = significancia(S, rng, False)
        redes[w] = {"E_al": p_a <= ALFA, "E_ing": p_n <= ALFA, "ete_al": ete_a}
        linhas.append({"janela": w, "fim": str(R.index[h - 1].date()),
                       "dens_alinhada": (p_a <= ALFA)[off].mean(), "dens_ingenua": (p_n <= ALFA)[off].mean()})
    df = pd.DataFrame(linhas)
    pers = []
    for w in range(len(hs) - 1):
        e0, e1 = redes[w]["E_al"][off], redes[w + 1]["E_al"][off]
        pers.append(e1[e0].mean() / e1.mean() if e0.sum() and e1.mean() else np.nan)
    df["persistencia_para_proxima"] = pers + [np.nan]
    # densidade por tipo de par (descritivo registrado)
    tipos = {}
    for i in range(N):
        for j in range(N):
            if i == j:
                continue
            bi, bj = BLOCO_DE[INDICES[i]], BLOCO_DE[INDICES[j]]
            tipos.setdefault(f"{bj}->{bi}", []).append((i, j))
    dens_tipo = {k: float(np.mean([[redes[w]["E_al"][i, j] for (i, j) in v] for w in redes])) for k, v in tipos.items()}
    ete_tipo = {k: float(np.mean([[redes[w]["ete_al"][i, j] for (i, j) in v] for w in redes])) for k, v in tipos.items()}
    exc, t_exc, p_exc = t_media(df["dens_alinhada"] - 0.05)
    mp, tp, pp = t_media(df["persistencia_para_proxima"].dropna() - 1)
    dif, t_dif, p_dif = t_media(df["dens_alinhada"] - df["dens_ingenua"])
    res = {"n_janelas": len(hs), "densidade_alinhada_media_%": 100 * df["dens_alinhada"].mean(),
           "excesso_pp": 100 * exc, "t_excesso": t_exc, "p_excesso_unilateral": p_exc / 2 if t_exc > 0 else 1 - p_exc / 2,
           "persistencia_media": 1 + mp, "t_persist": tp, "p_persist_unilateral": pp / 2 if tp > 0 else 1 - pp / 2,
           "densidade_ingenua_media_%": 100 * df["dens_ingenua"].mean(), "dif_alinhada_menos_ingenua_pp": 100 * dif,
           "t_dif": t_dif, "densidade_por_tipo_%": {k: 100 * v for k, v in sorted(dens_tipo.items())},
           "ete_media_por_tipo_bits": dict(sorted(ete_tipo.items()))}
    res["sucesso"] = bool(res["p_excesso_unilateral"] < 0.05 and res["p_persist_unilateral"] < 0.05)
    # rede média (para figura)
    media = np.mean([redes[w]["E_al"] for w in redes], axis=0)
    os.makedirs(SAI / "h1", exist_ok=True)
    df.to_csv(SAI / "h1" / "por_janela.csv", index=False)
    pd.DataFrame(media, index=INDICES, columns=INDICES).to_csv(SAI / "h1" / "frequencia_arestas_alvo_x_fonte.csv")
    json.dump(res, open(SAI / "h1" / "resumo.json", "w"), indent=1, ensure_ascii=False)
    print(json.dumps(res, indent=1, ensure_ascii=False))


# ---------------- H2: carteira ----------------

def cov_sincronizada(R):
    X = R - R.mean(0)
    T = len(X)
    G0 = X.T @ X / (T - 1)
    G1 = X[1:].T @ X[:-1] / (T - 1)                  # G1[i, j] = cov(i_t, j_{t-1})
    C, _ = projetar_psd(G0 + G1 + G1.T)
    return C


def cov_lete_alinhada(R, rng):
    S = simbolizar_quantis(R, 3)
    T, N = S.shape
    _, lag, mesmo = te_alinhada(S)
    sl = np.zeros_like(lag)
    sm_ = np.zeros_like(mesmo)
    for _ in range(NR):
        Sf = np.take_along_axis(S, np.argsort(rng.random((T, N)), axis=0), axis=0)
        _, l2, m2 = te_alinhada(S, Sf)
        sl += l2
        sm_ += m2
    ete_l = np.clip(lag - sl / NR, 0, None)
    ete_m = np.clip(mesmo - sm_ / NR, 0, None)
    I = 0.5 * (ete_m + ete_m.T)
    # termo defasado: fonte que fecha DEPOIS (j), ontem -> alvo que fecha ANTES (i), hoje
    L = np.where(MASCARA_MESMO_DIA.T, ete_l, 0.0)     # L[i, j] = TE(j_{t-1} -> i_t) quando i fecha antes de j
    I = I + L + L.T
    np.fill_diagonal(I, 0.0)
    r = np.sqrt(1 - np.exp(-2 * I * np.log(2))) * np.sign(para_correlacao(cov_sincronizada(R)))
    np.fill_diagonal(r, 1.0)
    r, _ = projetar_psd(r)
    r = para_correlacao(r)
    d = R.std(axis=0, ddof=1)
    return r * np.outer(d, d)


ESTIMADORES = ["Markowitz amostral", "Sincronizado", "Ledoit-Wolf", "LETE corrigida", "LETE alinhada", "1/N"]


def h2():
    import avaliar as av
    from etapa1 import teste_hac, holm
    R = retornos_indices()
    pasta = RAIZ / "saidas" / "etapa5" / "indices"
    os.makedirs(pasta, exist_ok=True)
    janelas = []
    for k, h in enumerate(range(J, len(R) - 1, PASSO)):
        X = R.iloc[h - J:h].values
        rng = np.random.default_rng(SEMENTE + k)
        covs = {"Markowitz amostral": cov_amostral(X), "Sincronizado": cov_sincronizada(X),
                "Ledoit-Wolf": cov_ledoit_wolf(X), "LETE corrigida": cov_lete_corrigida(X, 3, NR, rng)[0],
                "LETE alinhada": cov_lete_alinhada(X, rng)}
        W = [carteiras_fronteira(covs[n], X.mean(0), (0.0,))[0] for n in ESTIMADORES[:-1]]
        W.append(np.ones(len(INDICES)) / len(INDICES))
        janelas.append({"k": k, "h": h, "passo": PASSO, "fonte": "indices", "univ": INDICES,
                        "nomes": [f"{n}|0.0" for n in ESTIMADORES], "W": np.array(W), "info": {}})
    av.CUSTO = CUSTO
    diarios = pd.DataFrame({n: av.simular(janelas, R, f"{n}|0.0")[0] for n in ESTIMADORES})
    sem = (1 + diarios).groupby(np.arange(len(diarios)) // 5).prod() - 1
    sem = sem.iloc[:-1] if len(diarios) % 5 else sem            # descarta semana incompleta no fim
    perdas = sem ** 2
    mcs = MCS(perdas, size=NIVEL, reps=REPS, block_size=BLOCO_SEM, method="max", bootstrap="stationary", seed=SEMENTE)
    mcs.compute()
    pv = mcs.pvalues.iloc[:, 0].to_dict()
    tab = []
    for n in ESTIMADORES:
        riq = (1 + diarios[n]).cumprod()
        W = np.array([j["W"][ESTIMADORES.index(n)] for j in janelas])
        tab.append({"carteira": n, "vol_semanal_anualizada_%": 100 * sem[n].std() * np.sqrt(52),
                    "vol_diaria_anualizada_%": 100 * diarios[n].std() * np.sqrt(252),
                    "perda_semanal_media_x1e4": 1e4 * perdas[n].mean(),
                    "retorno_anual_%": 100 * (riq.iloc[-1] ** (252 / len(riq)) - 1),
                    "ativos_efetivos": float(np.mean(1 / (W ** 2).sum(1))),
                    "p_MCS": pv.get(n, np.nan), "no_MCS_10%": n in mcs.included})
    tab = pd.DataFrame(tab)
    comp = []
    for ref in ("LETE corrigida", "Sincronizado", "Markowitz amostral"):
        dm, t, p = teste_hac(perdas["LETE alinhada"] - perdas[ref], BLOCO_SEM)
        comp.append({"comparacao": f"LETE alinhada - {ref}", "dif_perda_x1e4": 1e4 * dm, "t_HAC": t, "p": p})
    dm, t, p = teste_hac(perdas["Sincronizado"] - perdas["Markowitz amostral"], BLOCO_SEM)
    comp.append({"comparacao": "Sincronizado - Markowitz amostral (exploratório)", "dif_perda_x1e4": 1e4 * dm,
                 "t_HAC": t, "p": p})
    comp = pd.DataFrame(comp)
    sucesso = bool(tab.set_index("carteira").loc["LETE alinhada", "no_MCS_10%"]
                   and not tab.set_index("carteira").loc["Markowitz amostral", "no_MCS_10%"])
    os.makedirs(SAI / "h2", exist_ok=True)
    tab.to_csv(SAI / "h2" / "metricas_mcs.csv", index=False)
    comp.to_csv(SAI / "h2" / "comparacoes_hac.csv", index=False)
    diarios.to_csv(SAI / "h2" / "retornos_diarios.csv.gz")
    json.dump({"sucesso": sucesso, "n_semanas": int(len(sem)), "n_janelas": len(janelas)},
              open(SAI / "h2" / "resumo.json", "w"), indent=1)
    pd.set_option("display.width", 250)
    print(tab.round(4).to_string(index=False))
    print(comp.round(4).to_string(index=False))
    print("sucesso:", sucesso, "semanas:", len(sem))


if __name__ == "__main__":
    {"h1": h1, "h2": h2}[sys.argv[1]]()
