"""Etapa 3: testes das hipóteses registradas (HIPOTESES_ETAPA3.md).

Uso: python etapa3_testes.py [janela_sinal=252] [variante=nivel|delta]
Saída: resultados/etapa3/j{J}_{variante}/
"""
import os
import sys
import glob
import json
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from sklearn.metrics import roc_auc_score
from dados_base import carregar, SAIDAS, RAIZ
from avaliar import bootstrap_dif_sharpe

OOS_INICIO = 60          # meses de histórico antes da primeira previsão
MIN_HIST_REGRA = 36
PERC_REGRA = 0.80
CUSTO = 0.0010
QUEDA = -0.10
REPS = 5000
SEMENTE = 20261202


def montar(janela, variante):
    arqs = sorted(glob.glob(str(SAIDAS / "etapa3" / f"sinais_j{janela}" / "t_*.json")))
    s = pd.DataFrame([json.load(open(a)) for a in arqs]).set_index("i").sort_index()
    if variante == "delta":
        s["densidade_te"] = s["densidade_te"].diff()
    _, _, idx_ret, rf = carregar()
    r = idx_ret["^SP500TR"].fillna(0).values
    T = len(r)
    linhas = []
    for i, row in s.iterrows():
        h = int(row["h"])
        d = {"i": i, "h": h, "data": row["data"], "D": row["densidade_te"],
             "rho": row["correlacao_media"], "AR": row["absorption_ratio"]}
        for n in (5, 21, 63):
            d[f"lrv{n}"] = np.log(r[h - n:h].std() * np.sqrt(252))
        d["y_vol"] = np.log(r[h:h + 21].std() * np.sqrt(252)) if h + 21 <= T else np.nan
        d["y_queda"] = float((np.cumprod(1 + r[h:h + 63]) - 1).min() <= QUEDA) if h + 63 <= T else np.nan
        linhas.append(d)
    return pd.DataFrame(linhas).set_index("i"), idx_ret, rf


def hac(y, X, lags=3):
    return sm.OLS(y, sm.add_constant(X)).fit(cov_type="HAC", cov_kwds={"maxlags": lags})


def h1_volatilidade(df):
    A = ["lrv5", "lrv21", "lrv63", "rho", "AR"]
    B = A + ["D"]
    d = df.dropna(subset=["y_vol", "D"])
    Z = d.copy()
    Z[B] = (Z[B] - Z[B].mean()) / Z[B].std()        # coeficientes em desvios-padrão
    ins = hac(Z["y_vol"], Z[B])
    prevA, prevB, real, datas = [], [], [], []
    idx = list(d.index)
    for k, i in enumerate(idx):
        if k < OOS_INICIO:
            continue
        treino = d.loc[idx[:k]]                       # alvo de j < i termina até h_i: sem look-ahead
        for cols, lista in ((A, prevA), (B, prevB)):
            m = sm.OLS(treino["y_vol"], sm.add_constant(treino[cols])).fit()
            lista.append(float(m.predict(sm.add_constant(d.loc[[i], cols], has_constant="add")).iloc[0]))
        real.append(d.loc[i, "y_vol"])
        datas.append(d.loc[i, "data"])
    pa, pb, y = map(np.array, (prevA, prevB, real))
    eA, eB = y - pa, y - pb
    f = eA ** 2 - (eB ** 2 - (pa - pb) ** 2)
    cw = sm.OLS(f, np.ones_like(f)).fit(cov_type="HAC", cov_kwds={"maxlags": 3})
    t_cw = float(cw.tvalues[0])
    res = {"n_dentro": int(len(d)), "coef_D_desvio_padrao": float(ins.params["D"]),
           "t_HAC_D": float(ins.tvalues["D"]), "p_HAC_D": float(ins.pvalues["D"]),
           "R2_dentro_B": float(ins.rsquared),
           "n_fora": int(len(y)), "inicio_fora": datas[0],
           "MSE_A": float(np.mean(eA ** 2)), "MSE_B": float(np.mean(eB ** 2)),
           "R2_fora_B_sobre_A": float(1 - np.mean(eB ** 2) / np.mean(eA ** 2)),
           "t_Clark_West": t_cw, "p_Clark_West_unilateral": float(1 - stats.norm.cdf(t_cw))}
    res["sucesso"] = bool(res["p_Clark_West_unilateral"] < 0.05 and res["R2_fora_B_sobre_A"] > 0)
    coefs = pd.DataFrame({"coef_dp": ins.params, "t_HAC": ins.tvalues, "p": ins.pvalues})
    return res, coefs


def _logit_prev(treino, teste, cols):
    X = sm.add_constant(treino[cols])
    try:
        m = sm.Logit(treino["y_queda"], X).fit(disp=0, maxiter=200)
    except Exception:
        m = sm.Logit(treino["y_queda"], X).fit_regularized(disp=0, alpha=1e-3)
    return float(m.predict(sm.add_constant(teste[cols], has_constant="add")).iloc[0])


def h2_quedas(df):
    A = ["lrv21", "rho", "AR"]
    B = A + ["D"]
    d = df.dropna(subset=["y_queda", "D"]).copy()
    d[B] = (d[B] - d[B].expanding().mean()) / d[B].expanding().std()   # padronização só com o passado
    d = d.dropna(subset=B)
    idx = list(d.index)
    pa, pb, y = [], [], []
    for k, i in enumerate(idx):
        if k < OOS_INICIO:
            continue
        treino = d.loc[idx[:max(k - 2, 0)]]       # evento de j termina em h_{j+3}: só j <= i-3
        if treino["y_queda"].nunique() < 2:
            continue
        pa.append(_logit_prev(treino, d.loc[[i]], A))
        pb.append(_logit_prev(treino, d.loc[[i]], B))
        y.append(d.loc[i, "y_queda"])
    pa, pb, y = map(np.array, (pa, pb, y))
    aucA, aucB = roc_auc_score(y, pa), roc_auc_score(y, pb)
    rng = np.random.default_rng(SEMENTE)
    n, bl = len(y), 3
    difs = []
    for _ in range(REPS):
        ini = rng.integers(0, n, int(np.ceil(n / bl)))
        ii = ((ini[:, None] + np.arange(bl)[None, :]) % n).ravel()[:n]
        if y[ii].min() == y[ii].max():
            continue
        difs.append(roc_auc_score(y[ii], pb[ii]) - roc_auc_score(y[ii], pa[ii]))
    difs = np.array(difs)
    # episódios: sequências de meses com evento
    ep = int(((y[1:] == 1) & (y[:-1] == 0)).sum() + (y[0] == 1))
    res = {"n_fora": int(n), "meses_com_evento": int(y.sum()), "episodios_fora": ep,
           "AUC_A": float(aucA), "AUC_B": float(aucB), "dif_AUC": float(aucB - aucA),
           "IC95_dif": [float(np.percentile(difs, 2.5)), float(np.percentile(difs, 97.5))],
           "p_unilateral": float((difs <= 0).mean())}
    res["sucesso"] = bool(res["dif_AUC"] > 0 and res["p_unilateral"] < 0.05)
    return res


def h3_regra(df, idx_ret, rf):
    r = idx_ret["^SP500TR"].fillna(0)
    rfa = rf.reindex(r.index).fillna(0)
    h_ini = int(df["h"].iloc[OOS_INICIO])
    hs = list(df["h"]) + [len(r)]
    series = {}
    trocas = {}
    for nome, col in (("TE (densidade)", "D"), ("Volatilidade 21d", "lrv21"),
                      ("Correlação média", "rho"), ("Absorption ratio", "AR")):
        x = df[col].values
        out = r.copy() * 0
        estado_ant, n_tr, dias_tb = 0, 0, 0
        for k in range(OOS_INICIO, len(df)):
            hist = x[:k + 1][~np.isnan(x[:k + 1])]
            fora = len(hist) >= MIN_HIST_REGRA and x[k] > np.quantile(hist, PERC_REGRA)
            a, b = hs[k], hs[k + 1]
            seg = (rfa.iloc[a:b] if fora else r.iloc[a:b]).copy()
            dias_tb += (b - a) if fora else 0
            if int(fora) != estado_ant and k > OOS_INICIO:
                seg.iloc[0] -= CUSTO
                n_tr += 1
            estado_ant = int(fora)
            out.iloc[a:b] = seg.values
        series[nome] = out.iloc[h_ini:]
        trocas[nome] = (n_tr, 100 * dias_tb / (len(r) - h_ini))
    series["Comprar e manter S&P 500 TR"] = r.iloc[h_ini:]
    S = pd.DataFrame(series)
    exc = S.sub(rfa.iloc[h_ini:], axis=0)
    tab = []
    for c in S.columns:
        riq = (1 + S[c]).cumprod()
        tab.append({"estrategia": c, "Sharpe": exc[c].mean() / exc[c].std() * np.sqrt(252),
                    "retorno_anual_%": 100 * (riq.iloc[-1] ** (252 / len(riq)) - 1),
                    "vol_anual_%": 100 * S[c].std() * np.sqrt(252),
                    "max_drawdown_%": 100 * (riq / riq.cummax() - 1).min(),
                    "trocas": trocas.get(c, (0, 0.0))[0],
                    "fracao_em_tbill_%": trocas.get(c, (0, 0.0))[1]})
    tab = pd.DataFrame(tab).set_index("estrategia")
    testes = []
    for ref in ("Comprar e manter S&P 500 TR", "Volatilidade 21d"):
        for c in S.columns:
            if c == ref:
                continue
            obs, ic, p = bootstrap_dif_sharpe(exc[c].values, exc[ref].values, B=REPS, bloco=21, semente=SEMENTE)
            testes.append({"estrategia": c, "referencia": ref, "dif_Sharpe": obs, "IC95_inf": ic[0],
                           "IC95_sup": ic[1], "p_bilateral": p})
    testes = pd.DataFrame(testes)
    t_bh = testes[(testes.estrategia == "TE (densidade)") & (testes.referencia == "Comprar e manter S&P 500 TR")].iloc[0]
    sucesso = bool(t_bh.dif_Sharpe > 0 and t_bh.p_bilateral < 0.05
                   and tab.loc["TE (densidade)", "Sharpe"] >= tab.loc["Volatilidade 21d", "Sharpe"])
    return tab, testes, S, sucesso


def main():
    janela = int(sys.argv[1]) if len(sys.argv) > 1 else 252
    variante = sys.argv[2] if len(sys.argv) > 2 else "nivel"
    saida = RAIZ / "resultados" / "etapa3" / f"j{janela}_{variante}"
    os.makedirs(saida, exist_ok=True)
    df, idx_ret, rf = montar(janela, variante)
    df.to_csv(saida / "sinais_e_alvos.csv")
    corr = df[["D", "rho", "AR", "lrv21", "lrv63", "y_vol"]].corr()
    corr.to_csv(saida / "correlacoes_sinais.csv")
    r1, coefs = h1_volatilidade(df)
    coefs.to_csv(saida / "h1_coeficientes_dentro_amostra.csv")
    r2 = h2_quedas(df)
    tab, testes, S, suc3 = h3_regra(df, idx_ret, rf)
    tab.to_csv(saida / "h3_estrategias.csv")
    testes.to_csv(saida / "h3_testes_sharpe.csv", index=False)
    S.to_csv(saida / "h3_retornos_diarios.csv.gz")
    res = {"janela": janela, "variante": variante, "H1": r1, "H2": r2, "H3_sucesso": suc3}
    json.dump(res, open(saida / "resumo.json", "w"), indent=1, ensure_ascii=False)
    pd.set_option("display.width", 220)
    print(json.dumps(res, indent=1, ensure_ascii=False))
    print(corr.round(2))
    print(coefs.round(3))
    print(tab.round(3))
    print(testes.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
