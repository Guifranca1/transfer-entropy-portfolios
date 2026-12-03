"""Etapa 1 do roteiro: risco fora da amostra e testes para muitas estratégias.

Hipóteses registradas antes da execução em HIPOTESES_ETAPA1.md.
Uso:
  python codigo/etapa1.py pesos <pasta_janelas>      # calcula LW não linear, RMT e HRP em cada janela
  python codigo/etapa1.py avaliar <pasta_janelas> <saida>
"""
import os
import sys
import glob
import json
import numpy as np
import pandas as pd
from scipy import stats
from arch.bootstrap import MCS, SPA

from dados_base import carregar, RAIZ
from metodos import cov_ledoit_wolf_nao_linear, cov_rmt_corte, pesos_hrp, carteiras_fronteira
import avaliar

JANELA = 252
REPS, BLOCO, NIVEL_MCS, SEMENTE = 5000, 21, 0.10, 20261202
REF = "Markowitz amostral"
GMV = ["Markowitz amostral", "Ledoit-Wolf", "Ledoit-Wolf não linear", "Limpeza RMT", "HRP",
       "LETE original (sem look-ahead)", "LETE corrigida", "Periferia da rede TE causal", "1/N"]
NOVOS = ["Ledoit-Wolf não linear", "Limpeza RMT", "HRP"]


def retornos_da_fonte(fonte):
    if fonte == "original":
        from base_original import carregar_base_original
        return carregar_base_original()
    return carregar()[1]


def calcular_pesos(pasta):
    destino = pasta.rstrip("/") + "_etapa1"
    os.makedirs(destino, exist_ok=True)
    janelas = avaliar.carregar_janelas_de(pasta)
    ret = retornos_da_fonte(janelas[0]["fonte"])
    for j in janelas:
        arq = f"{destino}/janela_{j['k']:03d}.npz"
        if os.path.exists(arq):
            continue
        R = ret.iloc[j["h"] - JANELA:j["h"]][j["univ"]].values
        mu = R.mean(0)
        W = [carteiras_fronteira(cov_ledoit_wolf_nao_linear(R), mu, (0.0,))[0],
             carteiras_fronteira(cov_rmt_corte(R), mu, (0.0,))[0],
             pesos_hrp(R)]
        np.savez(arq, nomes=np.array([f"{n}|0.0" for n in NOVOS]), W=np.array(W))
        print(f"janela {j['k']:03d} ok", flush=True)


def series_gmv(pasta):
    janelas = avaliar.carregar_janelas_de(pasta)
    destino = pasta.rstrip("/") + "_etapa1"
    for j in janelas:
        extra = np.load(f"{destino}/janela_{j['k']:03d}.npz")
        j["nomes"] = list(j["nomes"]) + list(extra["nomes"])
        j["W"] = np.vstack([j["W"], extra["W"]])
    _, ret_y, idx_ret, rf = carregar()
    ret = retornos_da_fonte(janelas[0]["fonte"])
    series, info = {}, {}
    for nome in GMV:
        r, giro, nef = avaliar.simular(janelas, ret, f"{nome}|0.0")
        series[nome] = r
        info[nome] = {"giro_anual_%": 100 * giro, "n_efetivo": nef}
    df = pd.DataFrame(series)
    rfx = rf.reindex(df.index).fillna(0)
    return df, rfx, idx_ret["^SP500TR"].reindex(df.index), info


def teste_hac(dif, lags=BLOCO):
    """Média de uma diferença de perdas com erro-padrão de Newey-West; p bilateral."""
    d = np.asarray(dif) - np.mean(dif)
    T = len(d)
    s = d @ d / T
    for k in range(1, lags + 1):
        s += 2 * (1 - k / (lags + 1)) * (d[k:] @ d[:-k]) / T
    t = np.mean(dif) / np.sqrt(s / T)
    return np.mean(dif), t, 2 * (1 - stats.norm.cdf(abs(t)))


def holm(p):
    p = np.asarray(p)
    ordem = np.argsort(p)
    aj = np.empty_like(p)
    acum = 0
    for i, k in enumerate(ordem):
        acum = max(acum, (len(p) - i) * p[k])
        aj[k] = min(acum, 1.0)
    return aj


def comparar_com(perdas, ref):
    linhas = []
    for nome in perdas.columns:
        if nome == ref:
            continue
        m, t, p = teste_hac(perdas[nome] - perdas[ref])
        linhas.append({"carteira": nome, "referencia": ref, "dif_perda_media_x1e6": 1e6 * m, "t_HAC": t, "p": p})
    df = pd.DataFrame(linhas)
    df["p_Holm"] = holm(df["p"].values)
    return df


def sharpe_deflacionado(exc_melhor, sharpes_diarios, n_tentativas):
    """Bailey e López de Prado (2014). Sharpe e variância em unidades diárias."""
    gama = 0.5772156649
    v = np.var(sharpes_diarios, ddof=1)
    sr0 = np.sqrt(v) * ((1 - gama) * stats.norm.ppf(1 - 1 / n_tentativas)
                        + gama * stats.norm.ppf(1 - 1 / (n_tentativas * np.e)))
    x = np.asarray(exc_melhor)
    sr = x.mean() / x.std(ddof=1)
    g3, g4 = stats.skew(x), stats.kurtosis(x, fisher=False)
    z = (sr - sr0) * np.sqrt(len(x) - 1) / np.sqrt(1 - g3 * sr + (g4 - 1) / 4 * sr ** 2)
    return {"Sharpe_anual_melhor": sr * np.sqrt(252), "Sharpe_anual_esperado_maximo_sob_H0": sr0 * np.sqrt(252),
            "n_tentativas": n_tentativas, "DSR": stats.norm.cdf(z)}


def avaliar_etapa(pasta, saida):
    os.makedirs(saida, exist_ok=True)
    df, rfx, bench, info = series_gmv(pasta)
    perdas = df ** 2
    # métricas descritivas
    tab = []
    for nome in df.columns:
        r = df[nome]
        exc = r - rfx
        riq = (1 + r).cumprod()
        tab.append({"carteira": nome, "vol_anual_%": 100 * r.std() * np.sqrt(252),
                    "perda_media_x1e6": 1e6 * perdas[nome].mean(),
                    "Sharpe": exc.mean() / exc.std() * np.sqrt(252),
                    "CAGR_%": 100 * (riq.iloc[-1] ** (252 / len(r)) - 1),
                    "max_drawdown_%": 100 * (riq / riq.cummax() - 1).min(), **info[nome]})
    tab = pd.DataFrame(tab)
    # H1: Model Confidence Set
    mcs = MCS(perdas, size=NIVEL_MCS, reps=REPS, block_size=BLOCO, method="max", bootstrap="stationary",
              seed=SEMENTE)
    mcs.compute()
    pv = mcs.pvalues["Pvalue"]
    tab["p_MCS"] = tab["carteira"].map(pv)
    tab["no_MCS_10%"] = tab["carteira"].isin(mcs.included)
    # H2: SPA contra Markowitz; H3: SPA contra Ledoit-Wolf não linear
    spas = []
    for ref in (REF, "Ledoit-Wolf não linear"):
        spa = SPA(perdas[ref], perdas.drop(columns=[ref]), reps=REPS, block_size=BLOCO,
                  bootstrap="stationary", seed=SEMENTE)
        spa.compute()
        spas.append({"referencia": ref, **{f"p_{k}": v for k, v in spa.pvalues.items()}})
    spas = pd.DataFrame(spas)
    pares = pd.concat([comparar_com(perdas, REF), comparar_com(perdas, "Ledoit-Wolf não linear")])
    tab.to_csv(f"{saida}/risco_metricas.csv", index=False)
    spas.to_csv(f"{saida}/spa.csv", index=False)
    pares.to_csv(f"{saida}/comparacoes_pareadas.csv", index=False)
    df.to_csv(f"{saida}/retornos_gmv.csv.gz", compression="gzip")
    return df, rfx, tab, spas, pares


def h4_sharpe_deflacionado(saida, series_novas, rfx):
    """Junta todas as configurações já avaliadas no projeto e calcula o DSR do melhor Sharpe."""
    sharpes, candidatos, vistos = [], {}, set()
    arquivos = sorted(glob.glob(str(RAIZ / "saidas" / "*" / "retornos_diarios.csv.gz")))
    arquivos += sorted(glob.glob(str(RAIZ / "saidas" / "*" / "*" / "retornos_diarios.csv.gz")))
    for arq in arquivos:
        pasta_cfg = os.path.basename(os.path.dirname(arq))
        if pasta_cfg in vistos:
            continue
        vistos.add(pasta_cfg)
        r = pd.read_csv(arq, index_col=0, parse_dates=True)
        for c in r.columns:
            if c.startswith("S&P"):
                continue
            exc = r[c] - rfx.reindex(r.index).fillna(0)
            s = exc.mean() / exc.std()
            sharpes.append(s)
            candidatos[f"{os.path.basename(os.path.dirname(arq))} | {c}"] = exc
    for c in series_novas.columns:
        if c in ("Ledoit-Wolf não linear", "Limpeza RMT", "HRP"):
            exc = series_novas[c] - rfx
            sharpes.append(exc.mean() / exc.std())
            candidatos[f"etapa1 | {c}"] = exc
    nomes = list(candidatos)
    melhor = nomes[int(np.argmax(sharpes))]
    res = sharpe_deflacionado(candidatos[melhor].dropna(), np.array(sharpes), len(sharpes))
    res["carteira"] = melhor
    sens = {n: sharpe_deflacionado(candidatos[melhor].dropna(), np.array(sharpes), n)["DSR"] for n in (10, 50, 100)}
    res.update({f"DSR_se_N={n}": v for n, v in sens.items()})
    json.dump(res, open(f"{saida}/h4_sharpe_deflacionado.json", "w"), indent=1, ensure_ascii=False)
    return res


if __name__ == "__main__":
    acao, pasta = sys.argv[1], sys.argv[2]
    if acao == "pesos":
        calcular_pesos(pasta)
    else:
        saida = sys.argv[3]
        df, rfx, tab, spas, pares = avaliar_etapa(pasta, saida)
        pd.set_option("display.width", 250)
        print(tab.round(3).to_string(index=False))
        print(spas.round(4).to_string(index=False))
        print(pares.round(4).to_string(index=False))
        if len(sys.argv) > 4 and sys.argv[4] == "h4":
            print(h4_sharpe_deflacionado(saida, df, rfx))
