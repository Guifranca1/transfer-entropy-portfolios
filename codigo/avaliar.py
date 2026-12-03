"""Avaliação do backtest corrigido: retornos diários, custos, métricas, teste de Sharpe e estatísticas da rede.
Uso: python avaliar.py [pasta_janelas] [custo_bps]"""
import sys
import json
import glob
import numpy as np
import pandas as pd
from dados_base import carregar
from metodos import top5

from dados_base import SAIDAS
PASTA = str(SAIDAS / "janelas_k3_nr100_passo63")
CUSTO = 10.0 / 1e4          # 10 bps por lado
JANELA = 252
ROTULO_NIVEL = {"0.0": "avessa (GMV)", "0.25": "moderada", "0.5": "tomadora"}


def carregar_janelas():
    return carregar_janelas_de(PASTA)


def carregar_janelas_de(pasta):
    jan = []
    for arq in sorted(glob.glob(f"{pasta}/janela_*.npz")):
        d = np.load(arq, allow_pickle=False)
        k = int(arq.split("_")[-1][:-4])
        h = int(d["h"]) if "h" in d.files else JANELA * (k + 1)
        passo = int(d["passo"]) if "passo" in d.files else JANELA
        fonte = str(d["fonte"]) if "fonte" in d.files else "yahoo"
        jan.append({"k": k, "h": h, "passo": passo, "fonte": fonte, "univ": list(d["univ"]), "nomes": list(d["nomes"]), "W": d["W"],
                    "info": json.loads(str(d["info"]))})
    return sorted(jan, key=lambda x: x["k"])


def simular(janelas, ret, nome, transformar=None):
    serie = []
    w_ant = pd.Series(dtype=float)
    giros, n_ef = [], []
    for j in janelas:
        h, passo = j["h"], j["passo"]
        w = j["W"][j["nomes"].index(nome)]
        if transformar is not None:
            w = transformar(w)
        w = pd.Series(w, index=j["univ"])
        w = w[w > 1e-10]
        R = ret.iloc[h:h + passo][w.index].fillna(0.0)
        G = (1 + R).cumprod()
        V = G.values @ w.values
        r = pd.Series(np.r_[V[0], V[1:] / V[:-1]] - 1, index=R.index)
        todos = w.index.union(w_ant.index)
        giro = 0.5 * (w.reindex(todos, fill_value=0) - w_ant.reindex(todos, fill_value=0)).abs().sum()
        r.iloc[0] = (1 + r.iloc[0]) * (1 - CUSTO * 2 * giro) - 1
        giros.append(giro)
        n_ef.append(1 / (w.values ** 2).sum())
        w_ant = pd.Series(G.values[-1] * w.values / V[-1], index=w.index)
        serie.append(r)
    giro_anual = np.mean(giros[1:]) * 252 / janelas[0]["passo"] if len(giros) > 1 else np.nan
    return pd.concat(serie), giro_anual, np.mean(n_ef)


def metricas(r, rf):
    rf = rf.reindex(r.index).fillna(0)
    riqueza = (1 + r).cumprod()
    anos = len(r) / 252
    exc = r - rf
    dd = (riqueza / riqueza.cummax() - 1).min()
    return {"riqueza_final_R$": 100000 * riqueza.iloc[-1], "CAGR_%": 100 * (riqueza.iloc[-1] ** (1 / anos) - 1),
            "vol_anual_%": 100 * r.std() * np.sqrt(252), "Sharpe": exc.mean() / exc.std() * np.sqrt(252),
            "max_drawdown_%": 100 * dd}


def sharpe(x):
    return x.mean() / x.std() * np.sqrt(252)


def bootstrap_dif_sharpe(a, b, B=2000, bloco=21, semente=7):
    """Bootstrap circular em blocos (Politis e Romano) da diferença de Sharpe; p-valor bilateral."""
    rng = np.random.default_rng(semente)
    a, b = np.asarray(a), np.asarray(b)
    T = len(a)
    nb = int(np.ceil(T / bloco))
    obs = sharpe(a) - sharpe(b)
    difs = np.empty(B)
    for i in range(B):
        ini = rng.integers(0, T, nb)
        idx = ((ini[:, None] + np.arange(bloco)[None, :]) % T).ravel()[:T]
        difs[i] = sharpe(a[idx]) - sharpe(b[idx])
    p = 2 * min((difs <= 0).mean(), (difs >= 0).mean())
    return obs, np.percentile(difs, [2.5, 97.5]), min(p, 1.0)


def main():
    _, ret, idx_ret, rf = carregar()
    janelas = carregar_janelas()
    if janelas[0]["fonte"] == "original":
        from base_original import carregar_base_original
        ret = carregar_base_original()
    nomes = janelas[0]["nomes"]
    series, linhas = {}, []
    for nome in nomes:
        met, q = nome.split("|")
        for corte, fn in (("todos os pesos", None), ("top-5 (como no TCC)", top5)):
            if corte.startswith("top") and met in ("1/N", "Periferia da rede TE causal"):
                continue
            r, giro, nef = simular(janelas, ret, nome, fn)
            rot = f"{met} | {ROTULO_NIVEL[q]} | {corte}"
            series[rot] = r
            m = metricas(r, rf)
            m.update({"metodo": met, "nivel": ROTULO_NIVEL[q], "pesos": corte,
                      "giro_anual_%": 100 * giro, "n_efetivo_medio": nef})
            linhas.append(m)
    bench = idx_ret["^SP500TR"].reindex(series[next(iter(series))].index)
    m = metricas(bench, rf)
    m.update({"metodo": "S&P 500 Total Return (benchmark)", "nivel": "-", "pesos": "-"})
    linhas.append(m)
    series["S&P 500 TR"] = bench
    tab = pd.DataFrame(linhas)
    rfx = rf.reindex(bench.index).fillna(0)
    ref_mk = series["Markowitz amostral | avessa (GMV) | todos os pesos"] - rfx
    ref_n = series["1/N | avessa (GMV) | todos os pesos"] - rfx
    testes = []
    for rot, r in series.items():
        if rot == "S&P 500 TR":
            continue
        for nome_ref, ref in (("vs Markowitz GMV", ref_mk), ("vs 1/N", ref_n)):
            if np.allclose((r - rfx).values, ref.values):
                continue
            obs, ic, p = bootstrap_dif_sharpe((r - rfx).values, ref.values)
            testes.append({"carteira": rot, "comparacao": nome_ref, "dif_Sharpe": obs,
                           "IC95_inf": ic[0], "IC95_sup": ic[1], "p_valor": p})
    pd.DataFrame(testes).to_csv(f"{PASTA}/testes_sharpe.csv", index=False)
    tab.to_csv(f"{PASTA}/metricas.csv", index=False)
    pd.DataFrame(series).to_csv(f"{PASTA}/retornos_diarios.csv.gz", compression="gzip")
    rede = pd.DataFrame([j["info"] for j in janelas])
    rede.to_csv(f"{PASTA}/janelas_info.csv", index=False)
    pd.set_option("display.width", 250)
    print(tab.round(2).to_string(index=False))
    print(pd.DataFrame(testes).round(3).to_string(index=False))
    print(rede.drop(columns=["mais_centrais"], errors="ignore").round(3).to_string(index=False))


if __name__ == "__main__":
    if len(sys.argv) > 1:
        PASTA = sys.argv[1]
    if len(sys.argv) > 2:
        CUSTO = float(sys.argv[2]) / 1e4
    main()
