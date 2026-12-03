"""Réplica do procedimento ORIGINAL do TCC (com seus erros), para comparar com a Tabela 8.

Reproduz: janelas de 252 dias avançando 251; retorno-alvo com a média da janela SEGUINTE (Medinew),
restrição de igualdade, grade de 100 pontos; Covar amostral ou CovarLETE original; corte nos 5 maiores pesos;
R$ 100.000 iniciais. A única alteração é a correção das dimensões do script LETE (que não executava).

Como a monografia não diz (a) qual dos 100 pontos é 'avessa', 'moderada' e 'tomadora' nem (b) em qual
janela a carteira foi mantida, testamos as combinações plausíveis."""
import sys
import json
import numpy as np
import pandas as pd
import cvxpy as cp
import os
from dados_base import carregar, composicao, universo_replica, SAIDAS
from metodos import cov_lete_original, projetar_psd, top5

PONTOS = {"avessa": 0, "moderada": 49, "tomadora": 98}   # 1º, 50º e 99º pontos da grade


def ponto_fronteira(H, mu_alvo, valor):
    N = H.shape[0]
    w = cp.Variable(N)
    prob = cp.Problem(cp.Minimize(cp.quad_form(w, cp.psd_wrap(H))),
                      [cp.sum(w) == 1, mu_alvo @ w == valor, w >= 0, w <= 1])
    prob.solve(solver=cp.CLARABEL)
    if w.value is None:
        return None
    v = np.clip(w.value, 0, None)
    return v / v.sum()


def grade(mu):
    Midit = np.where(mu < 0, 800, mu)
    lo, hi = Midit.min() + 1e-6, mu.max() - 1e-6
    return lo + (hi - lo) / 100 * np.arange(101)


def main():
    fonte = sys.argv[1] if len(sys.argv) > 1 else "yahoo"
    if fonte == "original":                       # base Bloomberg do TCC (com as duplicatas, como no original)
        from base_original import carregar_base_original
        RetsT = carregar_base_original(deduplicar=False)
        univ = list(RetsT.columns)
    else:
        precos, ret, _, _ = carregar()
        comp = composicao()
        univ = universo_replica(precos, comp)
        RetsT = ret.loc[:"2021-12-31", univ]
    datas = RetsT.index
    X = RetsT.values
    m = len(X)
    div = 252
    eme = m // div
    rng = np.random.default_rng(2021)
    riqueza = {}
    indefinidas = 0
    carteiras_1 = {}
    ka = 0
    for ki in range(eme - 1):
        Rin = X[ka:ka + div]
        Rnew = X[ka + div:ka + 2 * div]
        mu_new = Rnew.mean(0)
        g = grade(mu_new)
        mats = {"Markowitz": np.cov(Rin, rowvar=False)}
        CL, _ = cov_lete_original(Rin, rng)
        if np.linalg.eigvalsh(CL).min() < 0:
            indefinidas += 1
        mats["LETE"] = projetar_psd(CL)[0]
        for met, H in mats.items():
            Hs = H / np.mean(np.diag(H))
            for nivel, p in PONTOS.items():
                w = ponto_fronteira(Hs, mu_new, g[p])
                if w is None:
                    continue
                w5 = top5(w)
                for alinh, Rh in (("H1: mantida na janela seguinte", Rnew), ("H2: mantida na janela de estimação", Rin)):
                    ganho = float(w5 @ np.prod(1 + Rh, axis=0))
                    k = (met, nivel, alinh)
                    riqueza[k] = riqueza.get(k, 100000.0) * ganho
                if ki == 0:
                    idx = np.argsort(-w5)[:5]
                    carteiras_1[f"{met}-{nivel}"] = [(univ[i], round(float(w5[i]), 3)) for i in idx if w5[i] > 0]
        print(f"janela {ki + 1}/{eme - 1}: {datas[ka].date()} a {datas[ka + div - 1].date()}", flush=True)
        ka += div - 1
    tese = {("Markowitz", "avessa"): 179757.56, ("Markowitz", "moderada"): 116708.15,
            ("Markowitz", "tomadora"): 8036.30, ("LETE", "avessa"): 311829.53,
            ("LETE", "moderada"): 159330.28, ("LETE", "tomadora"): 28571.91}
    linhas = []
    for (met, nivel, alinh), v in riqueza.items():
        linhas.append({"metodo": met, "nivel": nivel, "alinhamento": alinh,
                       "riqueza_final": round(v, 2), "tese": tese[(met, nivel)]})
    df = pd.DataFrame(linhas).sort_values(["alinhamento", "metodo", "nivel"])
    os.makedirs(SAIDAS, exist_ok=True)
    df.to_csv(SAIDAS / f"replica_resultados_{fonte}.csv", index=False)
    json.dump({"n_ativos": len(univ), "n_janelas": eme - 1, "janelas_lete_indefinida": indefinidas,
               "primeira_carteira": carteiras_1, "universo": univ},
              open(SAIDAS / f"replica_info_{fonte}.json", "w"), indent=1, ensure_ascii=False)
    print(df.to_string(index=False))
    print("ativos:", len(univ), "| janelas com CovarLETE indefinida:", indefinidas)


if __name__ == "__main__":
    main()
