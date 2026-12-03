"""Confere, com a base ORIGINAL do TCC, duas evidências sobre o procedimento de 2021.

1. Os retornos dos ativos nas Tabelas 2-7 da monografia são os retornos da PRÓPRIA janela de estimação
   (06/01/2000 a 04/01/2001): a carteira foi avaliada no período usado para construí-la (hipótese H2).
2. A carteira de Markowitz moderada do primeiro período (Tabela 3) é reproduzida exatamente pelo código
   original: covariância de 2000, retorno-alvo com a média de 2001 (Medinew), 50º ponto da grade, corte top-5.
Uso: python codigo/verifica_tcc.py   (requer dados/S&P 500 - Retornos.xlsx)
"""
import numpy as np
import cvxpy as cp
from base_original import carregar_base_original

TABELAS = {  # ativo: retorno informado na monografia (%), janela em pregões
    "CTXS": (-52, 252), "PWR": (69, 252), "BEN": (24, 252), "GS": (43, 252), "VIAC": (10, 252),   # Tab. 2
    "AN": (-25, 252), "STZ": (8, 252), "BRO": (79, 252), "EIX": (-60, 252), "DRI": (27, 252),    # Tab. 3
    "AVB": (47, 252), "RRC": (129, 252),                                                       # Tab. 4
    "XLNX": (14, 251), "NLOK": (-23, 251), "HPQ": (-19, 251), "CMS": (-1, 251), "AMAT": (-14, 251),  # Tab. 5
    "DHR": (49, 251), "JEF": (67, 251), "UNM": (-10, 251), "AFL": (56, 251), "AMGN": (12, 251),      # Tab. 6
    "SANM": (71, 251), "MDT": (61, 251)}                                                       # Tab. 7
TABELA3 = {"AN": 0.23, "STZ": 0.23, "BRO": 0.20, "EIX": 0.19, "DRI": 0.15}


def main():
    ret = carregar_base_original()
    X = ret.values
    print("1) Retornos das Tabelas 2-7 x retorno na janela de estimação (2000)")
    ok = 0
    for t, (tcc, L) in TABELAS.items():
        r = round(100 * (np.prod(1 + X[:L, ret.columns.get_loc(t)]) - 1))
        ok += r == tcc
        print(f"   {t:5s} monografia {tcc:5d}%   janela de estimação {r:5d}%   {'igual' if r == tcc else 'DIFERENTE'}")
    print(f"   {ok} de {len(TABELAS)} iguais")

    print("2) Primeira carteira de Markowitz moderada (Tabela 3)")
    Rin, Rnew = X[:252], X[252:504]
    H = np.cov(Rin, rowvar=False)
    H = H / np.mean(np.diag(H))
    mu = Rnew.mean(0)                                  # Medinew: média da janela SEGUINTE
    lo, hi = np.where(mu < 0, 800, mu).min() + 1e-6, mu.max() - 1e-6
    alvo = lo + (hi - lo) / 100 * 49                   # 50º ponto da grade
    w = cp.Variable(len(mu))
    cp.Problem(cp.Minimize(cp.quad_form(w, cp.psd_wrap(H))),
               [cp.sum(w) == 1, mu @ w == alvo, w >= 0, w <= 1]).solve(solver=cp.CLARABEL)
    v = np.clip(w.value, 0, None)
    idx = np.argsort(-v)[:5]
    t5 = v[idx] / v[idx].sum()
    for i, p in zip(idx, t5):
        print(f"   {ret.columns[i]:5s} reproduzido {p:.0%}   monografia {TABELA3.get(ret.columns[i], 0):.0%}")


if __name__ == "__main__":
    main()
