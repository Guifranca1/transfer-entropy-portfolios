"""Etapa 4, H3: carteira Periferia com a rede de TE multivariada gaussiana (universo completo, janelas trimestrais).

Uso: python etapa4_h3.py calcular | avaliar
"""
import os
import sys
import glob
import json
import numpy as np
import pandas as pd
from multiprocessing import Pool
from dados_base import carregar, SAIDAS, RAIZ
from te_condicional import rede_mte_gaussiana
from metodos import cov_ledoit_wolf, carteiras_fronteira

NR, FRACAO, J = 39, 0.2, 252
PASTA_JAN = SAIDAS / "janelas_k3_nr100_passo63"
PASTA = SAIDAS / "etapa4" / "periferia_mte"
NOME = "Periferia rede TE multivariada"


def tarefa(arq_jan):
    arq = PASTA / os.path.basename(arq_jan)
    if arq.exists():
        return
    global _D
    if "_D" not in globals():
        _, ret, idx, _ = carregar()
        _D = (ret, idx["^SP500TR"].fillna(0))
    ret, mk = _D
    d = np.load(arq_jan, allow_pickle=False)
    h, univ = int(d["h"]), list(d["univ"])
    R = ret.iloc[h - J:h][univ].values
    m = mk.reindex(ret.index[h - J:h]).fillna(0).values
    k = int(os.path.basename(arq_jan)[7:10])
    A, am = rede_mte_gaussiana(R, m, NR, np.random.default_rng(60000 + k))
    forca = A.sum(axis=0) + A.sum(axis=1)
    n_per = max(10, int(FRACAO * len(univ)))
    perif = np.argsort(forca, kind="stable")[:n_per]
    w_sub = carteiras_fronteira(cov_ledoit_wolf(R[:, perif]), R.mean(0)[perif], (0.0,))[0]
    w = np.zeros(len(univ))
    w[perif] = w_sub
    info = {"arestas": int((A > 0).sum()), "densidade": float((A > 0).mean()), "alvos_com_mercado": int((am > 0).sum()),
            "acoes_com_forca_zero": int((forca == 0).sum())}
    np.savez(arq, h=h, passo=int(d["passo"]), univ=np.array(univ), nomes=np.array([f"{NOME}|0.0"]), W=w[None, :],
             info=json.dumps(info))
    print(f"janela {k:03d} {info}", flush=True)


def avaliar():
    import avaliar as av
    from etapa1 import teste_hac, holm
    saida = RAIZ / "resultados" / "etapa4"
    jan = av.carregar_janelas_de(str(PASTA))
    _, ret, _, rf = carregar()
    r_new, giro, nef = av.simular(jan, ret, f"{NOME}|0.0")
    base = pd.read_csv(RAIZ / "resultados" / "etapa1" / "yahoo_trimestral" / "retornos_gmv.csv.gz", index_col=0,
                       parse_dates=True)
    S = pd.concat([base[["Markowitz amostral", "Periferia da rede TE causal"]], r_new.rename(NOME)], axis=1).dropna()
    rfx = rf.reindex(S.index).fillna(0)
    met = []
    for c in S.columns:
        exc = S[c] - rfx
        met.append({"carteira": c, "vol_anual_%": 100 * S[c].std() * np.sqrt(252),
                    "perda_media_x1e6": 1e6 * (S[c] ** 2).mean(), "Sharpe": exc.mean() / exc.std() * np.sqrt(252)})
    met = pd.DataFrame(met)
    met.loc[met.carteira == NOME, ["giro_anual_%", "n_efetivo"]] = [100 * giro, nef]
    comp = []
    for ref in ("Markowitz amostral", "Periferia da rede TE causal"):
        dm, t, p = teste_hac(S[NOME] ** 2 - S[ref] ** 2, 21)
        comp.append({"referencia": ref, "dif_perda_x1e6": 1e6 * dm, "t_HAC": t, "p": p})
    comp = pd.DataFrame(comp)
    comp["p_Holm"] = holm(comp["p"].values)
    infos = pd.DataFrame([j["info"] for j in jan])
    met.to_csv(saida / "h3_periferia_mte_metricas.csv", index=False)
    comp.to_csv(saida / "h3_periferia_mte_testes.csv", index=False)
    infos.describe().to_csv(saida / "h3_periferia_mte_redes_resumo.csv")
    S.to_csv(saida / "h3_periferia_mte_retornos.csv.gz")
    print(met.round(3).to_string(index=False))
    print(comp.round(4).to_string(index=False))
    print(infos.describe().round(3).to_string())


if __name__ == "__main__":
    if sys.argv[1] == "calcular":
        os.makedirs(PASTA, exist_ok=True)
        with Pool(2) as p:
            list(p.imap_unordered(tarefa, sorted(glob.glob(str(PASTA_JAN / "janela_*.npz")))))
    else:
        avaliar()
