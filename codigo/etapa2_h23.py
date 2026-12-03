"""Etapa 2, H2 e H3 para as medidas que passaram na H1 (pelo registro: só M3, Rényi).

python etapa2_h23.py sinais     -> densidade mensal da rede de Rényi (universo completo, 100 embaralhamentos)
python etapa2_h23.py carteira   -> carteira Periferia com a rede de Rényi (janelas trimestrais da Etapa 1)
python etapa2_h23.py avaliar    -> H2 (Clark-West, como na Etapa 3) e H3 (HAC + Holm contra Markowitz e Periferia original)
"""
import os
import sys
import glob
import json
import numpy as np
import pandas as pd
from multiprocessing import Pool
from dados_base import carregar, SAIDAS, RAIZ
from te_medidas import significancia_simbolica, _renyi
from te_rapida import simbolizar_quantis
from metodos import cov_ledoit_wolf, carteiras_fronteira

NR, ALFA, FRACAO_PERIFERIA, J = 100, 0.05, 0.2, 252
PASTA_SIN = SAIDAS / "etapa3" / "sinais_j252_M3"
PASTA_CART = SAIDAS / "etapa2" / "periferia_renyi"
PASTA_JAN = SAIDAS / "janelas_k3_nr100_passo63"


def rede_renyi(R, semente):
    S = simbolizar_quantis(R, 3)
    _, ete, p = significancia_simbolica(S, _renyi, NR, np.random.default_rng(semente))
    A = np.where((p < ALFA) & (ete > 0), ete, 0.0)
    np.fill_diagonal(A, 0.0)
    return A


def _ret():
    global _RET
    if "_RET" not in globals():
        _RET = carregar()[1]
    return _RET


def tarefa_sinal(arq_base):
    base = json.load(open(arq_base))
    arq = PASTA_SIN / os.path.basename(arq_base)
    if arq.exists():
        return
    from etapa3_sinais import universo_em
    from dados_base import composicao
    global _AUX
    if "_AUX" not in globals():
        precos, ret, _, _ = carregar()
        _AUX = (precos, ret, composicao())
    precos, ret, comp = _AUX
    h = base["h"]
    univ = universo_em(h, ret, precos, comp, J)
    assert len(univ) == base["n_ativos"]
    A = rede_renyi(ret.iloc[h - J:h][univ].values, 40000 + base["i"])
    out = dict(base)
    out["densidade_te"] = float((A > 0).sum() / (len(A) * (len(A) - 1)))
    json.dump(out, open(arq, "w"))
    print(f"sinal {base['i']:03d} {base['data']} D={out['densidade_te']:.4f}", flush=True)


def tarefa_carteira(arq_jan):
    arq = PASTA_CART / os.path.basename(arq_jan)
    if arq.exists():
        return
    d = np.load(arq_jan, allow_pickle=False)
    h, univ = int(d["h"]), list(d["univ"])
    R = _ret().iloc[h - J:h][univ].values
    k = int(os.path.basename(arq_jan)[7:10])
    A = rede_renyi(R, 50000 + k)
    forca = A.sum(axis=0) + A.sum(axis=1)
    n_per = max(10, int(FRACAO_PERIFERIA * len(univ)))
    perif = np.argsort(forca)[:n_per]
    w_sub = carteiras_fronteira(cov_ledoit_wolf(R[:, perif]), R.mean(0)[perif], (0.0,))[0]
    w = np.zeros(len(univ))
    w[perif] = w_sub
    info = {"densidade": float((A > 0).sum() / (len(A) * (len(A) - 1)))}
    np.savez(arq, h=h, passo=int(d["passo"]), univ=np.array(univ), nomes=np.array(["Periferia rede Rényi|0.0"]),
             W=w[None, :], info=json.dumps(info))
    print(f"carteira {k:03d} ok", flush=True)


def avaliar():
    import etapa3_testes as e3
    import avaliar as av
    from etapa1 import teste_hac, holm
    saida = RAIZ / "resultados" / "etapa2"
    os.makedirs(saida / "h2_renyi", exist_ok=True)
    df, idx_ret, rf = e3.montar("252_M3", "nivel")
    df.to_csv(saida / "h2_renyi" / "sinais_e_alvos.csv")
    r1, coefs = e3.h1_volatilidade(df)
    coefs.to_csv(saida / "h2_renyi" / "coeficientes_dentro_amostra.csv")
    json.dump(r1, open(saida / "h2_renyi" / "resumo.json", "w"), indent=1, ensure_ascii=False)
    print(json.dumps(r1, indent=1, ensure_ascii=False))
    # exploratório: a mesma regra de proteção da Etapa 3
    tab, testes, _, _ = e3.h3_regra(df, idx_ret, rf)
    tab.to_csv(saida / "h2_renyi" / "exploratorio_regra_protecao.csv")
    testes.to_csv(saida / "h2_renyi" / "exploratorio_regra_protecao_testes.csv", index=False)
    print(tab.round(3).to_string())
    # H3
    jan = av.carregar_janelas_de(str(PASTA_CART))
    _, ret, _, _ = carregar()
    r_new, giro, nef = av.simular(jan, ret, "Periferia rede Rényi|0.0")
    base = pd.read_csv(RAIZ / "resultados" / "etapa1" / "yahoo_trimestral" / "retornos_gmv.csv.gz", index_col=0,
                       parse_dates=True)
    S = pd.concat([base[["Markowitz amostral", "Periferia da rede TE causal"]], r_new.rename("Periferia rede Rényi")],
                  axis=1).dropna()
    rfx = rf.reindex(S.index).fillna(0)
    met = []
    for c in S.columns:
        exc = S[c] - rfx
        met.append({"carteira": c, "vol_anual_%": 100 * S[c].std() * np.sqrt(252),
                    "perda_media_x1e6": 1e6 * (S[c] ** 2).mean(), "Sharpe": exc.mean() / exc.std() * np.sqrt(252)})
    met = pd.DataFrame(met)
    met.loc[met.carteira == "Periferia rede Rényi", ["giro_anual_%", "n_efetivo"]] = [100 * giro, nef]
    comp = []
    for ref in ("Markowitz amostral", "Periferia da rede TE causal"):
        dm, t, p = teste_hac(S["Periferia rede Rényi"] ** 2 - S[ref] ** 2, 21)
        comp.append({"referencia": ref, "dif_perda_x1e6": 1e6 * dm, "t_HAC": t, "p": p})
    comp = pd.DataFrame(comp)
    comp["p_Holm"] = holm(comp["p"].values)
    met.to_csv(saida / "h3_periferia_renyi_metricas.csv", index=False)
    comp.to_csv(saida / "h3_periferia_renyi_testes.csv", index=False)
    S.to_csv(saida / "h3_periferia_renyi_retornos.csv.gz")
    print(met.round(3).to_string(index=False))
    print(comp.round(4).to_string(index=False))


if __name__ == "__main__":
    acao = sys.argv[1]
    if acao == "sinais":
        os.makedirs(PASTA_SIN, exist_ok=True)
        with Pool(2) as p:
            list(p.imap_unordered(tarefa_sinal, sorted(glob.glob(str(SAIDAS / "etapa3" / "sinais_j252" / "t_*.json")))))
    elif acao == "carteira":
        os.makedirs(PASTA_CART, exist_ok=True)
        with Pool(2) as p:
            list(p.imap_unordered(tarefa_carteira, sorted(glob.glob(str(PASTA_JAN / "janela_*.npz")))))
    else:
        avaliar()
