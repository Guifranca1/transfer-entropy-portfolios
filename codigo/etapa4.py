"""Etapa 4: redes condicionadas (H1) e índices de conectividade como termômetro de crise (H2).

python etapa4.py h1_calcular | h1_avaliar | h2_sinais | h2_avaliar
"""
import os
import sys
import json
import glob
import numpy as np
import pandas as pd
from multiprocessing import Pool
from dados_base import carregar, SAIDAS, RAIZ
from redes_condicionadas import rede, conectividade_dy, densidade_granger
from etapa2_h1 import t_media, J

METODOS = ["G1", "G2", "G3", "G4"]
NOMES = {"G1": "Granger bivariado", "G2": "Granger condicionado ao mercado",
         "G3": "TE multivariada (algoritmo IDTxl)", "G4": "PCMCI"}
PLANOS = SAIDAS / "etapa2" / "h1" / "planos.json"
P1 = SAIDAS / "etapa4" / "h1"
SAI = RAIZ / "resultados" / "etapa4"
SEMENTE = 20261203


def _dados():
    global _D
    if "_D" not in globals():
        _, ret, idx, _ = carregar()
        _D = (ret, idx["^SP500TR"].reindex(ret.index).fillna(0))
    return _D


def tarefa_h1(args):
    plano, lado = args
    arq = P1 / f"par{plano['par']:02d}_{lado}.npz"
    if arq.exists():
        return
    ret, m = _dados()
    h = plano["h"][lado]
    R = ret.iloc[h - J:h][plano["acoes"]].values
    mm = m.iloc[h - J:h].values
    res = {g: rede(R, mm, g, semente=SEMENTE + 10 * plano["par"] + lado) for g in METODOS}
    np.savez(arq, **res)
    print(f"par {plano['par']:02d} lado {lado}", flush=True)


def h1_avaliar():
    pl = json.load(open(PLANOS))
    N = len(pl[0]["acoes"])
    off = ~np.eye(N, dtype=bool)
    linhas = []
    for x in pl:
        z = [np.load(P1 / f"par{x['par']:02d}_{l}.npz") for l in (0, 1)]
        for g in METODOS:
            e0, e1 = z[0][g][off], z[1][g][off]
            d1 = e1.mean()
            linhas.append({"par": x["par"], "metodo": g, "dens_w": e0.mean(), "dens_w1": d1,
                           "persistencia": e1[e0].mean() / d1 if e0.sum() and d1 else np.nan,
                           "arestas_w": int(e0.sum()), "repetidas": int((e0 & e1).sum()),
                           # concentração: fração das arestas recebidas pelos 20% de alvos que mais recebem
                           "conc_alvos_w": float(np.sort(z[0][g].sum(1))[::-1][:N // 5].sum() / max(e0.sum(), 1))})
    df = pd.DataFrame(linhas)
    os.makedirs(SAI / "h1", exist_ok=True)
    df.to_csv(SAI / "h1" / "por_par_de_janelas.csv", index=False)
    tab = []
    for g in METODOS:
        d = df[df.metodo == g]
        mp, tp, pp = t_media(d["persistencia"].dropna() - 1)
        tab.append({"metodo": g, "nome": NOMES[g], "densidade_media_%": 100 * d[["dens_w", "dens_w1"]].values.mean(),
                    "persistencia_media": 1 + mp, "t_persist": tp, "n_pares_validos": int(d["persistencia"].notna().sum()),
                    "p_unilateral": pp / 2 if tp > 0 else 1 - pp / 2,
                    "arestas_repetidas": int(d["repetidas"].sum()), "arestas_total": int(d["arestas_w"].sum()),
                    "concentracao_top20_alvos_%": 100 * d["conc_alvos_w"].mean()})
    tab = pd.DataFrame(tab)
    ps = tab["p_unilateral"].values
    ordem = np.argsort(ps)
    holm = np.empty_like(ps)
    acum = 0
    for r, i in enumerate(ordem):
        acum = max(acum, min(1, (len(ps) - r) * ps[i]))
        holm[i] = acum
    tab["p_Holm"] = holm
    tab["passa_H1"] = (tab["p_Holm"] < 0.05) & (tab["persistencia_media"] > 1)
    tab.to_csv(SAI / "h1" / "h1_resumo.csv", index=False)
    pd.set_option("display.width", 250)
    print(tab.round(4).to_string(index=False))


def tarefa_h2(arq_base):
    from etapa3_sinais import universo_em
    from dados_base import composicao
    base = json.load(open(arq_base))
    destino = SAIDAS / "etapa4" / "h2" / os.path.basename(arq_base)
    if destino.exists():
        return
    global _AUX
    if "_AUX" not in globals():
        precos, ret, _, _ = carregar()
        _AUX = (precos, ret, composicao())
    precos, ret, comp = _AUX
    h = base["h"]
    univ = universo_em(h, ret, precos, comp, J)
    R = ret.iloc[h - J:h][univ].values
    rng = np.random.default_rng(SEMENTE + base["i"])
    dy = [conectividade_dy(R[:, rng.choice(len(univ), 40, replace=False)]) for _ in range(5)]
    out = dict(base)
    out["dy_total"] = float(np.mean(dy))
    out["granger_densidade"] = float(densidade_granger(R))
    json.dump(out, open(destino, "w"))


def h2_avaliar():
    import shutil
    import etapa3_testes as e3
    from etapa1 import holm
    origem = sorted(glob.glob(str(SAIDAS / "etapa4" / "h2" / "t_*.json")))
    res = {}
    for chave, campo in (("DY", "dy_total"), ("Granger", "granger_densidade")):
        pasta = SAIDAS / "etapa3" / f"sinais_j252_{chave}"
        os.makedirs(pasta, exist_ok=True)
        for a in origem:
            d = json.load(open(a))
            d["densidade_te"] = d[campo]
            json.dump(d, open(pasta / os.path.basename(a), "w"))
        df, idx_ret, rf = e3.montar(f"252_{chave}", "nivel")
        os.makedirs(SAI / "h2" / chave, exist_ok=True)
        df.to_csv(SAI / "h2" / chave / "sinais_e_alvos.csv")
        r1, coefs = e3.h1_volatilidade(df)
        coefs.to_csv(SAI / "h2" / chave / "coeficientes_dentro_amostra.csv")
        res[chave] = r1
        res[chave]["correlacao_com_rho"] = float(df[["D", "rho"]].corr().iloc[0, 1])
        res[chave]["correlacao_com_lrv63"] = float(df[["D", "lrv63"]].corr().iloc[0, 1])
    ph = holm(np.array([res[k]["p_Clark_West_unilateral"] for k in ("DY", "Granger")]))
    for k, p in zip(("DY", "Granger"), ph):
        res[k]["p_Clark_West_Holm"] = float(p)
        res[k]["sucesso"] = bool(p < 0.05 and res[k]["R2_fora_B_sobre_A"] > 0)
    json.dump(res, open(SAI / "h2" / "resumo.json", "w"), indent=1, ensure_ascii=False)
    print(json.dumps(res, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    acao = sys.argv[1]
    if acao == "h1_calcular":
        os.makedirs(P1, exist_ok=True)
        pl = json.load(open(PLANOS))
        with Pool(2) as p:
            list(p.imap_unordered(tarefa_h1, [(x, l) for x in pl for l in (0, 1)]))
    elif acao == "h1_avaliar":
        h1_avaliar()
    elif acao == "h2_sinais":
        os.makedirs(SAIDAS / "etapa4" / "h2", exist_ok=True)
        with Pool(2) as p:
            list(p.imap_unordered(tarefa_h2, sorted(glob.glob(str(SAIDAS / "etapa3" / "sinais_j252" / "t_*.json")))))
    else:
        h2_avaliar()
