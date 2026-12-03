"""Figura da Etapa 3: densidade da rede de TE, períodos em T-bill pela regra e quedas do S&P 500."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from figuras import RES, FIG, AZUL, CINZA, CINZA_ESC, TXT2, titulo
from dados_base import carregar

d = pd.read_csv(RES / "etapa3" / "j252_nivel" / "sinais_e_alvos.csv", index_col=0, parse_dates=["data"])
_, _, idx_ret, _ = carregar()
r = idx_ret["^SP500TR"].fillna(0)
riq = (1 + r).cumprod()
dd = 100 * (riq / riq.cummax() - 1)

x = d["D"].values
fora = [len(x[:k + 1]) >= 36 and x[k] > np.quantile(x[:k + 1], 0.8) for k in range(len(d))]
fora = pd.Series(fora, index=d["data"])
fora.iloc[:60] = False                                    # regra só vale fora da amostra

fig, (a1, a2) = plt.subplots(2, 1, figsize=(9.5, 5.6), sharex=True, gridspec_kw={"height_ratios": [1.3, 1]})
datas = list(d["data"]) + [r.index[-1]]
for ax in (a1, a2):
    for k, f in enumerate(fora.values):
        if f:
            ax.axvspan(datas[k], datas[k + 1], color=AZUL, alpha=0.12, lw=0)
    ax.axvline(d["data"].iloc[60], color=CINZA, lw=1, ls=(0, (3, 2)))
a1.plot(d["data"], 100 * d["D"], color=AZUL, lw=2)
a1.axhline(5, color=CINZA_ESC, lw=1, ls=(0, (1, 1.5)))
a1.set_ylim(4.2, None)
a1.text(d["data"].iloc[150], 4.45, "5% = nível esperado sem dependência", color=TXT2, fontsize=8.5)
a1.text(d["data"].iloc[61], a1.get_ylim()[1] * 0.97, "início fora da amostra", color=TXT2, fontsize=8.5, va="top")
a1.set_ylabel("Densidade da rede de TE (%)")
a2.fill_between(dd.index, dd.values, 0, color=CINZA, alpha=0.6, lw=0)
a2.set_ylabel("Queda do S&P 500 TR\ndesde o pico (%)")
a1.grid(axis="x", visible=False)
a2.grid(axis="x", visible=False)
titulo(fig, "Etapa 3: a densidade da rede de TE acertou 2008, mas não prevê a volatilidade",
       "Faixas azuis: meses em T-bill pela regra do percentil 80 da densidade (janela de 252 pregões).")
fig.savefig(FIG / "fig5_etapa3_densidade.png")
