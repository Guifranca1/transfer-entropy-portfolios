"""Gera as figuras do artigo a partir de resultados/ (uso: python codigo/figuras.py)."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates

RAIZ = Path(__file__).resolve().parent.parent
RES = RAIZ / "resultados"
FIG = RAIZ / "figuras"
FIG.mkdir(exist_ok=True)

AZUL, CINZA, CINZA_ESC = "#257de0", "#9a9a9a", "#5c5c5c"
TXT1, TXT2, GRADE = "#191919", "#666666", "#e6e6e6"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": GRADE,
                     "axes.labelcolor": TXT2, "xtick.color": TXT2, "ytick.color": TXT2,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": GRADE, "grid.linewidth": 0.8, "savefig.dpi": 200,
                     "savefig.bbox": "tight", "figure.facecolor": "white"})


def titulo(fig, t, sub):
    fig.text(0.01, 1.04, t, fontsize=13, fontweight="bold", color=TXT1, ha="left")
    fig.text(0.01, 0.995, sub, fontsize=9.5, color=TXT2, ha="left")


def fig_riqueza():
    r = pd.read_csv(RES / "trimestral" / "retornos_diarios.csv.gz", index_col=0, parse_dates=True)
    series = [("LETE original sem look-ahead", "LETE original (sem look-ahead) | avessa (GMV) | todos os pesos", AZUL, "-", 2.2),
              ("Markowitz amostral", "Markowitz amostral | avessa (GMV) | todos os pesos", CINZA_ESC, "-", 1.6),
              ("LETE corrigida", "LETE corrigida | avessa (GMV) | todos os pesos", CINZA, "-", 1.6),
              ("1/N", "1/N | avessa (GMV) | todos os pesos", CINZA, (0, (4, 2)), 1.4),
              ("S&P 500 Total Return", "S&P 500 TR", CINZA_ESC, (0, (1, 1.5)), 1.4)]
    fig, ax = plt.subplots(figsize=(9, 4.6))
    finais = []
    for nome, col, cor, ls, lw in series:
        w = 100 * (1 + r[col]).cumprod()
        ax.plot(w.index, w.values, color=cor, ls=ls, lw=lw, label=nome)
        finais.append((w.iloc[-1], nome, cor))
    ax.set_yscale("log")
    ax.set_yticks([50, 100, 200, 400, 800, 1600])
    ax.get_yaxis().set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"R$ {v:,.0f} mil".replace(",", ".")))
    ax.minorticks_off()
    # rótulos diretos no fim, espaçados para não colidir
    finais.sort()
    ys = []
    for v, nome, cor in finais:
        y = v
        if ys and np.log(y) - np.log(ys[-1]) < 0.17:
            y = ys[-1] * np.exp(0.17)
        ys.append(y)
        ax.annotate(f"{nome}: R$ {v:,.0f} mil".replace(",", "."), xy=(r.index[-1], v), xytext=(r.index[-1] + pd.Timedelta(days=120), y),
                    color=TXT1 if cor == AZUL else TXT2, fontsize=8.5, va="center",
                    arrowprops=dict(arrowstyle="-", color="#c8c8c8", lw=0.8, relpos=(0, 0.5), shrinkA=2, shrinkB=2))
    for ini, fim in (("2007-10-09", "2009-03-09"), ("2020-02-19", "2020-03-23")):
        ax.axvspan(pd.Timestamp(ini), pd.Timestamp(fim), color="#f0f0f0", zorder=0, lw=0)
    ax.text(pd.Timestamp("2008-06-15"), 56, "crise 2008", color=TXT2, fontsize=8, ha="center")
    ax.text(pd.Timestamp("2020-03-01"), 56, "Covid", color=TXT2, fontsize=8, ha="center")
    ax.set_xlim(r.index[0], r.index[-1] + pd.Timedelta(days=60))
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=5, frameon=False, fontsize=8.5)
    fig.subplots_adjust(top=0.95)
    titulo(fig, "Sem look-ahead, as carteiras de variância mínima ficam praticamente empatadas",
           "Riqueza de R$ 100 mil investidos em jan/2001, rebalanceamento trimestral, custos de 10 bps por lado (escala log)")
    fig.savefig(FIG / "fig1_riqueza_trimestral.png")
    plt.close(fig)


def fig_sharpe():
    linhas = []
    pastas = [("Anual", "anual"), ("Semestral", "semestral"), ("Trimestral", "trimestral"), ("Mensal", "mensal")]
    metodos = [("Ledoit-Wolf", "Ledoit-Wolf"), ("LETE original sem look-ahead", "LETE original (sem look-ahead)"),
               ("LETE corrigida", "LETE corrigida"), ("Periferia da rede de TE causal", "Periferia da rede TE causal"),
               ("1/N (pesos iguais)", "1/N")]
    for f, p in pastas:
        t = pd.read_csv(RES / p / "testes_sharpe.csv")
        for rot, m in metodos:
            x = t[(t.comparacao == "vs Markowitz GMV") & (t.carteira == f"{m} | avessa (GMV) | todos os pesos")].iloc[0]
            linhas.append((rot, f, x.dif_Sharpe, x.IC95_inf, x.IC95_sup, x.p_valor))
    d = pd.DataFrame(linhas, columns=["metodo", "freq", "dif", "lo", "hi", "p"])
    fig, ax = plt.subplots(figsize=(9, 5.2))
    alfas = {"Anual": 0.3, "Semestral": 0.53, "Trimestral": 0.77, "Mensal": 1.0}
    y = 0
    yt, yl = [], []
    for rot, _ in metodos:
        sub = d[d.metodo == rot]
        ys = []
        for _, r in sub.iterrows():
            ax.plot([r.lo, r.hi], [y, y], color=AZUL, alpha=alfas[r.freq], lw=2, solid_capstyle="round")
            ax.plot(r.dif, y, "o", color=AZUL, alpha=alfas[r.freq], ms=6, mec="white", mew=1)
            ys.append(y)
            y -= 1
        yt.append(np.mean(ys))
        yl.append(rot)
        y -= 0.9
    ax.axvline(0, color=CINZA_ESC, lw=1.2)
    ax.text(0.004, 0.9, "Markowitz amostral", color=TXT2, fontsize=8.5, va="bottom")
    ax.set_yticks(yt)
    ax.set_yticklabels(yl, color=TXT1)
    ax.grid(axis="y", visible=False)
    ax.set_xlim(-0.4, 0.3)
    ax.set_ylim(y + 0.6, 1.6)
    ax.set_xlabel("diferença de Sharpe anualizado vs. Markowitz de variância mínima (IC 95%, bootstrap em blocos de 21 dias)")
    handles = [plt.Line2D([], [], color=AZUL, alpha=a, marker="o", lw=2, label=f) for f, a in alfas.items()]
    ax.legend(handles=handles, title="rebalanceamento", ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0),
              frameon=False, fontsize=8.5, title_fontsize=8.5)
    n_sig = int(((d.lo > 0) | (d.hi < 0)).sum())
    titulo(fig, "Nenhuma frequência de rebalanceamento muda o veredito",
           f"{n_sig} de {len(d)} intervalos de confiança excluem zero; 2001–2026, carteiras de variância mínima")
    fig.subplots_adjust(top=0.86)
    fig.savefig(FIG / "fig2_diferenca_sharpe.png")
    plt.close(fig)


def fig_rede():
    i = pd.read_csv(RES / "trimestral" / "janelas_info.csv", parse_dates=["data_decisao"])
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 5.2), sharex=True, gridspec_kw={"hspace": 0.25})
    a1.plot(i.data_decisao, 100 * i.densidade_rede_te, color=AZUL, lw=2, marker="o", ms=3)
    a1.axhline(5, color=CINZA_ESC, lw=1, ls=(0, (4, 2)))
    a1.text(i.data_decisao.iloc[-1], 4.05, "taxa de falsos positivos esperada (5%)", color=TXT2, fontsize=8, ha="right")
    a1.set_ylim(3.4, 15)
    a1.set_ylabel("arestas significativas (%)")
    a2.plot(i.data_decisao, i.correlacao_media, color=CINZA_ESC, lw=1.6, marker="o", ms=3)
    a2.set_ylabel("correlação média")
    for ax in (a1, a2):
        for ini, fim in (("2008-01-01", "2009-06-30"), ("2020-03-01", "2021-03-31")):
            ax.axvspan(pd.Timestamp(ini), pd.Timestamp(fim), color="#f0f0f0", zorder=0, lw=0)
    fig.subplots_adjust(top=0.93)
    a2.xaxis.set_major_locator(mdates.YearLocator(4))
    a2.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    rho = np.corrcoef(i.densidade_rede_te, i.correlacao_media)[0, 1]
    titulo(fig, "A rede de TE causal fica mais densa quando as correlações sobem",
           f"Janela de 252 pregões até cada rebalanceamento trimestral; correlação entre as duas séries = {rho:.2f}".replace(".", ","))
    fig.savefig(FIG / "fig3_rede_te.png")
    plt.close(fig)
    return rho


if __name__ == "__main__":
    fig_riqueza()
    fig_sharpe()
    print("correlação densidade x correlação média (trimestral):", round(fig_rede(), 3))
