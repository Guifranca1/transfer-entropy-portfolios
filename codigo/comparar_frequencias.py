"""Resume as carteiras de variância mínima nas quatro frequências -> resultados/comparacao_frequencias.csv
Uso: python codigo/comparar_frequencias.py  (lê resultados/<frequencia>/metricas.csv e testes_sharpe.csv)"""
from pathlib import Path
import pandas as pd

RES = Path(__file__).resolve().parent.parent / "resultados"
FREQS = [("Anual (252)", "anual"), ("Semestral (126)", "semestral"), ("Trimestral (63)", "trimestral"), ("Mensal (21)", "mensal")]
METODOS = ["Markowitz amostral", "Ledoit-Wolf", "LETE original (sem look-ahead)", "LETE corrigida",
           "Periferia da rede TE causal", "1/N"]

linhas = []
for rot, pasta in FREQS:
    m = pd.read_csv(RES / pasta / "metricas.csv")
    t = pd.read_csv(RES / pasta / "testes_sharpe.csv")
    for met in METODOS:
        r = m[(m.metodo == met) & (m.nivel == "avessa (GMV)") & (m.pesos == "todos os pesos")].iloc[0]
        tt = t[(t.comparacao == "vs Markowitz GMV") & (t.carteira == f"{met} | avessa (GMV) | todos os pesos")]
        linhas.append({"passo": rot, "metodo": met, "CAGR": round(r["CAGR_%"], 1), "vol": round(r["vol_anual_%"], 1),
                       "Sharpe": round(r.Sharpe, 2), "DD": round(r["max_drawdown_%"], 1), "giro": round(r["giro_anual_%"], 0),
                       "dif": None if tt.empty else round(tt.dif_Sharpe.iloc[0], 3),
                       "p": None if tt.empty else round(tt.p_valor.iloc[0], 2)})
pd.DataFrame(linhas).to_csv(RES / "comparacao_frequencias.csv", index=False)
print(pd.DataFrame(linhas).to_string(index=False))
