"""Testes das peças que sustentam os resultados. Rodar na raiz do repositório:  pytest -q"""
import sys
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "codigo"))
from te_rapida import (simbolizar_passo, simbolizar_quantis, matriz_te, matriz_te_blas, matriz_ete)  # noqa: E402
from metodos import (cov_lete_corrigida, cov_lete_original, projetar_psd, para_correlacao,  # noqa: E402
                     carteiras_fronteira, top5)


def te_referencia(x, y):
    """Implementação direta da eq. (8) com k = l = 1, como no laço do MATLAB original (contagens por trinca)."""
    a, b, c = x[1:], x[:-1], y[:-1]
    n = len(a)
    abc, ab, bc, bb = Counter(zip(a, b, c)), Counter(zip(a, b)), Counter(zip(b, c)), Counter(b)
    return sum(v / n * np.log2(v * bb[k[1]] / (bc[(k[1], k[2])] * ab[(k[0], k[1])])) for k, v in abc.items())


def H2(p):
    return -(p * np.log2(p) + (1 - p) * np.log2(1 - p))


def test_te_valor_analitico():
    """X(t+1) = Y(t) com prob. 0,8 (senão bit aleatório): TE(Y->X) = 1 - H(0,9) bits; TE(X->Y) = 0."""
    rng = np.random.default_rng(0)
    T = 200_000
    y = rng.integers(0, 2, T)
    x = np.empty(T, int)
    x[0] = 0
    x[1:] = np.where(rng.random(T - 1) < 0.8, y[:-1], rng.integers(0, 2, T - 1))
    TE = matriz_te(np.column_stack([x, y]), "defasado")
    assert TE[0, 1] == pytest.approx(1 - H2(0.9), abs=0.005)
    assert abs(TE[1, 0]) < 0.001


def test_vetorizada_igual_referencia_e_blas():
    rng = np.random.default_rng(1)
    R = rng.standard_t(4, (251, 12)) * 0.02
    for S in (simbolizar_passo(R, 0.5), simbolizar_quantis(R, 3), simbolizar_quantis(R, 5)):
        A = matriz_te(S, "defasado")
        ref = np.array([[te_referencia(S[:, i], S[:, j]) for j in range(12)] for i in range(12)])
        assert np.allclose(A, ref, atol=1e-12)
        assert np.allclose(matriz_te_blas(S, "defasado"), A, atol=1e-6)
        assert np.allclose(matriz_te_blas(S, "contemporaneo"), matriz_te(S, "contemporaneo"), atol=1e-6)


def test_discretizacao_original_vira_sinal():
    """passo = 0,5 com retornos decimais separa apenas r <= 0 de r > 0."""
    rng = np.random.default_rng(2)
    R = rng.normal(0, 0.02, (252, 30))
    S = simbolizar_passo(R, 0.5)
    assert len(np.unique(S)) == 2
    assert np.array_equal(S == S.max(), R > 0)


def test_lete_original_e_te_contemporanea():
    """O bloco [defasada <- original] da série aumentada é a TE contemporânea (fonte no mesmo dia do alvo)."""
    rng = np.random.default_rng(3)
    R = rng.standard_t(4, (120, 8)) * 0.02
    N = R.shape[1]
    AF = np.hstack([R[1:], R[:-1]])
    S = simbolizar_passo(AF, 0.5)
    bloco = matriz_te(S, "defasado")[N:, :N]
    S0 = simbolizar_passo(R[:-1], 0.5)
    assert np.allclose(bloco, matriz_te(S0, "contemporaneo"), atol=1e-12)


def test_lete_capta_contemporaneo_e_nao_defasado():
    rng = np.random.default_rng(4)
    e = rng.standard_normal((3000, 2)) * 0.01
    x_def = np.r_[0, 0.8 * e[:-1, 1]] + 0.6 * e[:, 0]          # só Y(t) -> X(t+1)
    x_con = 0.8 * e[:, 1] + 0.6 * e[:, 0]                       # só contemporâneo
    for x, esperado_con in ((x_def, False), (x_con, True)):
        S = simbolizar_quantis(np.column_stack([x, e[:, 1]]), 3)
        con = matriz_te(S, "contemporaneo")[0, 1]
        dfs = matriz_te(S, "defasado")[0, 1]
        assert (con > 0.1) == esperado_con
        assert (dfs > 0.1) != esperado_con


def test_ete_com_fonte_embaralhada_perto_de_zero_sem_dependencia():
    rng = np.random.default_rng(5)
    S = simbolizar_quantis(rng.standard_normal((500, 6)), 3)
    ete, te, p = matriz_ete(S, "defasado", NR=50, rng=rng, devolver_pvalor=True)
    off = ~np.eye(6, dtype=bool)
    assert np.abs(ete[off]).mean() < 0.01
    assert (p[off] < 0.05).mean() < 0.25


def test_lete_corrigida_recupera_sinal_e_e_psd():
    rng = np.random.default_rng(6)
    z = rng.standard_normal((500, 3))
    R = np.column_stack([z[:, 0], 0.7 * z[:, 0] + 0.71 * z[:, 1], -0.7 * z[:, 0] + 0.71 * z[:, 2]]) * 0.01
    C, _ = cov_lete_corrigida(R, 3, 30, rng)
    r = para_correlacao(C)
    assert r[0, 1] > 0.3 and r[0, 2] < -0.3
    assert np.linalg.eigvalsh(C).min() > -1e-12


def test_cegueira_ao_sinal_da_lete_original():
    rng = np.random.default_rng(7)
    z = rng.standard_normal((2000, 2))
    pos = np.column_stack([z[:, 0], 0.6 * z[:, 0] + 0.8 * z[:, 1]]) * 0.01
    neg = np.column_stack([z[:, 0], -0.6 * z[:, 0] + 0.8 * z[:, 1]]) * 0.01
    _, Lp = cov_lete_original(pos, rng)
    _, Ln = cov_lete_original(neg, rng)
    assert Lp[0, 1] > 0.05 and Ln[0, 1] > 0.05          # as duas viram dependência positiva


def test_projecao_psd():
    rng = np.random.default_rng(8)
    M = rng.standard_normal((20, 20))
    M = 0.5 * (M + M.T)
    P, neg = projetar_psd(M)
    assert neg > 0
    assert np.linalg.eigvalsh(P).min() >= -1e-10


def test_carteiras_fronteira():
    rng = np.random.default_rng(9)
    R = rng.standard_normal((252, 40)) * 0.01 + rng.standard_normal((252, 1)) * 0.01
    H = np.cov(R, rowvar=False)
    mu = R.mean(0)
    ws = carteiras_fronteira(H, mu, (0.0, 0.25, 0.5))
    for w in ws:
        assert w.min() >= 0 and w.sum() == pytest.approx(1.0)
    var = [w @ H @ w for w in ws]
    assert var[0] <= var[1] + 1e-12 <= var[2] + 2e-12           # GMV tem a menor variância
    assert mu @ ws[2] >= mu @ ws[1] - 1e-9                       # alvos de retorno crescentes
    w5 = top5(ws[0])
    assert (w5 > 0).sum() <= 5 and w5.sum() == pytest.approx(1.0)


def test_te_igual_jidt():
    """Validação independente contra o JIDT (Lizier, 2014). Requer jpype1 e o infodynamics.jar
    (distribuído com o IDTxl ou compilado do JIDT); informe o caminho em JIDT_JAR. Sem isso, o teste é pulado."""
    import os
    jpype = pytest.importorskip("jpype")
    jar = os.environ.get("JIDT_JAR")
    if not jar or not os.path.exists(jar):
        pytest.skip("defina JIDT_JAR com o caminho do infodynamics.jar")
    if not jpype.isJVMStarted():
        jpype.startJVM(classpath=[jar])
    calc_cls = jpype.JClass("infodynamics.measures.discrete.TransferEntropyCalculatorDiscrete")
    rng = np.random.default_rng(10)
    R = rng.standard_t(4, (252, 20)) * 0.02 + rng.standard_normal((252, 1)) * 0.01
    for S in (simbolizar_quantis(R, 3), simbolizar_passo(R, 0.5)):
        K = int(S.max()) + 1
        M = matriz_te(S, "defasado")
        for i, j in ((0, 1), (3, 7), (12, 5), (19, 2)):
            c = calc_cls(K, 1)
            c.initialise()
            c.addObservations(jpype.JArray(jpype.JInt)(S[:, j].tolist()), jpype.JArray(jpype.JInt)(S[:, i].tolist()))
            assert c.computeAverageLocalOfObservations() == pytest.approx(M[i, j], abs=1e-12)


def test_estimadores_etapa1():
    """Ledoit-Wolf não linear e limpeza RMT dão matrizes PSD e GMV com variância verdadeira menor
    que a amostral; HRP gera pesos positivos que somam 1."""
    from metodos import cov_ledoit_wolf_nao_linear, cov_rmt_corte, pesos_hrp, cov_amostral
    rng = np.random.default_rng(11)
    N, T = 80, 252
    B = rng.standard_normal((N, 3))
    Sig = (B @ B.T + np.diag(rng.uniform(0.5, 2, N))) * 1e-4
    R = (np.linalg.cholesky(Sig) @ rng.standard_normal((N, T))).T

    def var_gmv(S):
        Si = np.linalg.inv(S)
        w = Si.sum(1) / Si.sum()
        return w @ Sig @ w
    base = var_gmv(cov_amostral(R))
    for f in (cov_ledoit_wolf_nao_linear, cov_rmt_corte):
        S = f(R)
        assert np.linalg.eigvalsh(S).min() > 0
        assert var_gmv(S) < base
    w = pesos_hrp(R)
    assert w.min() > 0 and w.sum() == pytest.approx(1.0)
    # N > T: o não linear continua definido e positivo
    R2 = rng.standard_normal((100, 150)) * 0.01
    assert np.linalg.eigvalsh(cov_ledoit_wolf_nao_linear(R2)).min() > 0


def test_medidas_etapa2():
    import numpy as np
    from te_medidas import matriz_te_renyi, simbolizar_ordinal, medida_condicional
    from te_rapida import simbolizar_quantis, matriz_te_blas
    rng = np.random.default_rng(3)
    S = simbolizar_quantis(rng.standard_normal((252, 8)), 3)
    assert np.abs(matriz_te_renyi(S, S, alfa=0.999) - matriz_te_blas(S, "defasado")).max() < 1e-3
    O = simbolizar_ordinal(rng.standard_normal((100, 4)), 3)
    assert O.shape == (98, 4) and O.max() <= 5
    R = rng.standard_normal((252, 6))
    R[1:, 1] += 0.6 * R[:-1, 0]
    _, _, p = medida_condicional(R, "M3", 39, np.random.default_rng(0))
    assert p[1, 0] <= 0.05


def test_redes_etapa4():
    import numpy as np
    from redes_condicionadas import rede, conectividade_dy
    rng = np.random.default_rng(11)
    R = rng.standard_normal((252, 12))
    m = rng.standard_normal(252)
    R[1:, 1] += 0.5 * R[:-1, 0]
    for g in ("G1", "G2", "G3"):
        assert rede(R, m, g, semente=1)[1, 0]
    assert conectividade_dy(rng.standard_normal((252, 20))) < conectividade_dy(
        rng.standard_normal((252, 1)) + 0.5 * rng.standard_normal((252, 20)))
