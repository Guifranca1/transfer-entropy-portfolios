"""Etapa 4: redes condicionais com defasagem de 1 dia.

- te_condicional_mercado: TE em tercis condicionada ao passado do alvo e do mercado, com permutação condicional (C1).
- rede_mte_gaussiana: reimplementação do algoritmo de rede da TE multivariada do IDTxl (Novelli et al., 2019) com
  estimador gaussiano: seleção gulosa com teste de máximo, poda com teste de mínimo e teste ômnibus (C2).
- granger_par_a_par / granger_condicional: testes t em regressões com 1 defasagem (C4, C5).
- pcmci: PCMCI do tigramite com ParCorr (C3).
Convenção: matriz[i, j] = fonte j -> alvo i.
"""
import numpy as np
from scipy import stats
from te_rapida import simbolizar_quantis


# ---------------------------------------------------------------- C1: TE discreta condicionada ao mercado
def _cmi_discreta(a, bm, C, K, nbm):
    """I(a; c | bm) para um alvo e todas as fontes. a: (T,), bm: (T,) estados condicionantes, C: (T, N) fontes."""
    T, N = C.shape
    est = a * nbm + bm
    A = np.zeros((T, K * nbm))
    A[np.arange(T), est] = 1.0
    Coh = np.zeros((T, N, K))
    np.put_along_axis(Coh, C[:, :, None], 1.0, axis=2)
    n = (A.T @ Coh.reshape(T, -1)).reshape(K, nbm, N, K) / T            # p(a, bm, j, c)
    p_abm = n.sum(axis=3)                                               # (a, bm, j)
    p_bmc = n.sum(axis=0)                                               # (bm, j, c)
    p_bm = p_bmc.sum(axis=2)                                            # (bm, j)
    with np.errstate(divide="ignore", invalid="ignore"):
        t = n * np.log(n * p_bm[None, :, :, None] / (p_abm[..., None] * p_bmc[None]))
    return np.nansum(t, axis=(0, 1, 3))


def te_condicional_mercado(R, mercado, NR, rng, K=3):
    S = simbolizar_quantis(R, K)
    m = simbolizar_quantis(mercado[:, None], K)[:, 0]
    T, N = S.shape
    TE = np.zeros((N, N))
    p = np.ones((N, N))
    C = S[:-1]
    for i in range(N):
        a, bm = S[1:, i], S[:-1, i] * K + m[:-1]
        obs = _cmi_discreta(a, bm, C, K, K * K)
        maiores = np.zeros(N)
        for _ in range(NR):
            Cp = C.copy()
            for g in np.unique(bm):
                idx = np.where(bm == g)[0]
                Cp[idx] = Cp[idx[rng.permutation(len(idx))]]
            maiores += _cmi_discreta(a, bm, Cp, K, K * K) >= obs
        TE[i], p[i] = obs, (maiores + 1) / (NR + 1)
    np.fill_diagonal(p, 1.0)
    np.fill_diagonal(TE, 0.0)
    return TE, p


# ---------------------------------------------------------------- C2: TE multivariada gaussiana (algoritmo do IDTxl)
def _residuos(Y, Z):
    if Z.shape[1] == 0:
        return Y - Y.mean(0)
    Zc = np.column_stack([np.ones(len(Z)), Z])
    beta, *_ = np.linalg.lstsq(Zc, Y, rcond=None)
    return Y - Zc @ beta


def _cmi_gauss(x, C, Z):
    """I(x; c_j | Z) gaussiana, em nats, para cada coluna c_j de C."""
    rx = _residuos(x[:, None], Z)[:, 0]
    rc = _residuos(C, Z)
    r = (rx @ rc) / (np.linalg.norm(rx) * np.linalg.norm(rc, axis=0) + 1e-300)
    return -0.5 * np.log(np.clip(1 - r ** 2, 1e-15, None))


def _cmi_conjunta(x, F, Z):
    """I(x; F | Z) gaussiana para um conjunto de fontes F (T, k)."""
    rx = _residuos(x[:, None], Z)[:, 0]
    rF = _residuos(F, Z)
    beta, *_ = np.linalg.lstsq(rF, rx, rcond=None)
    res = rx - rF @ beta
    return 0.5 * np.log(rx @ rx / (res @ res))


def mte_alvo(x_fut, x_pas, Fontes, NR, rng, alfa=0.05):
    """Seleciona as fontes de um alvo. Fontes: (T, M) valores defasados candidatos. Devolve dict {j: TE condicional}."""
    T, M = Fontes.shape
    sel = []
    restantes = list(range(M))
    while restantes:
        Z = np.column_stack([x_pas[:, None]] + [Fontes[:, [k]] for k in sel])
        cand = Fontes[:, restantes]
        v = _cmi_gauss(x_fut, cand, Z)
        melhor = int(np.argmax(v))
        maiores = 0
        for _ in range(NR):                                   # teste de máximo: fontes embaralhadas em conjunto
            maiores += _cmi_gauss(x_fut, cand[rng.permutation(T)], Z).max() >= v[melhor]
        if (maiores + 1) / (NR + 1) > alfa:
            break
        sel.append(restantes.pop(melhor))
    while sel:                                                # poda com teste de mínimo
        vals = []
        for k in sel:
            outros = [s for s in sel if s != k]
            Z = np.column_stack([x_pas[:, None]] + [Fontes[:, [s]] for s in outros])
            vals.append(_cmi_gauss(x_fut, Fontes[:, [k]], Z)[0])
        pior = int(np.argmin(vals))
        maiores = 0
        for _ in range(NR):
            perm = rng.permutation(T)
            surr = []
            for k in sel:
                outros = [s for s in sel if s != k]
                Z = np.column_stack([x_pas[:, None]] + [Fontes[:, [s]] for s in outros])
                surr.append(_cmi_gauss(x_fut, Fontes[perm][:, [k]], Z)[0])
            maiores += min(surr) >= vals[pior]
        if (maiores + 1) / (NR + 1) > alfa:
            sel.pop(pior)
        else:
            break
    if sel:                                                   # teste ômnibus
        F = Fontes[:, sel]
        obs = _cmi_conjunta(x_fut, F, x_pas[:, None])
        maiores = sum(_cmi_conjunta(x_fut, F[rng.permutation(T)], x_pas[:, None]) >= obs for _ in range(NR))
        if (maiores + 1) / (NR + 1) > alfa:
            sel = []
    out = {}
    for k in sel:
        outros = [s for s in sel if s != k]
        Z = np.column_stack([x_pas[:, None]] + [Fontes[:, [s]] for s in outros])
        out[k] = float(_cmi_gauss(x_fut, Fontes[:, [k]], Z)[0])
    return out


def rede_mte_gaussiana(R, mercado, NR, rng, alfa=0.05):
    """Rede entre as N ações; o mercado entra só como fonte candidata (última coluna). A[i, j] = TE condicional j -> i."""
    T, N = R.shape
    X = (R - R.mean(0)) / R.std(0)
    Fontes_tudo = np.column_stack([X[:-1], (mercado[:-1] - mercado.mean()) / mercado.std()])
    A = np.zeros((N, N))
    para_mercado = np.zeros(N)
    for i in range(N):
        idx = [j for j in range(N + 1) if j != i]
        sel = mte_alvo(X[1:, i], X[:-1, i], Fontes_tudo[:, idx], NR, rng, alfa)
        for k, v in sel.items():
            j = idx[k]
            if j == N:
                para_mercado[i] = v
            else:
                A[i, j] = v
    return A, para_mercado


# ---------------------------------------------------------------- C4 e C5: Granger
def granger_par_a_par(R):
    T, N = R.shape
    y, xp = R[1:], R[:-1]
    p = np.ones((N, N))
    gl = T - 1 - 3
    for i in range(N):
        Z = xp[:, [i]]
        r = _residuos(y[:, [i]], Z)[:, 0]
        rc = _residuos(xp, Z)
        rho = (r @ rc) / (np.linalg.norm(r) * np.linalg.norm(rc, axis=0) + 1e-300)
        t = rho * np.sqrt(gl / np.clip(1 - rho ** 2, 1e-15, None))
        p[i] = 2 * stats.t.sf(np.abs(t), gl)
    np.fill_diagonal(p, 1.0)
    return p


def granger_condicional(R, mercado):
    T, N = R.shape
    X = np.column_stack([np.ones(T - 1), R[:-1], mercado[:-1]])
    Y = R[1:]
    beta, *_ = np.linalg.lstsq(X, Y, rcond=None)
    res = Y - X @ beta
    gl = T - 1 - X.shape[1]
    s2 = (res ** 2).sum(0) / gl
    XtXi = np.linalg.inv(X.T @ X)
    se = np.sqrt(np.outer(np.diag(XtXi), s2))                 # (coef, alvo)
    t = beta / se
    p = 2 * stats.t.sf(np.abs(t[1:N + 1].T), gl)              # (alvo, fonte)
    np.fill_diagonal(p, 1.0)
    return p


# ---------------------------------------------------------------- C3: PCMCI
def pcmci(R, mercado, alfa=0.05):
    from tigramite import data_processing as pp
    from tigramite.pcmci import PCMCI
    from tigramite.independence_tests.parcorr import ParCorr
    T, N = R.shape
    dados = pp.DataFrame(np.column_stack([R, mercado]))
    res = PCMCI(dataframe=dados, cond_ind_test=ParCorr(), verbosity=0).run_pcmci(tau_min=1, tau_max=1, pc_alpha=alfa,
                                                                                  alpha_level=alfa)
    pv = res["p_matrix"][:N, :N, 1]                           # [fonte, alvo, defasagem]
    p = pv.T.copy()
    np.fill_diagonal(p, 1.0)
    return p
