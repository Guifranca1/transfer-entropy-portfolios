"""Etapa 4: redes defasadas bivariadas e condicionadas.

Todas devolvem uma matriz booleana E[i, j] = aresta da fonte j para o alvo i (só ações; o mercado fica de fora).
G1 Granger bivariado; G2 Granger condicionado ao mercado; G3 TE multivariada gulosa (algoritmo do IDTxl,
estimador gaussiano); G4 PCMCI (tigramite, ParCorr).
"""
import numpy as np
from scipy import stats

ALFA = 0.05


def _granger(R, m=None):
    """Teste F de Y_{t-1} na regressão X_t ~ 1 + X_{t-1} [+ M_{t-1}] + Y_{t-1}, vetorizado em todos os pares."""
    y = R[1:]
    xl = R[:-1]
    T, N = y.shape
    E = np.zeros((N, N), dtype=bool)
    P = np.ones((N, N))
    base_cols = [np.ones(T)] + ([m[:-1]] if m is not None else [])
    for i in range(N):
        Z = np.column_stack(base_cols + [xl[:, i]])
        Q, _ = np.linalg.qr(Z)
        yi = y[:, i] - Q @ (Q.T @ y[:, i])
        C = xl - Q @ (Q.T @ xl)                       # fontes residualizadas
        rss0 = yi @ yi
        b = (C * yi[:, None]).sum(0) / (C * C).sum(0)
        rss1 = rss0 - b * (C * yi[:, None]).sum(0)
        gl = T - Z.shape[1] - 1
        F = (rss0 - rss1) / (rss1 / gl)
        p = stats.f.sf(F, 1, gl)
        p[i] = 1.0
        P[i] = p
    E = P < ALFA
    return E, P


def granger_bivariado(R, m=None):
    return _granger(R)[0]


def granger_mercado(R, m):
    return _granger(R, m)[0]


def densidade_granger(R):
    E, _ = _granger(R)
    N = len(E)
    return E.sum() / (N * (N - 1))


# ---------- G3: TE multivariada gulosa (Novelli et al., 2019), estimador gaussiano ----------

def _resid(Q, A):
    return A - Q @ (Q.T @ A)


def _cmi_gauss(x_res, C_res):
    """CMI gaussiana entre x e cada coluna de C, dados os condicionantes já removidos por residualização."""
    num = (C_res * x_res[:, None]).sum(0) ** 2
    den = (C_res * C_res).sum(0) * (x_res @ x_res)
    r2 = np.clip(num / np.maximum(den, 1e-300), 0, 1 - 1e-12)
    return -0.5 * np.log(1 - r2)


def _base(cond, T):
    Z = np.column_stack([np.ones(T)] + cond) if cond else np.ones((T, 1))
    Q, _ = np.linalg.qr(Z)
    return Q


def _selecao_gulosa(x, cands, cond, rng, NS):
    """Inclui candidatos enquanto o máximo da CMI passa no teste de máxima estatística."""
    escolhidos = []
    restantes = list(range(cands.shape[1]))
    T = len(x)
    while restantes:
        Q = _base(cond + [cands[:, k] for k in escolhidos], T)
        xr = _resid(Q, x)
        C = cands[:, restantes]
        obs = _cmi_gauss(xr, _resid(Q, C))
        melhor = int(np.argmax(obs))
        maxs = np.empty(NS)
        for s in range(NS):
            Cp = C[rng.permutation(T)]
            maxs[s] = _cmi_gauss(xr, _resid(Q, Cp)).max()
        p = (1 + (maxs >= obs[melhor]).sum()) / (NS + 1)
        if p > ALFA:
            break
        escolhidos.append(restantes.pop(melhor))
    return escolhidos


def _poda(x, cands, cond, escolhidos, rng, NS):
    """Teste de mínima estatística: remove a fonte mais fraca enquanto ela não for significativa."""
    T = len(x)
    escolhidos = list(escolhidos)
    while escolhidos:
        obs = []
        for k in escolhidos:
            outros = [cands[:, q] for q in escolhidos if q != k]
            Q = _base(cond + outros, T)
            obs.append(_cmi_gauss(_resid(Q, x), _resid(Q, cands[:, [k]]))[0])
        obs = np.array(obs)
        k_min = int(np.argmin(obs))
        mins = np.empty(NS)
        for s in range(NS):
            v = []
            perm = rng.permutation(T)
            for k in escolhidos:
                outros = [cands[:, q] for q in escolhidos if q != k]
                Q = _base(cond + outros, T)
                v.append(_cmi_gauss(_resid(Q, x), _resid(Q, cands[perm][:, [k]]))[0])
            mins[s] = min(v)
        p = (1 + (mins >= obs[k_min]).sum()) / (NS + 1)
        if p <= ALFA:
            break
        escolhidos.pop(k_min)
    return escolhidos


def _omnibus(x, cands, cond, escolhidos, rng, NS):
    T = len(x)
    if not escolhidos:
        return False
    Q0 = _base(cond, T)
    xr = _resid(Q0, x)
    S = _resid(Q0, cands[:, escolhidos])

    def te_conj(S_):
        Qs, _ = np.linalg.qr(S_)
        e = xr - Qs @ (Qs.T @ xr)
        return 0.5 * np.log((xr @ xr) / (e @ e))
    obs = te_conj(S)
    sur = np.array([te_conj(_resid(Q0, cands[rng.permutation(T)][:, escolhidos])) for _ in range(NS)])
    return (1 + (sur >= obs).sum()) / (NS + 1) <= ALFA


def te_multivariada(R, m, max_lag=5, NS=100, semente=0):
    rng = np.random.default_rng(semente)
    X = np.column_stack([R, m])                     # o mercado é o último nó
    T0, Nn = X.shape
    T = T0 - max_lag
    lag = lambda j, l: X[max_lag - l:T0 - l, j]
    N = R.shape[1]
    E = np.zeros((N, N), dtype=bool)
    for i in range(N):
        x = X[max_lag:, i]
        passado = np.column_stack([lag(i, l) for l in range(1, max_lag + 1)])
        sel_p = _selecao_gulosa(x, passado, [], rng, NS)
        cond = [passado[:, k] for k in sel_p]
        chaves = [(j, l) for j in range(Nn) if j != i for l in range(1, max_lag + 1)]
        cands = np.column_stack([lag(j, l) for j, l in chaves])
        sel = _selecao_gulosa(x, cands, cond, rng, NS)
        sel = _poda(x, cands, cond, sel, rng, NS)
        if not _omnibus(x, cands, cond, sel, rng, NS):
            continue
        for k in sel:
            j = chaves[k][0]
            if j < N:
                E[i, j] = True
    return E


# ---------- G4: PCMCI ----------

def pcmci(R, m, max_lag=5):
    from tigramite import data_processing as pp
    from tigramite.pcmci import PCMCI
    from tigramite.independence_tests.parcorr import ParCorr
    X = np.column_stack([R, m])
    pc = PCMCI(dataframe=pp.DataFrame(X), cond_ind_test=ParCorr(significance="analytic"), verbosity=0)
    res = pc.run_pcmci(tau_min=1, tau_max=max_lag, pc_alpha=ALFA, alpha_level=ALFA)
    N = R.shape[1]
    sig = res["p_matrix"][:, :, 1:] <= ALFA        # p_matrix[fonte, alvo, defasagem]
    E = sig.any(axis=2)[:N, :N].T                   # -> E[alvo, fonte]
    np.fill_diagonal(E, False)
    return E


def rede(R, m, codigo, semente=0):
    if codigo == "G1":
        return granger_bivariado(R)
    if codigo == "G2":
        return granger_mercado(R, m)
    if codigo == "G3":
        return te_multivariada(R, m, semente=semente)
    if codigo == "G4":
        return pcmci(R, m)
    raise ValueError(codigo)


# ---------- Diebold e Yilmaz (2012) ----------

def conectividade_dy(R, H=10):
    """VAR(1) por MQO e decomposição generalizada da variância (Pesaran e Shin) a H passos: índice total em %."""
    Y, Xl = R[1:], R[:-1]
    Xc = np.column_stack([np.ones(len(Xl)), Xl])
    B = np.linalg.lstsq(Xc, Y, rcond=None)[0]
    A = B[1:].T
    U = Y - Xc @ B
    S = np.cov(U, rowvar=False)
    N = len(S)
    Psi = [np.eye(N)]
    for _ in range(1, H):
        Psi.append(A @ Psi[-1])
    num = np.zeros((N, N))
    den = np.zeros(N)
    sd = np.sqrt(np.diag(S))
    for P in Psi:
        PS = P @ S
        num += (PS / sd[None, :]) ** 2
        den += np.einsum("ij,jk,ik->i", P, S, P)
    theta = num / den[:, None]
    theta = theta / theta.sum(1, keepdims=True)
    return 100 * (theta.sum() - np.trace(theta)) / N
