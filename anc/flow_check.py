"""Floating-point consistency checks of Sections 3-4 of PAPER_peps.tex
(equation numbers refer to the paper).

On small Bell graphs with qubit bonds and random Hermitian vertex filters we
  (a) build the tagged coefficients G_{n,S}, B_{n,S} of recursion (3.4),
  (b) check hermiticity, edge supports and the rooted bound (3.5): g_n <= h(16Dh)^{n-1},
  (c) integrate U' = U B and compare U(1) Omega with e^H Omega/||e^H Omega|| (3.6),
  (d) compute the weight-graded parts of the dressed defect projector of one
      edge by the backward graded equation and compare their norms with the
      bound (4.1), their sum with U(1) Q U(1)^dagger, and their edge supports.
These are finite checks only; the paper's proofs cover all graphs.
Requires numpy.  Runs in well under a minute with OMP_NUM_THREADS=1.
"""
import itertools
import numpy as np

rng = np.random.default_rng(20261130)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1.0, -1.0]).astype(complex)
I2 = np.eye(2, dtype=complex)


def kron_list(ops):
    out = np.array([[1.0 + 0j]])
    for o in ops:
        out = np.kron(out, o)
    return out


def embed(op, qubits, nq):
    """Embed an operator on the ordered qubits `qubits` into nq qubits."""
    k = len(qubits)
    full = np.zeros((2 ** nq, 2 ** nq), dtype=complex)
    # expand op in the Pauli basis to embed
    paulis = [I2, X, Y, Z]
    for idx in itertools.product(range(4), repeat=k):
        P = kron_list([paulis[i] for i in idx])
        c = np.trace(P.conj().T @ op) / 2 ** k
        if abs(c) < 1e-15:
            continue
        ops = [I2] * nq
        for q, i in zip(qubits, idx):
            ops[q] = paulis[i]
        full += c * kron_list(ops)
    return full


def opnorm(A):
    return np.linalg.norm(A, 2)


def setup(n_vertices, edges, h, delta):
    nq = 2 * len(edges)
    leg = {}                          # (edge index, endpoint) -> qubit
    for ei, (a, b) in enumerate(edges):
        leg[(ei, a)], leg[(ei, b)] = 2 * ei, 2 * ei + 1
    vlegs = {v: [leg[(ei, v)] for ei, e in enumerate(edges) if v in e]
             for v in range(n_vertices)}
    hv = {}
    for v in range(n_vertices):
        k = len(vlegs[v])
        A = rng.normal(size=(2 ** k, 2 ** k)) + 1j * rng.normal(size=(2 ** k, 2 ** k))
        A = A + A.conj().T
        w = np.linalg.eigvalsh(A)
        A = (A - (w[0] + w[-1]) / 2 * np.eye(2 ** k)) * (2 * h / (w[-1] - w[0]))
        hv[v] = embed(A, vlegs[v], nq)           # ||h_v|| = h exactly
    omega = np.zeros(4, dtype=complex)
    omega[0] = omega[3] = 1 / np.sqrt(2)
    bell = np.outer(omega, omega.conj())
    edge_proj = [embed(bell, [2 * ei, 2 * ei + 1], nq) for ei in range(len(edges))]
    Omega = kron_list([omega] * len(edges)).reshape(-1)
    return nq, hv, edge_proj, Omega


def E_of(S, edges):
    return [ei for ei, (a, b) in enumerate(edges) if a in S or b in S]


def build_series(n_vertices, edges, hv, edge_proj, nmax):
    dim = edge_proj[0].shape[0] if edge_proj else 1
    pS_cache = {}

    def pS(S):
        if S not in pS_cache:
            P = np.eye(dim, dtype=complex)
            for ei in E_of(S, edges):
                P = P @ edge_proj[ei]
            pS_cache[S] = P
        return pS_cache[S]

    G = {1: {frozenset([v]): hv[v] for v in range(n_vertices)}}
    B = {1: {S: g @ pS(S) - pS(S) @ g for S, g in G[1].items()}}
    for n in range(2, nmax + 1):
        acc = {}
        for i in range(1, n):
            j = n - i
            for S, g in G[i].items():
                for T, bb in B[j].items():
                    if not set(E_of(S, edges)) & set(E_of(T, edges)):
                        continue                    # disjoint edge supports commute
                    R = S | T
                    acc[R] = acc.get(R, 0) + (g @ bb - bb @ g)
        G[n] = {R: M / (n - 1) for R, M in acc.items()}
        B[n] = {R: M @ pS(R) - pS(R) @ M for R, M in G[n].items()}
    return G, B


def check_graph(name, n_vertices, edges, h, nmax=8, weights=5):
    delta = max(sum(v in e for e in edges) for v in range(n_vertices))
    D = delta + 1
    nq, hv, edge_proj, Omega = setup(n_vertices, edges, h, delta)
    G, B = build_series(n_vertices, edges, hv, edge_proj, nmax)
    print(f"[{name}] N={n_vertices}, |E|={len(edges)}, Delta={delta}, h={h:.5f}, 16Dh={16*D*h:.4f}")
    # hermiticity / anti-hermiticity, connectivity, size, edge support
    paulis_on = lambda q: [embed(P, [q], nq) for P in (X, Y, Z)]
    for n in G:
        for S, g in G[n].items():
            assert np.allclose(g, g.conj().T, atol=1e-13)
            assert np.allclose(B[n][S], -B[n][S].conj().T, atol=1e-13)
            assert len(S) <= n
            outside = [q for ei in range(len(edges)) if ei not in E_of(S, edges)
                       for q in (2 * ei, 2 * ei + 1)]
            for q in outside:
                for P in paulis_on(q):
                    assert np.allclose(g @ P, P @ g, atol=1e-12)
    # rooted bound (4)
    worst = 0.0
    for n in G:
        if n == 1:
            continue                              # g_1 = h by construction
        gn = max(sum(opnorm(g) for S, g in G[n].items() if x in S) for x in range(n_vertices))
        bound = h * (16 * D * h) ** (n - 1)
        worst = max(worst, gn / bound)
        assert gn <= bound * (1 + 1e-9)
    print(f"  (3.5) max_(2<=n<=nmax) g_n / [h(16Dh)^(n-1)] = {worst:.4f} <= 1  OK")
    # flow (5)
    Bt = lambda t: sum(t ** (n - 1) * sum(B[n].values()) for n in B)
    U = np.eye(2 ** nq, dtype=complex)
    steps = 400
    dt = 1.0 / steps
    for s in range(steps):
        t = s * dt
        k1 = U @ Bt(t)
        k2 = (U + dt / 2 * k1) @ Bt(t + dt / 2)
        k3 = (U + dt / 2 * k2) @ Bt(t + dt / 2)
        k4 = (U + dt * k3) @ Bt(t + dt)
        U = U + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    H = sum(hv.values())
    w, V = np.linalg.eigh(H)
    target = V @ (np.exp(w) * (V.conj().T @ Omega))
    target /= np.linalg.norm(target)
    err_state = np.linalg.norm(U @ Omega - target)
    err_unit = opnorm(U.conj().T @ U - np.eye(2 ** nq))
    print(f"  (3.6) ||U(1)Omega - e^H Omega/||e^H Omega|| || = {err_state:.2e}, "
          f"||U^*U - I|| = {err_unit:.2e}")
    assert err_state < 1e-8 and err_unit < 1e-8
    # dressed defect of edge 0, weight-graded (backward equation)
    Q = np.eye(2 ** nq, dtype=complex) - edge_proj[0]
    Bj = {j: sum(B[j].values()) for j in B}
    W = [Q] + [np.zeros_like(Q) for _ in range(weights)]

    def rhs(tau, Ws):
        out = []
        for n in range(len(Ws)):
            acc = np.zeros_like(Q)
            for j in range(1, n + 1):
                if j in Bj:
                    acc -= tau ** (j - 1) * (Bj[j] @ Ws[n - j] - Ws[n - j] @ Bj[j])
            out.append(acc)
        return out

    tau, dtau = 1.0, -1.0 / steps
    for s in range(steps):
        k1 = rhs(tau, W)
        k2 = rhs(tau + dtau / 2, [w_ + dtau / 2 * k for w_, k in zip(W, k1)])
        k3 = rhs(tau + dtau / 2, [w_ + dtau / 2 * k for w_, k in zip(W, k2)])
        k4 = rhs(tau + dtau, [w_ + dtau * k for w_, k in zip(W, k3)])
        W = [w_ + dtau / 6 * (a + 2 * b_ + 2 * c + d_) for w_, a, b_, c, d_ in zip(W, k1, k2, k3, k4)]
        tau += dtau
    dressed = U @ Q @ U.conj().T
    resid = opnorm(sum(W) - dressed)
    e = np.e
    sn_bound = lambda n: 4 * e * h * (18 * e * D * h) ** (n - 1)
    print(f"  dressed defect: ||sum_(n<={weights}) Q_n - U Q U^*|| = {resid:.2e}")
    if 18 * e * D * h < 1:   # tail of (4.1) summable: compare with it
        tail = sn_bound(weights + 1) / (1 - 18 * e * D * h)
        print(f"    (tail bound from (4.1): {tail:.1e})")
        assert resid < tail
    for n in range(1, weights + 1):
        nrm = opnorm(W[n])
        print(f"    weight {n}: ||Q_n|| = {nrm:.3e}  <=  4eh(18eDh)^(n-1) = {sn_bound(n):.3e}")
        assert nrm <= sn_bound(n)
    return edges, W, nq


if __name__ == "__main__":
    # Triangle and 4-cycle at the paper's threshold eta*Delta = 1/64 (Delta = 2).
    eta = 1 / 128
    h_thr = np.log1p(eta) / 4
    check_graph("triangle, threshold", 3, [(0, 1), (1, 2), (0, 2)], h_thr)
    check_graph("4-cycle, threshold", 4, [(0, 1), (1, 2), (2, 3), (0, 3)], h_thr)
    # Stress test with a larger filter (series still convergent: 16Dh < 1).
    check_graph("triangle, h=0.015", 3, [(0, 1), (1, 2), (0, 2)], 0.015)
    # Locality of the weight parts on the path 0-1-2-3-4, seed edge (0,1):
    # the weight-n part acts only on edges with an endpoint within distance n-1
    # of {0,1}, i.e. not on edges (j,j+1) with j >= n+1.
    edges, W, nq = check_graph("path P5, h=0.015", 5, [(0, 1), (1, 2), (2, 3), (3, 4)], 0.015,
                               nmax=7, weights=3)
    for n in (1, 2):
        far = [ei for ei, (a, b) in enumerate(edges) if a >= n + 1]
        for ei in far:
            for q in (2 * ei, 2 * ei + 1):
                for P in (X, Y, Z):
                    Pq = embed(P, [q], nq)
                    assert opnorm(W[n] @ Pq - Pq @ W[n]) < 1e-9
        print(f"  weight-{n} part commutes with all Paulis on edges {[edges[e] for e in far]}  OK")
    print("all flow checks passed")
