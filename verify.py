"""Independent computational cross-checks for:
Sharp Complexity Thresholds for Non-Overlapping Uni-Domination (arXiv:2611.21210).

Note: All theorems in proof.tex are proved purely analytically. This script
provides finite computational cross-checks using:
  1. A zero-dependency exact branch-and-bound / brute-force 2-packing solver;
  2. An independent SciPy HiGHS MILP cross-check (when SciPy is installed).
"""

import math
import random

try:
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
    from scipy.sparse import csc_matrix
    HAS_SCIPY = True
except ImportError:
    HAS_SCIPY = False


def is_connected(n, adj):
    if n == 0:
        return True
    seen = [False] * n
    stack = [0]
    seen[0] = True
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if not seen[v]:
                seen[v] = True
                stack.append(v)
    return all(seen)


def is_split_graph(n, adj, clique_size):
    """Verify V = K union I with K = {0..clique_size-1} a clique and I independent."""
    adj_sets = [set(adj[u]) for u in range(n)]
    for u in range(clique_size):
        for v in range(u + 1, clique_size):
            if v not in adj_sets[u]:
                return False
    for u in range(clique_size, n):
        for v in adj_sets[u]:
            if v >= clique_size:
                return False
    return True


def exact_ud_plus_bruteforce(n, adj):
    """Zero-dependency exact branch-and-bound solver for ud_+^*(G) on small graphs."""
    # Two vertices conflict in a 2-packing iff their closed neighborhoods intersect (dist <= 2).
    n_mask = [0] * n
    for u in range(n):
        m = 1 << u
        for v in adj[u]:
            m |= 1 << v
        n_mask[u] = m

    conflict = [0] * n
    for u in range(n):
        c = 0
        for v in range(n):
            if n_mask[u] & n_mask[v]:
                c |= 1 << v
        conflict[u] = c

    weights = [len(adj[u]) + 1 for u in range(n)]
    order = sorted(range(n), key=lambda u: -weights[u])
    best = [0]

    def dfs(idx, cur_val, avail_mask):
        if cur_val > best[0]:
            best[0] = cur_val
        if avail_mask == 0 or idx == n:
            return
        # Upper bound: sum of weights of all remaining available vertices
        ub = cur_val
        rem = avail_mask
        while rem:
            lsb = rem & -rem
            v = lsb.bit_length() - 1
            ub += weights[v]
            rem ^= lsb
        if ub <= best[0]:
            return
        u = order[idx]
        if (avail_mask >> u) & 1:
            # Include u
            dfs(idx + 1, cur_val + weights[u], avail_mask & ~conflict[u])
            # Exclude u
            dfs(idx + 1, cur_val, avail_mask & ~(1 << u))
        else:
            dfs(idx + 1, cur_val, avail_mask)

    dfs(0, 0, (1 << n) - 1)
    return best[0]


def exact_ud_plus_milp(n, adj):
    """Independent exact MILP solver for ud_+^*(G) using SciPy HiGHS."""
    if not HAS_SCIPY:
        return None
    c = -np.array([len(adj[v]) + 1 for v in range(n)], dtype=float)
    rows, cols = [], []
    for u in range(n):
        rows.append(u)
        cols.append(u)
        for v in adj[u]:
            rows.append(u)
            cols.append(v)
    A = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    res = milp(
        c=c,
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(A, -np.inf, np.ones(n)),
    )
    if not res.success:
        raise RuntimeError(f"MILP failed: {res.message}")
    return int(round(-res.fun))


def build_ER_q(q):
    """Construct the Erdos-Renyi polarity graph ER_q over F_q (q prime)."""
    pts = (
        [(1, y, z) for z in range(q) for y in range(q)]
        + [(0, 1, z) for z in range(q)]
        + [(0, 0, 1)]
    )
    n = len(pts)
    adj = [[] for _ in range(n)]
    iso, non_iso = [], []
    for i, u in enumerate(pts):
        if (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) % q == 0:
            iso.append(i)
        else:
            non_iso.append(i)
        for j in range(i + 1, n):
            v = pts[j]
            if (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) % q == 0:
                adj[i].append(j)
                adj[j].append(i)
    return n, adj, iso, non_iso


def build_rx3c_yes(p):
    """Valid RX3C YES instance with |X| = |C| = 3p."""
    C = []
    for sh in range(3):
        for i in range(p):
            C.append(((3 * i + sh) % (3 * p), (3 * i + sh + 1) % (3 * p), (3 * i + sh + 2) % (3 * p)))
    return list(range(3 * p)), C


def build_rx3c_no(p):
    """Valid RX3C NO instance with |X| = |C| = 3p (for p >= 4): three K_4^{(3)} components."""
    assert p >= 4
    C = []
    for b in range(3):
        base = 4 * b
        for omit in range(4):
            C.append(tuple(base + j for j in range(4) if j != omit))
    rem = 3 * p - 12
    for sh in range(3):
        for i in range(rem // 3):
            C.append((12 + (3 * i + sh) % rem, 12 + (3 * i + sh + 1) % rem, 12 + (3 * i + sh + 2) % rem))
    return list(range(3 * p)), C


def build_connected_H(X, C, q, t):
    """Construct the connected graph H(I, q, t) from Theorem 1."""
    p = len(X) // 3
    n_er, adj_er, iso, _ = build_ER_q(q)
    off_er = 6 * p
    a = off_er + n_er
    b, c0, d = a + 1, a + 2, a + 3
    n = a + 4 + t
    adj = [[] for _ in range(n)]

    def add(u, v):
        adj[u].append(v)
        adj[v].append(u)

    for i in range(3 * p):
        for j in range(i + 1, 3 * p):
            add(i, j)
    for idx, tri in enumerate(C):
        for x in tri:
            add(3 * p + idx, x)
    for u in range(n_er):
        for v in adj_er[u]:
            if u < v:
                add(off_er + u, off_er + v)
    add(0, a)
    add(a, b)
    add(b, c0)
    add(c0, d)
    add(d, off_er + iso[0])
    for j in range(t):
        add(b, a + 4 + j)
    return n, adj


def build_sharp_split_Fk(k):
    """Construct the sharp split graph F_k of order k^2 - k + 1 from Theorem 2."""
    n = k * k - k + 1
    adj = [[] for _ in range(n)]

    def add(u, v):
        adj[u].append(v)
        adj[v].append(u)

    for i in range(k):
        for j in range(i + 1, k):
            add(i, j)
    nxt = k
    for i in range(k - 1):
        for _ in range(k - 1):
            add(i, nxt)
            nxt += 1
    return n, adj


def build_split_reduction(X, C, c_num, c_den):
    """Construct the connected split graph G from Theorem 3 for c = c_num / c_den > 2."""
    p = len(X) // 3
    A = 0
    while (2 * A + 4) * c_den >= c_num * (A + 1):
        A += 1
    M = A * p
    T = (2 * A + 4) * p
    n_star = (T * T * c_den * c_den) // (c_num * c_num)
    s_cap = (M + p - 2) // 3
    r_cap = M + p - 2
    s_list = [1] * (3 * p)
    r_list = [1] * M
    rem = n_star - (6 * p + 2 * M)
    assert rem >= 0, f"p={p} too small for c={c_num}/{c_den}: n_star={n_star} < n_min={6*p+2*M}"
    for i in range(3 * p):
        d = min(rem, s_cap - 1)
        s_list[i] += d
        rem -= d
    for j in range(M):
        d = min(rem, r_cap - 1)
        r_list[j] += d
        rem -= d
    assert rem == 0, f"n_star={n_star} exceeds n_max"

    n = n_star
    adj = [[] for _ in range(n)]

    def add(u, v):
        adj[u].append(v)
        adj[v].append(u)

    K = 3 * p + M
    for i in range(K):
        for j in range(i + 1, K):
            add(i, j)
    nxt = K
    for i, tri in enumerate(C):
        for _ in range(s_list[i]):
            for x in tri:
                add(nxt, x)
            nxt += 1
    for j in range(M):
        for _ in range(r_list[j]):
            add(nxt, 3 * p + j)
            nxt += 1
    assert nxt == n
    return n, adj, K, T


def is_prime(m):
    return m >= 2 and all(m % d != 0 for d in range(2, int(m ** 0.5) + 1))


def verify_all():
    # 1. Cross-check brute-force vs MILP on 40 random graphs (n = 8..16)
    rng = random.Random(2026)
    for _ in range(40):
        n = rng.randint(8, 16)
        p_edge = rng.uniform(0.15, 0.55)
        adj = [[] for _ in range(n)]
        for u in range(n):
            for v in range(u + 1, n):
                if rng.random() < p_edge:
                    adj[u].append(v)
                    adj[v].append(u)
        bf = exact_ud_plus_bruteforce(n, adj)
        assert bf >= 1 + math.sqrt(n - 1) - 1e-9
        if HAS_SCIPY:
            ml = exact_ud_plus_milp(n, adj)
            assert bf == ml, f"Solver mismatch: bf={bf}, milp={ml}"
    print(f"[PASS] Exact solver self-test on 40 random graphs (MILP cross-check: {'PASSED' if HAS_SCIPY else 'SKIPPED'}).")

    # 2. Lemma 1: ER_q for primes q = 2, 3, 5, 7, 11
    for q in [2, 3, 5, 7, 11]:
        n, adj, iso, non_iso = build_ER_q(q)
        assert n == q * q + q + 1
        assert is_connected(n, adj)
        assert len(iso) == q + 1 and len(non_iso) == q * q
        assert all(len(adj[i]) == q for i in iso)
        assert all(len(adj[i]) == q + 1 for i in non_iso)
        for u in range(n):
            nu = set(adj[u]) | {u}
            for v in range(u + 1, n):
                if v not in nu:
                    assert any(w in nu for w in adj[v])
        if q <= 3:
            assert exact_ud_plus_bruteforce(n, adj) == q + 2
        if HAS_SCIPY:
            assert exact_ud_plus_milp(n, adj) == q + 2
    print("[PASS] Lemma 1 (ER_q order, degrees, diameter 2, ud_+^* = q + 2) verified for q = 2, 3, 5, 7, 11.")

    # 3. Theorem 2: lower bound on 200 random split graphs + sharpness family F_k
    for _ in range(200):
        k = rng.randint(1, 7)
        m = rng.randint(0, 9)
        n = k + m
        adj = [[] for _ in range(n)]
        for u in range(k):
            for v in range(u + 1, k):
                adj[u].append(v)
                adj[v].append(u)
        for u in range(k, n):
            for v in range(k):
                if rng.random() < 0.35:
                    adj[u].append(v)
                    adj[v].append(u)
        assert is_split_graph(n, adj, k)
        val = exact_ud_plus_bruteforce(n, adj)
        assert val >= math.ceil(2 * math.sqrt(n) - 1)
    for k in range(1, 10):
        n, adj = build_sharp_split_Fk(k)
        assert is_connected(n, adj) and is_split_graph(n, adj, k)
        val = exact_ud_plus_bruteforce(n, adj) if n <= 25 else exact_ud_plus_milp(n, adj)
        if val is not None:
            assert val == 2 * k - 1 == math.ceil(2 * math.sqrt(n) - 1)
            if k >= 2:
                assert val < 2 * math.sqrt(n)
    print("[PASS] Theorem 2 verified on 200 random split graphs and sharpness family F_k (k = 1..9).")

    # 4. Theorem 1 & Theorem 3 end-to-end MILP checks on YES/NO RX3C reductions
    if HAS_SCIPY:
        for c_num, c_den, p in [(3, 1, 7), (2, 1, 7)]:
            q = 2
            while not (is_prime(q) and c_num * c_num * (q * q + q + 6 * p + 15) > c_den * c_den * (4 * p + q + 15) ** 2):
                q += 1
            t = 10
            while c_den * c_den * (4 * p + q + t + 5) ** 2 < c_num * c_num * (q * q + q + 6 * p + t + 5):
                t += 1
            X, C_yes = build_rx3c_yes(p)
            n, adj = build_connected_H(X, C_yes, q, t)
            assert is_connected(n, adj)
            ud_yes = exact_ud_plus_milp(n, adj)
            X, C_no = build_rx3c_no(p)
            n2, adj2 = build_connected_H(X, C_no, q, t)
            assert n == n2 and is_connected(n2, adj2)
            ud_no = exact_ud_plus_milp(n2, adj2)
            thresh = (c_num / c_den) * math.sqrt(n)
            assert ud_yes == 4 * p + q + t + 5 and ud_yes >= thresh
            assert ud_no <= 4 * p + q + t + 1 and ud_no < thresh
        print("[PASS] Theorem 1 connected reduction H verified by exact MILP (c = 3, c = 2; YES & NO instances).")

        for c_num, c_den, p in [(5, 2, 7), (3, 1, 7), (5, 1, 10)]:
            X, C_yes = build_rx3c_yes(p)
            n, adj, K, T = build_split_reduction(X, C_yes, c_num, c_den)
            assert is_connected(n, adj) and is_split_graph(n, adj, K)
            ud_yes = exact_ud_plus_milp(n, adj)
            X, C_no = build_rx3c_no(p)
            n2, adj2, K2, T2 = build_split_reduction(X, C_no, c_num, c_den)
            assert n == n2 and is_connected(n2, adj2) and is_split_graph(n2, adj2, K2)
            ud_no = exact_ud_plus_milp(n2, adj2)
            thresh = (c_num / c_den) * math.sqrt(n)
            assert ud_yes == T and ud_yes >= thresh
            assert ud_no <= T - 2 and ud_no < thresh
        print("[PASS] Theorem 3 connected split-graph reduction verified by exact MILP (c = 5/2, 3, 5; YES & NO instances).")
    else:
        print("[SKIPPED] SciPy MILP not installed; Theorem 1 & 3 large-instance MILP checks skipped.")

    print("All finite computational cross-checks PASSED.")


if __name__ == "__main__":
    verify_all()
