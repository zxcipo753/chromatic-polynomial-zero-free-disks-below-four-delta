#!/usr/bin/env python3
"""Companion exact-rational parameter certificate and finite-instance verifier
for:

    Improved zero-free disks for chromatic polynomials via centered forest
    cancellation and private-color weights

Run with Python 3.8 or later (standard library only). No certificate decision
uses floating-point arithmetic: all scalar inequalities are checked in exact
rational arithmetic (fractions.Fraction), and all finite-graph polynomial
identities and complex-circle checks use exact Gaussian rationals Q[i].

The analytical reductions, combinatorial bijections, convexity arguments, and
graph-size inductions are proved in the manuscript. This script verifies all
numerical parameter certificates and performs independent finite-graph sanity
checks using independent-set partition enumeration and exhaustive acyclic
orientation counting.
"""

from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial


def check(cond, msg):
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


def qf(val):
    return F(str(val)) if isinstance(val, int) else F(val)


def exp_lower(x, deg=40):
    """Exact rational lower bound for exp(x), x >= 0."""
    x = F(x)
    check(x >= 0, "exp_lower requires x >= 0")
    return sum((x**i) / factorial(i) for i in range(deg + 1))


def exp_upper(x, deg=40):
    """Exact rational upper bound for exp(x), 0 <= x < deg + 2."""
    x = F(x)
    check(0 <= x < deg + 2, "exp_upper requires 0 <= x < deg + 2")
    base = sum((x**i) / factorial(i) for i in range(deg + 1))
    tail = (x ** (deg + 1)) / factorial(deg + 1) / (1 - x / (deg + 2))
    return base + tail


def check_angular(c, m):
    """Verify (m / (2c)) * (4 + (4 - 3/c + 1/c^2)/(1 - 1/c)^3) <= 1."""
    r = F(1) / c
    check(c > 1, "angular check requires c > 1")
    lhs = m * (4 + (4 - 3 * r + r * r) / (1 - r) ** 3)
    check(lhs <= 2 * c, f"angular test failed for c={c}, m={m}")


# ---------------------------------------------------------------------------
# 1. Exact rational scalar certificates (Theorems 1, 2, 3, 4 and Prop. 5)
# ---------------------------------------------------------------------------

def verify_theorem1_general():
    """Theorem 1: |q| >= 3.827*(Delta - 1) for Delta >= 3 (and 3.827*Delta all Delta)."""
    b, h, c = map(qf, ("0.86", "2.3633", "3.827"))
    m_val = b / h
    check(exp_upper(b) < h, "Theorem 1: exp(b) < h")
    check_angular(c, F(1, 2))

    lk = F(1)
    h3 = F(0)
    l2 = None
    for k in range(2, 13):
        lk = (b ** (k - 1) + lk / c) / 2
        if k == 2:
            l2 = lk
        else:
            h3 += lk / factorial(k)
    # c * b >= 1 implies L_k <= b^(k-1) for all k >= 1 by induction
    check(c * b >= 1, "Theorem 1: c * b >= 1")
    h3 += (b**12) / factorial(13) / (1 - b / 14)
    h3_cap = qf("0.093")
    check(h3 < h3_cap, "Theorem 1: H3 < 0.093")

    j_val = l2 / 2 + h3_cap
    check(c * m_val * j_val <= 1, "Theorem 1: c * M * J <= 1")
    e_val = max(F(0), b - m_val - (1 / c - m_val * j_val) / c) / 2
    check(
        1 + 1 / m_val + max(F(0), e_val - 1 / c + 2 * h3_cap) / 2 <= c,
        "Theorem 1: main induction inequality",
    )
    check((exp_upper(F(3, 2) * b) - 1) / b < c, "Theorem 1: full-degree nonvanishing")
    check(c < qf("4.25"), "Theorem 1: beats 4.25")
    return c


def verify_theorem2_claw_free():
    """Theorem 2: |q| >= min(3.074, 2.625 + 0.458*kappa)*Delta for claw-free graphs."""
    b = qf("1.6")

    # Continuum envelope inequalities covering all real kappa in [0, 1]
    check_angular(qf("2.625"), F(1, 4))
    check(
        qf("3.083") * (b / qf("2.6")) * (b + 1 / qf("2.625")) / 8 < 1,
        "Theorem 2: uniform continuum c * M * J < 1",
    )
    check(
        ((b - b / qf("3.24")) / 2 - 1 / qf("3.083")) / 4 < qf("0.058"),
        "Theorem 2: uniform continuum pair excess < 0.058",
    )
    # Check algebraic identity 1 + 1/M = 1 + (2.6 + 0.64*kappa)/1.6 = 2.625 + 0.4*kappa
    check(1 + qf("2.6") / b == qf("2.625"), "Theorem 2: intercept identity")
    check(qf("0.64") / b == qf("0.4"), "Theorem 2: slope identity")
    check(qf("0.4") + qf("0.058") == qf("0.458"), "Theorem 2: linear bound identity")

    # Separate uniform claw-free certificate c = 3.074 (parameter kappa set to 1)
    h1 = 1 + b + b * b / 4
    check(h1 == qf("3.24"), "Theorem 2: h(1) == 3.24")
    m1 = b / h1
    c1 = qf("3.074")
    check_angular(c1, F(1, 4))
    j1 = (b + 1 / c1) / 8
    check(c1 * m1 * j1 < 1, "Theorem 2 (3.074): c * M * J < 1")
    e1 = max(F(0), b - m1 - (1 / c1 - m1 * j1) / c1) / 2
    check(
        1 + 1 / m1 + max(F(0), e1 - 1 / c1) / 4 <= c1,
        "Theorem 2 (3.074): main induction inequality",
    )

    # Exact comparison against the 10 positive-kappa entries in Fialho-Procacci Table 1
    fp_table = [
        ("0.1", "3.169627", "3.128158"),
        ("0.2", "3.285039", "3.214447"),
        ("0.3", "3.377769", "3.283304"),
        ("0.4", "3.457121", "3.341956"),
        ("0.5", "3.527398", "3.393730"),
        ("0.6", "3.591011", "3.440483"),
        ("0.7", "3.649470", "3.483371"),
        ("0.8", "3.703793", "3.523172"),
        ("0.9", "3.754706", "3.560437"),
        ("1.0", "3.802747", "3.595574"),
    ]
    for k_str, fp0, fp1 in fp_table:
        kap = qf(k_str)
        c_eff = min(qf("2.625") + qf("0.458") * kap, c1)
        check(c_eff < qf(fp0), f"Theorem 2: beats FP26 C0 at kappa={k_str}")
        check(c_eff < qf(fp1), f"Theorem 2: beats FP26 C1 at kappa={k_str}")
    return c1


def verify_theorem3_small_delta():
    """Theorem 3: Refined finite-Delta Table 1 bounds beating Bencs-Regts Table 1."""
    br_table = {3: "2.321", 4: "2.816", 5: "3.107", 6: "3.298", 20: "3.965", 100: "4.192"}
    # For Delta in {3, 4, 5, 6, 20}: verify F_d >= 1/t for 0 <= d < Delta,
    # sharp full-degree positivity F_Delta > 0, and crude full-degree bound Q0 > ((1+B)^Delta - 1)/B.
    specs = [
        (3, "2.080", "0.81"),
        (4, "2.535", "0.415"),
        (5, "2.805", "0.28"),
        (6, "2.985", "0.21"),
        (20, "3.607", "0.047"),
    ]
    for delta, k_str, b_str in specs:
        d_cap = delta - 1
        q0 = delta * qf(k_str)
        b_un = qf(b_str)
        t = b_un / (1 + b_un) ** d_cap
        a_cap = ((1 + b_un) ** d_cap - 1) / b_un
        ls = [F(0), F(1)]
        for k in range(2, delta + 1):
            ls.append((b_un ** (k - 1) + ls[-1] / q0) / 2)

        check(q0 >= 2 * delta, f"Theorem 3 Delta={delta}: Q0 >= 2*Delta")
        check(qf(k_str) < qf(br_table[delta]), f"Theorem 3 Delta={delta}: beats BR26")
        check(q0 > ((1 + b_un) ** delta - 1) / b_un, f"Theorem 3 Delta={delta}: crude full-degree")
        # Monotonicity of Q + i2*(1 - t*A/2)/Q on Q >= Q0 (since C = 1 - t*A/2 in (1/2, 1])
        c_coeff = 1 - t * a_cap / 2
        check(F(1, 2) < c_coeff <= 1, f"Theorem 3 Delta={delta}: 1 - t*A/2 in (1/2, 1]")
        check(q0 * q0 > comb(delta, 2) * c_coeff, f"Theorem 3 Delta={delta}: monotonicity Q >= Q0")

        for d in range(d_cap + 1):
            loss = comb(d, 2) * ((b_un - t) / 2 - c_coeff / q0)
            loss += sum(comb(d, k) * ls[k] for k in range(3, d + 1))
            check(q0 - d - max(F(0), loss) >= 1 / t, f"Theorem 3 Delta={delta}, d={d}: F_d >= 1/t")

        loss_full = comb(delta, 2) * ((b_un - t) / 2 - c_coeff / q0)
        loss_full += sum(comb(delta, k) * ls[k] for k in range(3, delta + 1))
        check(q0 - delta - max(F(0), loss_full) > 0, f"Theorem 3 Delta={delta}: sharp F_Delta > 0")

    # Delta = 100 comes directly from Theorem 1: 3.827 * 99 / 100 = 3.78873
    k100 = qf("3.827") * F(99, 100)
    check(k100 == qf("3.78873") and k100 < qf(br_table[100]), "Theorem 3 Delta=100")
    return True


def verify_theorem4_and_prop5_large_girth():
    """Theorem 4 (near-axis lemma + 3.590*Delta for g >= 21,000,002) and Prop. 5 (Table 2)."""
    # --- Near-positive-axis lemma (Delta >= 100) ---
    sin_q_max = qf("0.20") / qf("3.58")
    check(sin_q_max < qf("0.056"), "Near-axis: sin(arg q) < 0.056")
    check(1 - qf("0.056") ** 2 > qf("0.998") ** 2, "Near-axis: cos(arg q) > 0.998")

    sin_phi = qf("0.36")
    cos_phi_sq = 1 - sin_phi**2
    check(cos_phi_sq > qf("0.932") ** 2, "Near-axis: cos(phi) > 0.932")
    cos_2phi = 1 - 2 * sin_phi**2
    check(4 * sin_phi**2 * cos_phi_sq < qf("0.72") ** 2, "Near-axis: sin(2*phi) < 0.72")

    cos_sum_lb = qf("0.998") * cos_2phi - qf("0.056") * qf("0.72")
    sin_sum_ub = qf("0.056") * cos_2phi + qf("0.72")
    check(cos_sum_lb > qf("0.697"), "Near-axis: cos(arg q + 2*phi) > 0.697")
    check(sin_sum_ub < qf("0.776"), "Near-axis: sin(arg q + 2*phi) < 0.776")
    check(F(1, 2) * qf("3.6") * qf("0.5") ** 2 == qf("0.45"), "Near-axis: coeff sum == 0.45")

    extra_re = qf("0.45") * (qf("0.675") - qf("0.697") / 2)
    extra_im = qf("0.45") * (qf("0.675") + qf("0.776") / 2)
    check(extra_re < qf("0.148"), "Near-axis: extra_re < 0.148")
    check(extra_im < qf("0.480"), "Near-axis: extra_im < 0.480")
    check(qf("0.39") + qf("0.148") == qf("0.538"), "Near-axis: Re alpha slope")
    check(qf("0.09") + qf("0.480") == qf("0.570"), "Near-axis: Im alpha slope")

    re_min = qf("2.58") - qf("0.538")
    im_max = qf("0.20") + qf("0.570")
    check(re_min == qf("2.042") and re_min > 2, "Near-axis: Re(D_v)/Delta > 2")
    check(im_max == qf("0.77"), "Near-axis: |Im(D_v)|/Delta <= 0.77")
    check((im_max**2) * cos_phi_sq < (re_min * sin_phi) ** 2, "Near-axis: |arg R_v| <= phi")

    check(qf("2.58") > qf("0.538"), "Near-axis: monotonicity for s_v |R_v|")
    check(F(1) / qf("2.58") < qf("0.39"), "Near-axis: s_v |R_v| < 0.39")

    a_star = F(37, 114)
    num_max = qf("0.20") + qf("0.37") * a_star - qf("0.57") * a_star**2
    check(num_max < qf("0.261"), "Near-axis: numerator max < 0.261")
    check(num_max / (re_min**2) < qf("0.09"), "Near-axis: s_v |Im R_v| < 0.09")

    # Disk contraction endpoints for 0 <= y <= 1/2
    check(qf("0.932") - qf("0.0025") - F(1, 2) > 0, "Near-axis: |A_J(B)| <= 1")
    for y in (F(0), F(1, 2)):
        lhs_sq = 1 - 2 * qf("0.932") * y + y * y
        rhs = qf("1.35") * (qf("0.932") - qf("0.0025") - y)
        check(rhs > 0 and lhs_sq <= rhs * rhs, f"Near-axis: centered disk at y={y}")

    # --- Large-girth uniform bound 3.590*Delta < Delta / W(1/e) ---
    l_param = 1 + F(1, 10**6)
    eps = l_param - 1
    c_star = qf("3.590")
    check(l_param * exp_upper(1 + 1 / qf("3.6") + eps) < qf("3.6"), "Theorem 4: c' >= 3.6")
    check(l_param * F(98, 99) * exp_upper(1 + 1 / c_star + eps) < c_star, "Theorem 4: Delta < 100")
    check(
        l_param * exp_upper(1 + (1 - F(1, 648)) / c_star + eps) < c_star,
        "Theorem 4: off-axis case",
    )
    check(c_star * c_star - qf("0.20") ** 2 > qf("3.58") ** 2, "Theorem 4: near-axis overlap")
    # Strict break of Lambert-W barrier: c_star < 1/W(1/e) <=> c_star < exp(1 + 1/c_star)
    check(c_star < exp_lower(1 + F(1) / c_star), "Theorem 4: strictly below 1/W(1/e)")
    check(2**21 > 2 * 10**6, "Theorem 4: g >= 21,000,002 tail bound")

    # --- Proposition 5: Finite-Delta large-girth Table 2 vs Bencs-Regts Table 2 ---
    br_girth = {3: "1.944", 4: "2.364", 5: "2.612", 6: "2.776", 20: "3.348", 100: "3.547"}
    for delta, k_str in zip(
        (3, 4, 5, 6, 20, 100),
        ("1.943", "2.363", "2.611", "2.775", "3.347", "3.546"),
    ):
        d_cap = delta - 1
        q0 = delta * qf(k_str)
        check(qf(k_str) < qf(br_girth[delta]), f"Prop 5 Delta={delta}: beats BR26 Table 2")
        check(
            q0 * (1 - F(1) / q0) ** d_cap > F(d_cap**d_cap, (d_cap - 1) ** (d_cap - 1)),
            f"Prop 5 Delta={delta}: tree criterion",
        )
    return c_star


# ---------------------------------------------------------------------------
# 2. Independent finite-graph & private-weight checks over exact Q[i]
# ---------------------------------------------------------------------------

class QI:
    """Exact Gaussian rational a + b*i with a, b in Fraction."""

    __slots__ = ("re", "im")

    def __init__(self, re, im=0):
        self.re = F(re)
        self.im = F(im)

    def __add__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        return QI(self.re + o.re, self.im + o.im)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        return QI(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return QI(o).__sub__(self)

    def __neg__(self):
        return QI(-self.re, -self.im)

    def __mul__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        return QI(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        den = o.re * o.re + o.im * o.im
        check(den != 0, "QI division by zero")
        return QI(
            (self.re * o.re + self.im * o.im) / den,
            (self.im * o.re - self.re * o.im) / den,
        )

    def __eq__(self, o):
        o = o if isinstance(o, QI) else QI(o)
        return self.re == o.re and self.im == o.im

    def norm2(self):
        return self.re * self.re + self.im * self.im


def falling_pow(q, k):
    res = QI(1)
    for j in range(k):
        res = res * (q - j)
    return res


def chrom_poly_partition(n, edges, q):
    """Ground-truth chromatic polynomial via independent-set partitions."""
    if n == 0:
        return QI(1)
    adj_mask = [0] * n
    for u, v in edges:
        adj_mask[u] |= 1 << v
        adj_mask[v] |= 1 << u

    indep = [False] * (1 << n)
    indep[0] = True
    for mask in range(1, 1 << n):
        lsb = mask & -mask
        v = lsb.bit_length() - 1
        rest = mask ^ lsb
        if indep[rest] and (adj_mask[v] & rest) == 0:
            indep[mask] = True

    dp = [None] * (1 << n)
    dp[0] = {0: 1}
    for mask in range(1, 1 << n):
        lsb = mask & -mask
        rem_bits = mask ^ lsb
        cur = {}
        sub = rem_bits
        while True:
            block = sub | lsb
            if indep[block]:
                prev = dp[mask ^ block]
                for k, cnt in prev.items():
                    cur[k + 1] = cur.get(k + 1, 0) + cnt
            if sub == 0:
                break
            sub = (sub - 1) & rem_bits
        dp[mask] = cur

    ans = QI(0)
    for k, cnt in dp[(1 << n) - 1].items():
        ans = ans + cnt * falling_pow(q, k)
    return ans


def induced_subgraph(n, edges, keep_verts):
    keep = sorted(keep_verts)
    idx = {v: i for i, v in enumerate(keep)}
    new_edges = [(idx[u], idx[v]) for u, v in edges if u in idx and v in idx]
    return len(keep), new_edges


def contract_independent_set(n, edges, u_set):
    """Identify an independent subset u_set into one vertex and simplify parallel edges."""
    u_sorted = sorted(u_set)
    u0 = u_sorted[0]
    uset = set(u_sorted)
    verts = [v for v in range(n) if v not in uset or v == u0]
    idx = {v: i for i, v in enumerate(verts)}
    new_edges = set()
    for a, b in edges:
        aa = u0 if a in uset else a
        bb = u0 if b in uset else b
        if aa != bb:
            ia, ib = idx[aa], idx[bb]
            new_edges.add((min(ia, ib), max(ia, ib)))
    return len(verts), sorted(new_edges)


def is_claw_free_graph(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    for v in range(n):
        for a, b, c in combinations(sorted(adj[v]), 3):
            if b not in adj[a] and c not in adj[a] and c not in adj[b]:
                return False
    return True


def count_ao(n, edges, unique_sink=None):
    """Exact count of acyclic orientations (optionally with a specified unique sink)."""
    if n == 0:
        return 1 if unique_sink is None else 0
    m = len(edges)
    adj_all = [[] for _ in range(n)]
    for u, v in edges:
        adj_all[u].append(v)
        adj_all[v].append(u)
    if unique_sink is not None:
        seen = {unique_sink}
        stack = [unique_sink]
        while stack:
            x = stack.pop()
            for y in adj_all[x]:
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        if len(seen) != n:
            return 0
    total = 0
    for bits in range(1 << m):
        out_deg = [0] * n
        out_adj = [[] for _ in range(n)]
        for i, (u, v) in enumerate(edges):
            if (bits >> i) & 1:
                out_adj[u].append(v)
                out_deg[u] += 1
            else:
                out_adj[v].append(u)
                out_deg[v] += 1
        if unique_sink is not None:
            if out_deg[unique_sink] != 0:
                continue
            if any(out_deg[v] == 0 for v in range(n) if v != unique_sink):
                continue
        deg = list(out_deg)
        in_adj = [[] for _ in range(n)]
        for u in range(n):
            for v in out_adj[u]:
                in_adj[v].append(u)
        stack = [v for v in range(n) if deg[v] == 0]
        removed = 0
        while stack:
            w = stack.pop()
            removed += 1
            for p in in_adj[w]:
                deg[p] -= 1
                if deg[p] == 0:
                    stack.append(p)
        if removed == n:
            total += 1
    return total


def test_finite_graphs_and_identities():
    graphs = [
        ("K3", 3, [(0, 1), (1, 2), (0, 2)], True),
        ("K4", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)], True),
        ("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)], True),
        ("C5", 5, [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0)], True),
        ("K4-e", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3)], True),
        ("K1,3", 4, [(0, 1), (0, 2), (0, 3)], False),
        ("K2,3", 5, [(0, 2), (0, 3), (0, 4), (1, 2), (1, 3), (1, 4)], False),
        ("prism", 6, [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (0, 3), (1, 4), (2, 5)], True),
        ("bridge_tri", 6, [(0, 1), (1, 2), (0, 2), (3, 4), (4, 5), (3, 5), (2, 3)], True),
        ("W5", 6, [(0, 1), (0, 2), (0, 3), (0, 4), (0, 5), (1, 2), (2, 3), (3, 4), (4, 5), (5, 1)], True),
    ]

    def circle_pts(radius):
        pts = [QI(radius, 0), QI(-radius, 0)]
        for a in (F(1, 3), F(1, 1), F(-2, 1)):
            pts.append(
                QI(radius * (1 - a * a) / (1 + a * a), radius * 2 * a / (1 + a * a))
            )
        return pts

    tested_pairs = 0
    tested_triples = 0
    tested_edge_hits = 0
    tested_claw_free_graphs = 0

    for name, n, edges, declared_cf in graphs:
        check(is_claw_free_graph(n, edges) == declared_cf, f"claw-free flag mismatch on {name}")
        adj = [set() for _ in range(n)]
        for u, v in edges:
            adj[u].add(v)
            adj[v].add(u)
        delta = max((len(adj[v]) for v in range(n)), default=0)

        # 1) Chromatic convolution identity chi_J(q-1) = sum (-1)^|L| ao(J[L]) chi_{J-L}(q)
        if n <= 5:
            q_test = QI(F(11, 2), F(3, 2))
            lhs = chrom_poly_partition(n, edges, q_test - 1)
            rhs = QI(0)
            for mask in range(1 << n):
                l_verts = [v for v in range(n) if (mask >> v) & 1]
                rem_verts = [v for v in range(n) if not ((mask >> v) & 1)]
                nl, el = induced_subgraph(n, edges, l_verts)
                nr, er = induced_subgraph(n, edges, rem_verts)
                ao_l = count_ao(nl, el, unique_sink=None)
                sign = -1 if (len(l_verts) & 1) else 1
                rhs = rhs + sign * ao_l * chrom_poly_partition(nr, er, q_test)
            check(lhs == rhs, f"convolution identity failed on {name}")

        # 2) Edge-hitting identity chi_G/chi_H - (1 - 1/q) = bad_hit_sum
        if n <= 5 or name == "bridge_tri":
            q_test = QI(F(13, 2), F(-5, 3))
            edge_list = edges if n <= 5 else [(2, 3), (0, 1)]
            for e_u, e_v in edge_list:
                h_edges = [e for e in edges if e != (e_u, e_v)]
                chi_g = chrom_poly_partition(n, edges, q_test)
                chi_h = chrom_poly_partition(n, h_edges, q_test)
                h_adj = [set() for _ in range(n)]
                for a, b in h_edges:
                    h_adj[a].add(b)
                    h_adj[b].add(a)
                nv_h = h_adj[e_v]
                hit_sum = QI(0)
                hit_count = 0
                for mask in range(1 << n):
                    if not ((mask >> e_u) & 1):
                        continue
                    s_verts = [w for w in range(n) if (mask >> w) & 1]
                    if not any(w in nv_h for w in s_verts):
                        continue
                    ns, es = induced_subgraph(n, h_edges, s_verts)
                    ao_s = count_ao(ns, es, unique_sink=s_verts.index(e_u))
                    if ao_s == 0:
                        continue
                    hit_count += 1
                    rem = [w for w in range(n) if not ((mask >> w) & 1)]
                    nr, er = induced_subgraph(n, h_edges, rem)
                    sign = -1 if ((len(s_verts) - 1) & 1) else 1
                    hit_sum = hit_sum + sign * ao_s * (chrom_poly_partition(nr, er, q_test) / chi_h)
                if name == "bridge_tri" and (e_u, e_v) == (2, 3):
                    check(hit_count == 0, "bridge must have empty hit sum")
                check(
                    chi_g / chi_h - (QI(1) - QI(1) / q_test) == hit_sum,
                    f"edge-hitting identity failed on {name} edge {(e_u, e_v)}",
                )
                tested_edge_hits += 1

        # 3) Restricted forest rules, inclusion-exclusion, and pair half-sum identity
        if n <= 5:
            q_test = QI(F(15, 2), F(2, 1))
            for piv in range(n):
                rem_v = [w for w in range(n) if w != piv]
                nh, eh = induced_subgraph(n, edges, rem_v)
                rmap = {old: i for i, old in enumerate(rem_v)}
                h_adj = [set() for _ in range(nh)]
                for a, b in eh:
                    h_adj[a].add(b)
                    h_adj[b].add(a)
                nb_h = [rmap[w] for w in sorted(adj[piv])]
                chi_h = chrom_poly_partition(nh, eh, q_test)
                chi_g = chrom_poly_partition(n, edges, q_test)

                def eval_forest(avail_mask, roots, expand_last):
                    if not roots or (len(roots) == 1 and not expand_last):
                        rem = [w for w in range(nh) if (avail_mask >> w) & 1]
                        nr, er = induced_subgraph(nh, eh, rem)
                        return chrom_poly_partition(nr, er, q_test) / chi_h
                    r0 = roots[0]
                    later = roots[1:]
                    forb = 0
                    for lr in later:
                        forb |= 1 << lr
                        for nbw in h_adj[lr]:
                            forb |= 1 << nbw
                    allowed = avail_mask & ~forb
                    check((allowed >> r0) & 1, "root must be allowed")
                    other = allowed ^ (1 << r0)
                    tot = QI(0)
                    sub = other
                    while True:
                        smask = sub | (1 << r0)
                        sv = [w for w in range(nh) if (smask >> w) & 1]
                        ns, es = induced_subgraph(nh, eh, sv)
                        ao_s = count_ao(ns, es, unique_sink=sv.index(r0))
                        if ao_s:
                            sign = -1 if ((len(sv) - 1) & 1) else 1
                            tot = tot + sign * ao_s * eval_forest(avail_mask ^ smask, later, expand_last)
                        if sub == 0:
                            break
                        sub = (sub - 1) & other
                    return tot

                inc_exc = q_test - len(nb_h)
                for k in range(2, len(nb_h) + 1):
                    for u_tup in combinations(nb_h, k):
                        if any(b in h_adj[a] for a, b in combinations(u_tup, 2)):
                            continue
                        nc, ec = contract_independent_set(nh, eh, u_tup)
                        p_true = chrom_poly_partition(nc, ec, q_test) / chi_h
                        inc_exc = inc_exc + ((-1) ** k) * p_true

                        f_all = eval_forest((1 << nh) - 1, list(u_tup), expand_last=True)
                        f_part = eval_forest((1 << nh) - 1, list(u_tup), expand_last=False)
                        check(f_all == p_true / q_test, f"all-roots rule failed {name}")
                        check(f_part == p_true, f"last-unexpanded rule failed {name}")
                        if k == 2:
                            tested_pairs += 1
                            u0, w0 = u_tup
                            r_hu = (
                                chrom_poly_partition(
                                    *induced_subgraph(nh, eh, [x for x in range(nh) if x != u0]),
                                    q_test,
                                )
                                / chi_h
                            )
                            nw_closed = set(h_adj[w0]) | {w0}
                            diff_sum = QI(0)
                            for mask in range(1 << nh):
                                if not ((mask >> u0) & 1):
                                    continue
                                sv = [x for x in range(nh) if (mask >> x) & 1]
                                if len(sv) < 2:
                                    continue
                                ns, es = induced_subgraph(nh, eh, sv)
                                ao_s = count_ao(ns, es, unique_sink=sv.index(u0))
                                if not ao_s:
                                    continue
                                rem = [x for x in range(nh) if not ((mask >> x) & 1)]
                                nr, er = induced_subgraph(nh, eh, rem)
                                term = (
                                    (-1 if ((len(sv) - 1) & 1) else 1)
                                    * ao_s
                                    * (chrom_poly_partition(nr, er, q_test) / chi_h)
                                )
                                is_good = all(x not in nw_closed for x in sv)
                                diff_sum = diff_sum + (term if is_good else -term)
                            check(
                                2 * p_true - QI(1) / q_test - r_hu == diff_sum,
                                f"pair half-sum identity failed on {name}",
                            )
                        elif k == 3:
                            tested_triples += 1
                check(chi_g / chi_h == inc_exc, f"inclusion-exclusion failed on {name}")

        # 4) Complex-circle induction invariants for Theorem 1 (general) and Theorem 2 (claw-free)
        c_gen = qf("3.827")
        b_gen, h_gen = qf("0.86"), qf("2.3633")
        m_gen = b_gen / h_gen
        j_gen = (b_gen + 1 / c_gen) / 4 + qf("0.093")
        n_scale = F(delta - 1) if delta >= 3 else F(max(delta, 1))
        for q_pt in circle_pts(c_gen * n_scale):
            chi_g = chrom_poly_partition(n, edges, q_pt)
            check(chi_g != QI(0), f"general nonvanishing failed on {name}")
            for v in range(n):
                if len(adj[v]) > n_scale:
                    continue
                rem = [w for w in range(n) if w != v]
                chi_hv = chrom_poly_partition(*induced_subgraph(n, edges, rem), q_pt)
                r_gv = chi_hv / chi_g
                d_gv = chi_g / chi_hv
                check(r_gv.norm2() <= (m_gen / n_scale) ** 2, f"general |R| bound on {name}")
                alpha = F(len(adj[v])) / n_scale
                dev = (d_gv - q_pt + len(adj[v])) / n_scale
                check(dev.norm2() <= (j_gen * alpha * alpha) ** 2, f"general center dev on {name}")

        if declared_cf and delta >= 1:
            tested_claw_free_graphs += 1
            c_cf = qf("3.074")
            b_cf, h_cf = qf("1.6"), qf("3.24")
            m_cf = b_cf / h_cf
            j_cf = (b_cf + 1 / c_cf) / 8
            n_cf = F(delta)
            for q_pt in circle_pts(c_cf * n_cf):
                chi_g = chrom_poly_partition(n, edges, q_pt)
                check(chi_g != QI(0), f"claw-free nonvanishing failed on {name}")
                for v in range(n):
                    rem = [w for w in range(n) if w != v]
                    chi_hv = chrom_poly_partition(*induced_subgraph(n, edges, rem), q_pt)
                    r_gv = chi_hv / chi_g
                    d_gv = chi_g / chi_hv
                    check(r_gv.norm2() <= (m_cf / n_cf) ** 2, f"claw-free |R| bound on {name}")
                    alpha = F(len(adj[v])) / n_cf
                    dev = (d_gv - q_pt + len(adj[v])) / n_cf
                    check(dev.norm2() <= (j_cf * alpha * alpha) ** 2, f"claw-free center dev on {name}")

    return tested_pairs, tested_triples, tested_edge_hits, tested_claw_free_graphs


def eval_private_Z(n, edges, forbid_set, s_vec, q):
    """Independent ground-truth evaluation of Z_J(B; s) from its combinatorial definition."""
    adj_mask = [0] * n
    for u, v in edges:
        adj_mask[u] |= 1 << v
        adj_mask[v] |= 1 << u

    ans = QI(0)
    for p_mask in range(1 << n):
        w_priv = F(1)
        for v in range(n):
            if (p_mask >> v) & 1:
                w_priv *= -s_vec[v]
        if w_priv == 0:
            continue
        rem_verts = [v for v in range(n) if not ((p_mask >> v) & 1)]
        elig = [v for v in rem_verts if v not in forbid_set]
        sub_tot = QI(0)
        for i_bits in range(1 << len(elig)):
            i_set = [elig[k] for k in range(len(elig)) if (i_bits >> k) & 1]
            ok = True
            for a, b in combinations(i_set, 2):
                if (adj_mask[a] >> b) & 1:
                    ok = False
                    break
            if not ok:
                continue
            i_set_s = set(i_set)
            rest = [v for v in rem_verts if v not in i_set_s]
            nr, er = induced_subgraph(n, edges, rest)
            sub_tot = sub_tot + chrom_poly_partition(nr, er, q - 1)
        ans = ans + w_priv * sub_tot
    return ans


def test_private_weight_states():
    """Verify the private-weight identities and disk bounds on small graphs under Delta = 100."""
    delta = 100
    sin_phi = qf("0.36")
    cos_phi_sq = 1 - sin_phi**2
    q_points = [
        QI(delta * qf("3.59"), delta * qf("0.10")),
        QI(delta * qf("3.585"), delta * qf("-0.19")),
        QI(delta * qf("3.595"), F(0)),
    ]
    test_cases = [
        ("K4-e", 4, [(0, 1), (0, 2), (0, 3), (1, 2), (2, 3)], [95, 96, 95, 96]),
        ("C4", 4, [(0, 1), (1, 2), (2, 3), (3, 0)], [0, 50, 96, 97]),
        ("K1,3", 4, [(0, 1), (0, 2), (0, 3)], [96, 98, 0, 97]),
    ]
    checked_states = 0
    for name, n, edges, s_base in test_cases:
        adj = [set() for _ in range(n)]
        for u, v in edges:
            adj[u].add(v)
            adj[v].add(u)
        for q_pt in q_points:
            check(q_pt.re >= delta * qf("3.58"), "near-axis Re(q) domain")
            check(q_pt.norm2() <= (delta * qf("3.6")) ** 2, "near-axis |q| domain")
            check(abs(q_pt.im) <= delta * qf("0.20"), "near-axis |Im(q)| domain")

            z_plain = eval_private_Z(n, edges, set(), s_base, q_pt)
            check(z_plain != QI(0), f"Z_J != 0 on {name}")

            for v in range(n):
                check(s_base[v] + len(adj[v]) <= delta, "plain slot budget")
                rem = [w for w in range(n) if w != v]
                nh, eh = induced_subgraph(n, edges, rem)
                rmap = {old: i for i, old in enumerate(rem)}
                s_h = [s_base[w] for w in rem]
                z_h = eval_private_Z(nh, eh, set(), s_h, q_pt)
                r_v = z_h / z_plain
                d_v = z_plain / z_h

                check(r_v.norm2() <= (qf("0.5") / delta) ** 2, f"|R_v| bound on {name}")
                check(r_v.re > 0, f"Re(R_v) > 0 on {name}")
                check((r_v.im**2) * cos_phi_sq <= (r_v.re * sin_phi) ** 2, f"|arg R_v| on {name}")
                check((s_base[v] ** 2) * r_v.norm2() <= qf("0.39") ** 2, f"s_v |R_v| on {name}")
                check(s_base[v] * abs(r_v.im) <= qf("0.09"), f"s_v |Im R_v| on {name}")

                nb_list = sorted(rmap[w] for w in adj[v])
                h_adj = [set() for _ in range(nh)]
                for a, b in eh:
                    h_adj[a].add(b)
                    h_adj[b].add(a)
                rhs = q_pt - s_base[v] - len(nb_list)
                for i_idx, ui in enumerate(nb_list):
                    rem_ui = [x for x in range(nh) if x != ui]
                    n1, e1 = induced_subgraph(nh, eh, rem_ui)
                    m1 = {old: k for k, old in enumerate(rem_ui)}
                    s1 = [s_h[x] for x in rem_ui]
                    z_hui = eval_private_Z(n1, e1, set(), s1, q_pt)
                    r_hui = z_hui / z_h
                    rhs = rhs - s_h[ui] * r_hui
                    b_i = nb_list[:i_idx]
                    n_i = h_adj[ui]
                    tested_prev = []
                    for uj in b_i:
                        if uj in n_i:
                            continue
                        uj1 = m1[uj]
                        rem_uij = [x for x in range(n1) if x != uj1]
                        n2, e2 = induced_subgraph(n1, e1, rem_uij)
                        m2 = {old: k for k, old in enumerate(rem_uij)}
                        s2 = [s1[x] for x in rem_uij]
                        z_huij = eval_private_Z(n2, e2, set(), s2, q_pt)
                        r_huij = z_huij / z_hui
                        forb_h = (n_i | set(tested_prev) | h_adj[uj]) - {ui, uj}
                        forb_2 = {m2[m1[x]] for x in forb_h}
                        a_ij = eval_private_Z(n2, e2, forb_2, s2, q_pt) / z_huij
                        rhs = rhs + q_pt * r_hui * r_huij * a_ij
                        tested_prev.append(uj)
                check(d_v == rhs, f"private-weight D_v identity failed on {name}")
                checked_states += 1

            for b_mask in range(1, 1 << n):
                b_set = {v for v in range(n) if (b_mask >> v) & 1}
                if any(s_base[v] + len(adj[v]) + 1 > delta for v in b_set):
                    continue
                z_b = eval_private_Z(n, edges, b_set, s_base, q_pt)
                a_b = z_b / z_plain
                check(a_b.norm2() <= 1, f"|A_J(B)| <= 1 on {name}")
                check((a_b - F(1, 2)).norm2() <= qf("0.675") ** 2, f"|A_J(B)-1/2| on {name}")
                u = min(b_set)
                b_prime = b_set - {u}
                s_shift = list(s_base)
                s_shift[u] += 1
                z_shift = eval_private_Z(n, edges, b_prime, s_shift, q_pt)
                rem_u = [w for w in range(n) if w != u]
                nu, eu = induced_subgraph(n, edges, rem_u)
                mu = {old: k for k, old in enumerate(rem_u)}
                s_u = [s_base[w] for w in rem_u]
                z_u_bp = eval_private_Z(nu, eu, {mu[w] for w in b_prime}, s_u, q_pt)
                z_u_bpn = eval_private_Z(nu, eu, {mu[w] for w in (b_prime | adj[u])}, s_u, q_pt)
                check(z_b == z_shift + z_u_bp - z_u_bpn, f"private shift identity on {name}")
                checked_states += 1
    return checked_states


def main():
    c_gen = verify_theorem1_general()
    c_cf = verify_theorem2_claw_free()
    verify_theorem3_small_delta()
    c_girth = verify_theorem4_and_prop5_large_girth()
    pairs, triples, edge_hits, cf_graphs = test_finite_graphs_and_identities()
    priv_states = test_private_weight_states()

    print(f"Theorem 1 (general): certified |q| >= {c_gen}*(Delta - 1) [Delta >= 3]")
    print(f"Theorem 2 (claw-free): certified |q| >= min({c_cf}, 2.625 + 0.458*kappa)*Delta")
    print("Theorem 3 (small Delta): certified K3<=2.080, K4<=2.535, K5<=2.805, K6<=2.985, K20<=3.607, K100<=3.78873")
    print(f"Theorem 4 & Prop 5 (large girth): certified |q| >= {c_girth}*Delta (< 1/W(1/e), g >= 21000002) and Table 2")
    print(
        f"Finite-graph checks: {pairs} pairs, {triples} triples, {edge_hits} edge-hit identities, "
        f"{cf_graphs} claw-free graphs (incl. C4, W5), {priv_states} private-weight states"
    )
    print("PASS")


if __name__ == "__main__":
    main()
