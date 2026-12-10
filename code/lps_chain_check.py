"""Verification script for the SU(2) chain and the LPS section of SpectralAdmissibility.

Reproduces every number used in Sections 9-10 and in the chain statements:

1. Subgroups (exhaustive search, every prime q <= 31):
   - Q8 embeds in SL(2,F_q) for every odd q, and in PSL(2,F_q) for no q;
   - 2I = SL(2,5) embeds in SL(2,F_q), and A5 in PSL(2,F_q), exactly for q = 5 or q = +-1 (mod 10).
2. LPS quaternions viewed in SU(2) (p = 5, 13, 17, 29):
   - the operator T_j = sum_g pi_j(g) on the spin-j space V_j is scalar for j <= 3/2 and not scalar for
     2 <= j <= floor(p/2);
   - mu_j = tr(T_j)/(2j+1) equals the character formula of eq. (mu-lps-su2).
3. Table tab:lps-chain: lambda_{1/2}, lambda_max = max_{1/2 < j <= floor(p/2)} lambda_j and R_p for
   p = 5, 13, 17, 29, 61, 89, with the Ramanujan-window comparison.
4. Proposition lps-hierarchy for every prime p = 1 (mod 4), p <= 109, and for ALL j > 1/2:
   |mu_j| <= B_p/(2j+1) with B_p = sum_g 1/sin(phi_g), so lambda_j > lambda_{1/2} for 2j+1 > B_p/mu_{1/2};
   the finitely many smaller j are checked directly.

5. kappa_j = mu_j/|S| on 2I with S = 10a u 10b (classes of real part cos(pi/5) and cos(3pi/5), 12 each), and
   the facts used for Omega_5: det = 5 = 0 in F_5 and |Omega_5| = 6.
6. Individual eigenvalues of T_j exceeding mu_1/2 (the ordering of Prop. lps-hierarchy holds for averages only):
   p = 37, j = 15 and p = 41, j = 17/2.

Deterministic; no randomness. Run: python code/lps_chain_check.py
"""
import itertools
from math import comb, sqrt, acos, sin, floor, ceil

import numpy as np


# ---------------------------------------------------------------- 1. subgroups of SL(2,q), PSL(2,q)

def _mul(x, y, q):
    a, b, c, d = x
    e, f, g, h = y
    return ((a * e + b * g) % q, (a * f + b * h) % q, (c * e + d * g) % q, (c * f + d * h) % q)


def _pow(x, n, q):
    r = (1, 0, 0, 1)
    for _ in range(n):
        r = _mul(r, x, q)
    return r


def _neg(x, q):
    return tuple((-v) % q for v in x)


def _inv(x, q):
    a, b, c, d = x
    return (d, (-b) % q, (-c) % q, a)


def subgroup_flags(q):
    I = (1, 0, 0, 1)
    mI = _neg(I, q)
    G = [x for x in itertools.product(range(q), repeat=4) if (x[0] * x[3] - x[1] * x[2]) % q == 1]
    ord4 = [x for x in G if _mul(x, x, q) == mI]
    ord6 = [x for x in G if _pow(x, 3, q) == mI]
    x0 = ord4[0]
    q8_sl = any(_mul(_mul(y, x0, q), _inv(y, q), q) == _inv(x0, q) and y not in (x0, _inv(x0, q)) for y in ord4)
    two_i_sl = 0
    for r in ord4:
        s = next((s for s in ord6 if _pow(_mul(r, s, q), 5, q) == I), None)
        if s is not None:
            grp, frontier = {I}, [I]
            while frontier:
                nxt = []
                for m in frontier:
                    for g in (r, s):
                        h = _mul(g, m, q)
                        if h not in grp:
                            grp.add(h)
                            nxt.append(h)
                frontier = nxt
            two_i_sl = len(grp)
            break
    canon = lambda x: min(x, _neg(x, q))
    P = sorted({canon(x) for x in G})
    pI = canon(I)
    ppow = lambda x, n: canon(_pow(x, n, q))
    pmul = lambda x, y: canon(_mul(x, y, q))
    p4 = [x for x in P if ppow(x, 2) != pI and ppow(x, 4) == pI]
    p2 = [x for x in P if x != pI and ppow(x, 2) == pI]
    p3 = [x for x in P if x != pI and ppow(x, 3) == pI]
    q8_psl = any(ppow(y, 2) == ppow(x, 2) and y not in (x, canon(_inv(x, q)))
                 and pmul(pmul(y, x), canon(_inv(y, q))) == canon(_inv(x, q)) for x in p4 for y in p4)
    a5_psl = any(ppow(pmul(x, y), 5) == pI for x in p2 for y in p3)
    return q8_sl, q8_psl, two_i_sl, a5_psl


# ---------------------------------------------------------------- 2-4. LPS quaternions in SU(2)

def omega(p):
    r = int(sqrt(p)) + 1
    return [(a, b, c, d) for a, b, c, d in itertools.product(range(-r, r + 1), repeat=4)
            if a * a + b * b + c * c + d * d == p and a > 0 and a % 2 == 1 and b % 2 == 0 and c % 2 == 0 and d % 2 == 0]


def mu(p, n):
    """mu_j for n = 2j: (1/(2j+1)) sum_g sin((2j+1) phi_g)/sin(phi_g), phi_g = arccos(a/sqrt p)."""
    return sum(sin((n + 1) * acos(a / sqrt(p))) / sin(acos(a / sqrt(p))) for (a, _b, _c, _d) in omega(p)) / (n + 1)


def spin_matrix(U, n):
    (u11, u12), (u21, u22) = U
    M = np.zeros((n + 1, n + 1), dtype=complex)
    for k in range(n + 1):
        px = np.array([1.0 + 0j])
        for _ in range(n - k):
            px = np.convolve(px, np.array([u11, u21]))
        for _ in range(k):
            px = np.convolve(px, np.array([u12, u22]))
        M[:, k] = px
    D = np.diag([sqrt(comb(n, k)) for k in range(n + 1)])
    return np.linalg.inv(D) @ M @ D


def su2(a, b, c, d, p):
    return np.array([[a + 1j * b, c + 1j * d], [-c + 1j * d, a - 1j * b]]) / sqrt(p)


def is_prime(n):
    return n > 1 and all(n % k for k in range(2, int(sqrt(n)) + 1))


if __name__ == "__main__":
    print("1. Subgroups: q, q mod 10, Q8<SL, Q8<PSL, |<r,s>| for 2I<SL (0 = none), A5<PSL")
    for q in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31]:
        print("  ", q, q % 10, *subgroup_flags(q))
    print("   Lagrange: 168 mod 27 =", 168 % 27)

    print("\n2. Scalarity of T_j on V_j (spread max(eig) - min(eig) per 2j = 1..2*floor(p/2))")
    for p in [5, 13, 17, 29]:
        gs = [su2(*w, p) for w in omega(p)]
        spreads, agree = [], True
        for n in range(1, 2 * floor(p / 2) + 1):
            T = sum(spin_matrix(g, n) for g in gs)
            ev = np.linalg.eigvals(T).real
            spreads.append(round(float(np.ptp(ev)), 4))
            agree &= abs(np.trace(T).real / (n + 1) - mu(p, n)) < 1e-9
        print(f"   p = {p}: |Omega_p| = {len(gs)}, trace formula agrees: {agree}, spreads: {spreads}")

    print("\n3. Table tab:lps-chain (lambda_j = (p+1) - mu_j; max over 1/2 < j <= floor(p/2))")
    for p in [5, 13, 17, 29, 61, 89]:
        lam_half = (p + 1) - mu(p, 1)
        lam = {n: (p + 1) - mu(p, n) for n in range(2, 2 * floor(p / 2) + 1)}
        nmax = max(lam, key=lam.get)
        R = sqrt(lam[nmax] / lam_half)
        bound = (sqrt(p) + 1) / (sqrt(p) - 1)
        print(f"   p = {p:3d}: lambda_1/2 = {lam_half:.3f}, lambda_max = {lam[nmax]:.3f} (j = {nmax/2}), R = {R:.3f};"
              f" Ramanujan window low = {(sqrt(p)-1)**2:.3f}, (sqrt p+1)/(sqrt p-1) = {bound:.3f},"
              f" R exceeds it: {R > bound}")

    print("\n4. Proposition lps-hierarchy for all j, primes p = 1 mod 4, p <= 109")
    for p in [n for n in range(5, 110) if is_prime(n) and n % 4 == 1]:
        m_half = mu(p, 1)
        B = sum(1 / sin(acos(a / sqrt(p))) for (a, *_r) in omega(p))
        n_cut = ceil(B / m_half)  # for 2j+1 > B/mu_1/2, |mu_j| < mu_1/2
        worst = max(mu(p, n) for n in range(2, n_cut + 1))
        print(f"   p = {p:3d}: mu_1/2 = {m_half:.4f}, tail cut 2j+1 > {B / m_half:.2f},"
              f" max mu_j below cut = {worst:.4f}, holds for all j: {worst < m_half}")

    print("\n5. kappa_j on 2I, S = 10a u 10b (|S| = 24); Omega_5 facts")
    for n in range(1, 6):
        m = sum(12 * sin((n + 1) * psi) / sin(psi) for psi in (3.141592653589793 / 5, 3 * 3.141592653589793 / 5)) / (n + 1)
        print(f"   j = {n/2}: mu = {m:.4f}, lambda = {24 - m:.4f}, kappa = {m/24:.4f}")
    print(f"   |Omega_5| = {len(omega(5))}, norms mod 5 = {sorted({(a*a+b*b+c*c+d*d) % 5 for (a,b,c,d) in omega(5)})}")
    print("\n6. Largest eigenvalue of T_j versus mu_1/2 (averages-only caveat)")
    for p, n in [(37, 30), (41, 17)]:
        T = sum(spin_matrix(su2(*w, p), n) for w in omega(p))
        print(f"   p = {p}, j = {n/2:g}: max eig T_j = {max(np.linalg.eigvals(T).real):.3f}, mu_1/2 = {mu(p, 1):.3f}")
