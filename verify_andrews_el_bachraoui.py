#!/usr/bin/env python3
"""
Complete symbolic and exact-integer verification for the proofs of
Conjectures 2, 3, 4, and 5 of George E. Andrews and Mohamed El Bachraoui,
"Certain positive q-series and inequalities for two-color partitions",
arXiv:2507.09276 (Arabian Journal of Mathematics 15(2), 551-560, 2026).

Author: Gaurang Kumar
"""

import math
import sympy as sp


# ---------------------------------------------------------------------------
# 1. Direct q-series computation from definitions (1.2) and (1.3)
# ---------------------------------------------------------------------------
def qpoch_series(a_pow: int, step: int, N: int) -> list[int]:
    poly = [0] * (N + 1)
    poly[0] = 1
    p = a_pow
    while p <= N:
        for i in range(N, p - 1, -1):
            poly[i] -= poly[i - p]
        p += step
    return poly


def inv_series(poly: list[int], N: int) -> list[int]:
    inv = [0] * (N + 1)
    inv[0] = 1
    for i in range(1, N + 1):
        s = 0
        for j in range(1, i + 1):
            if poly[j]:
                s += poly[j] * inv[i - j]
        inv[i] = -s
    return inv


def mul_series(a: list[int], b: list[int], N: int) -> list[int]:
    res = [0] * (N + 1)
    for i in range(N + 1):
        ai = a[i]
        if ai:
            for j in range(N + 1 - i):
                bj = b[j]
                if bj:
                    res[i + j] += ai * bj
    return res


def C_prime_direct(k: int, m: int, N: int) -> list[int]:
    res = [0] * (N + 1)
    n = 0
    while m * (2 * n + 1) <= N:
        shift = m * (2 * n + 1)
        M = N - shift
        num = mul_series(qpoch_series(2 * n + 2, 2, M),
                         qpoch_series(2 * n + 2 * k, 2, M), M)
        den1 = qpoch_series(2 * n + 1, 2, M)
        den = mul_series(den1, den1, M)
        term = mul_series(num, inv_series(den, M), M)
        for i in range(M + 1):
            res[shift + i] += term[i]
        n += 1
    return res


def D_prime_direct(k: int, m: int, N: int) -> list[int]:
    res = [0] * (N + 1)
    n = 0
    while m * (2 * n + 2) <= N:
        shift = m * (2 * n + 2)
        M = N - shift
        num = mul_series(qpoch_series(2 * n + 4, 2, M),
                         qpoch_series(2 * n + 2 + 2 * k, 2, M), M)
        den1 = qpoch_series(2 * n + 3, 2, M)
        den = mul_series(den1, den1, M)
        term = mul_series(num, inv_series(den, M), M)
        for i in range(M + 1):
            res[shift + i] += term[i]
        n += 1
    return res


# ---------------------------------------------------------------------------
# 2. Symbolic verification of all partial-fraction & Wallis identities
# ---------------------------------------------------------------------------
def verify_symbolic_identities():
    q, X = sp.symbols("q X")

    expected_R = {}
    for m in (2, 3, 4):
        num = sp.prod(1 - q ** (2 * j) * X for j in range(1, m))
        den = sp.prod(1 - q ** (2 * j + 1) * X for j in range(1, m))
        A0 = sp.cancel(sp.limit(num / den, X, sp.oo))
        rem = sp.cancel(num / den - A0)
        coeffs = []
        for j in range(1, m):
            val = sp.cancel(rem * (1 - q ** (2 * j + 1) * X)).subs(X, q ** (-(2 * j + 1)))
            coeffs.append((j, sp.cancel(val)))
        reconstructed = A0 + sum(c / (1 - q ** (2 * j + 1) * X) for j, c in coeffs)
        assert sp.simplify(reconstructed - num / den) == 0, f"X-partial-fraction failed for m={m}"

        S_coeff = sp.cancel(q ** m / (1 - q) * sum(c * q ** (-j) for j, c in coeffs))
        rat_part = sp.cancel(
            q ** m / (1 - q) * (
                A0 / (1 - q)
                - sum(
                    c * q ** (-j) * sum(q ** n / (1 - q ** (2 * n + 1)) for n in range(j))
                    for j, c in coeffs
                )
            )
        )
        expected_R[m] = (sp.apart(S_coeff, q), sp.apart(rat_part, q))

    assert sp.simplify(expected_R[2][0] - (-1)) == 0
    assert sp.simplify(expected_R[2][1] - 1 / (1 - q) ** 2) == 0

    R1_23 = -2 + 2 / (1 + q) - 1 / q
    R2_23 = -1 / (2 * (1 + q)) + 3 / (2 * (1 - q)) + 1 / (1 - q) ** 2 + 1 / q
    assert sp.simplify(expected_R[3][0] - R1_23) == 0
    assert sp.simplify(expected_R[3][1] - R2_23) == 0

    q3_R1_23 = -2 / (1 + q) + 2 / q - 2 / q ** 2 - 1 / q ** 4
    q3_R2_23 = 1 / (2 * (1 + q)) + 9 / (2 * (1 - q)) + 1 / (1 - q) ** 2 + 4 / q + 4 / q ** 2 + 2 / q ** 3 + 1 / q ** 4
    assert sp.simplify(R1_23 / q ** 3 - q3_R1_23) == 0
    assert sp.simplify(R2_23 / q ** 3 - q3_R2_23) == 0

    R1_24 = -3 + 1 / (1 + q ** 2) + 2 / (1 + q) - 2 / (1 + q) ** 2 - 1 / q ** 2
    R2_24 = -(1 + q) / (2 * (1 + q ** 2)) - 1 / (4 * (1 + q)) + 1 / (2 * (1 + q) ** 2) + 13 / (4 * (1 - q)) + 1 / (1 - q) ** 2 + 2 / q + 1 / q ** 2
    assert sp.simplify(expected_R[4][0] - R1_24) == 0
    assert sp.simplify(expected_R[4][1] - R2_24) == 0

    k = sp.Symbol("k", integer=True, positive=True)
    r_k = 16 ** (k - 1) * sp.factorial(k - 2) * sp.factorial(k - 1) ** 3 / (sp.pi * sp.factorial(2 * k - 2) ** 2)
    ratio = sp.simplify(r_k.subs(k, k + 1) / r_k)
    assert sp.simplify(ratio - 4 * k * (k - 1) / (2 * k - 1) ** 2) == 0
    print("[PASS] All SymPy symbolic identities (partial fractions & Wallis ratio) verified.")


# ---------------------------------------------------------------------------
# 3. Exact arithmetic functions & verification of all lemmas + finite ranges
# ---------------------------------------------------------------------------
def verify_all_conjectures():
    N_check = 4000
    M = N_check + 10

    S = [0] * M
    for d in range(1, 2 * M, 2):
        for prod in range(d, 2 * M, 2 * d):
            S[(prod - 1) // 2] += 1

    A = [0] * M
    B = [0] * M
    C = [0] * M
    cA = cB = 0
    for k in range(M):
        cA += ((-1) ** k) * S[k]
        A[k] = cA
        cB += cA
        B[k] = cB
    for n in range(M):
        C[n] = S[n] - (C[n - 2] if n >= 2 else 0)

    t2 = [0] * M
    tris = [a * (a + 1) // 2 for a in range(int(math.isqrt(2 * M)) + 2) if a * (a + 1) // 2 < M]
    for x in tris:
        for y in tris:
            if x + y < M:
                t2[x + y] += 1
    T_par = [0] * M
    for n in range(M):
        T_par[n] = t2[n] + (T_par[n - 2] if n >= 2 else 0)

    N_direct = 80
    c24_dir = C_prime_direct(2, 4, N_direct)
    d22_dir = D_prime_direct(2, 2, N_direct)
    d23_dir = D_prime_direct(2, 3, N_direct)

    for n in range(N_direct + 1):
        sgn = 1 if n % 2 == 0 else -1
        sgn2 = 1 if (n // 2) % 2 == 0 else -1
        c24_form = (4 * (n + 1) + 13 + 2 * sgn * (n + 1) - sgn - 2 * sgn2
                    + 4 * (-3 * S[n] - S[n + 2] + C[n] + 2 * sgn * A[n] - 2 * sgn * B[n])) // 4
        d22_form = (n + 3) - S[n + 2] - T_par[n]
        d23_form = (n + 5) + (1 if n % 2 == 0 else 0) - 2 * sgn * A[n] + 2 * S[n + 1] - 2 * S[n + 2] - S[n + 4] - T_par[n]
        assert c24_form == c24_dir[n], f"C'(2,4,{n}) mismatch"
        assert d22_form == d22_dir[n], f"D'(2,2,{n}) mismatch"
        assert d23_form == d23_dir[n], f"D'(2,3,{n}) mismatch"
    print(f"[PASS] Arithmetic formulas match direct q-series (1.2)-(1.3) identically for 0 <= n <= {N_direct}.")

    for n in range(N_check + 1):
        assert T_par[n] <= (math.pi / 4) * n + 1.25 * math.sqrt(2 * n + 0.5) + math.pi / 16 + 0.375
        assert abs(A[n]) <= math.sqrt(2 * n + 1) + 2
        assert abs(C[n]) <= 1.5 * math.sqrt(2 * n + 1) + 4
        U = (math.isqrt(2 * n + 1) - 1) // 2
        assert 0 <= B[n] <= (U + 1) ** 2 <= (n + 1) / 2.0 + math.sqrt(2 * n + 1) / 2.0 + 1e-12
    print(f"[PASS] Lemmas 1-3 verified on all 0 <= n <= {N_check}.")

    assert 0.5 * 1271 - 10.5 * math.sqrt(2 * 1271 + 1) - 2 * math.sqrt(2 * 1271 + 5) - 5 > 0
    for n in range(1272):
        sgn = 1 if n % 2 == 0 else -1
        sgn2 = 1 if (n // 2) % 2 == 0 else -1
        val = (4 * (n + 1) + 13 + 2 * sgn * (n + 1) - sgn - 2 * sgn2
               + 4 * (-3 * S[n] - S[n + 2] + C[n] + 2 * sgn * A[n] - 2 * sgn * B[n])) // 4
        assert val >= 0, f"Conjecture 2 failed at n={n}: {val}"
    print("[PASS] Conjecture 2: C'(2,4,n) >= 0 verified for 0 <= n <= 1271 (and > 0 analytically for n >= 1271).")

    assert (1 - math.pi / 4) * 438 - 2 * math.sqrt(2 * 438 + 5) - 1.25 * math.sqrt(2 * 438 + 0.5) + (3 - math.pi / 16 - 0.375) > 0
    for n in range(439):
        val = (n + 3) - S[n + 2] - T_par[n]
        assert val >= 0, f"Conjecture 3 failed at n={n}: {val}"
    print("[PASS] Conjecture 3: D'(2,2,n) >= 0 verified for 0 <= n <= 438 (and > 0 analytically for n >= 438).")

    assert (1 - math.pi / 4) * 3696 - 2 * math.sqrt(2 * 3696 + 1) - 4 * math.sqrt(2 * 3696 + 5) - 2 * math.sqrt(2 * 3696 + 9) - 1.25 * math.sqrt(2 * 3696 + 0.5) + (3 - math.pi / 16 - 0.375) > 0
    negs_c4 = []
    for n in range(3697):
        sgn = 1 if n % 2 == 0 else -1
        val = (n + 5) + (1 if n % 2 == 0 else 0) - 2 * sgn * A[n] + 2 * S[n + 1] - 2 * S[n + 2] - S[n + 4] - T_par[n]
        if val < 0:
            negs_c4.append((n, val))
    assert negs_c4 == [(10, -1), (22, -1)], f"Unexpected negatives for Conjecture 4: {negs_c4}"
    print("[PASS] Conjecture 4: D'(2,3,n) < 0 iff n in {10, 22} verified for 0 <= n <= 3696 (and > 0 analytically for n >= 3696).")

    for k_val in range(2, 6):
        for m_val in range(1, k_val):
            d_dir = D_prime_direct(k_val, m_val, 50)
            poly_X = [{0: 1}]
            for a_pow in [2 * i for i in range(1, m_val)] + [2 * m_val + 2 * j + 1 for j in range(k_val - m_val - 1)]:
                new_p = [dict(d) for d in poly_X] + [{}]
                for r, d in enumerate(poly_X):
                    for qp, c in d.items():
                        new_p[r + 1][qp + a_pow] = new_p[r + 1].get(qp + a_pow, 0) - c
                poly_X = new_p
            R = [0] * 51
            for r, d in enumerate(poly_X):
                step = 2 * r + 1
                term = [0] * 51
                for qp, c in d.items():
                    if qp <= 50:
                        term[qp] += c
                for i in range(step, 51):
                    term[i] += term[i - step]
                for i in range(51):
                    R[i] += term[i]
            for j in range(k_val - 1):
                step = 2 * j + 1
                for i in range(step, 51):
                    R[i] += R[i - step]
            T = t2[:51]
            for j in range(1, k_val):
                step = 2 * j
                for i in range(step, 51):
                    T[i] += T[i - step]
            assert [R[i] - T[i] for i in range(51)] == d_dir, f"Theorem 4 mismatch at ({k_val},{m_val})"
    print("[PASS] Conjecture 5: Theorem 4 identity verified against direct q-series (1.3) for all 1 <= m < k <= 5.")


if __name__ == "__main__":
    verify_symbolic_identities()
    verify_all_conjectures()
    print("\nALL VERIFICATIONS PASSED 100%.")
