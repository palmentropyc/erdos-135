"""Program 1: Exact rational and algebraic verification for Erdős Problem #135
(collinear and concyclic (4,5)-distance extremal functions).

Pure Python 3 standard library only; zero `assert` statements.
"""

from fractions import Fraction
from itertools import combinations
import math
import sys


def check(cond, msg):
    if not cond:
        print("FAIL:", msg)
        raise SystemExit(1)


def v2_int(n):
    if n == 0:
        raise ValueError("v2(0) is undefined")
    n = abs(n)
    k = 0
    while n % 2 == 0:
        n //= 2
        k += 1
    return k


def v2_frac(q):
    if q == 0:
        return None
    return v2_int(q.numerator) - v2_int(q.denominator)


def chord_frac(a, b):
    d = (b - a) % 1
    return d if d <= Fraction(1, 2) else 1 - d


def is_45_line_exact(pts):
    """Exact check over all C(n,4) quadruples on R using Fraction distances."""
    n = len(pts)
    if len(set(pts)) != n:
        return False, -1
    for q in combinations(pts, 4):
        ds = set()
        for i in range(4):
            for j in range(i + 1, 4):
                ds.add(abs(q[i] - q[j]))
        if len(ds) < 5:
            return False, -1
    all_ds = set()
    for i in range(n):
        for j in range(i + 1, n):
            all_ds.add(abs(pts[i] - pts[j]))
    return True, len(all_ds)


def is_45_circ_exact(pts):
    """Exact check over all C(n,4) quadruples on R/Z using exact chord arcs."""
    n = len(pts)
    norm_pts = [p % 1 for p in pts]
    if len(set(norm_pts)) != n:
        return False, -1
    for q in combinations(norm_pts, 4):
        ds = set()
        for i in range(4):
            for j in range(i + 1, 4):
                ds.add(chord_frac(q[i], q[j]))
        if len(ds) < 5:
            return False, -1
    all_ds = set()
    for i in range(n):
        for j in range(i + 1, n):
            all_ds.add(chord_frac(norm_pts[i], norm_pts[j]))
    return True, len(all_ds)


def count_line_distances(pts):
    n = len(pts)
    return len({abs(pts[i] - pts[j]) for i in range(n) for j in range(i + 1, n)})


def count_circ_distances(pts):
    n = len(pts)
    norm_pts = [p % 1 for p in pts]
    return len({chord_frac(norm_pts[i], norm_pts[j]) for i in range(n) for j in range(i + 1, n)})


def verify_collinear():
    print("=== 1. Collinear witnesses (Theorem 2) ===")
    small_cases = [
        (1, [Fraction(0)], 0),
        (2, [Fraction(0), Fraction(1)], 1),
        (3, [Fraction(0), Fraction(1), Fraction(2)], 2),
        (4, [Fraction(0), Fraction(1), Fraction(2), Fraction(5)], 5),
        (5, [Fraction(0), Fraction(1), Fraction(2), Fraction(5), Fraction(8)], 8),
    ]
    for n, pts, expected_d in small_cases:
        ok, d = is_45_line_exact(pts)
        check(ok and d == expected_d, f"collinear small n={n}: ok={ok}, d={d}, exp={expected_d}")
    print("  Small cases n=1..5: OK (distances 0, 1, 2, 5, 8)")

    # Base n=6 collinear set and 2-adic alternating bisection
    B0 = [Fraction(x) for x in [0, 4, 7, 8, 9, 14]]
    ok, d = is_45_line_exact(B0)
    check(ok and d == 11, f"collinear base n=6 failed: ok={ok}, d={d}")

    # Verify {0, 9} is a free pair in B0 (not an edge of any of the 4 isosceles triangles)
    diffs = {}
    for i in range(6):
        for j in range(i + 1, 6):
            diffs.setdefault(abs(B0[j] - B0[i]), []).append((i, j))
    tri_edges = set()
    tri_count = 0
    for dist, pairs in diffs.items():
        if len(pairs) == 2:
            tri_count += 1
            shared = set(pairs[0]) & set(pairs[1])
            check(len(shared) == 1, "repeated distance must share one apex")
            verts = sorted(set(pairs[0]) | set(pairs[1]))
            for a, b in combinations(verts, 2):
                tri_edges.add((a, b))
    check(tri_count == 4, f"expected 4 triangles in B0, got {tri_count}")
    check((0, 4) not in tri_edges, "pair (0, 9) must be free in B0")

    pts = list(B0)
    anchors = [Fraction(0), Fraction(4)]
    y = Fraction(9)
    for k in range(1, 35):
        b = anchors[(k - 1) % 2]
        y = (b + y) / 2
        check(v2_frac(y) == -k, f"v2(y_{k}) expected {-k}, got {v2_frac(y)}")
        check(Fraction(0) < y < Fraction(14), f"y_{k} must stay strictly inside (0,14)")
        pts.append(y)
        n = len(pts)
        exp_d = n * (n - 1) // 2 - (n - 2)
        if n <= 16:
            ok_n, d_n = is_45_line_exact(pts)
            check(ok_n and d_n == exp_d, f"collinear 2-adic n={n}: ok={ok_n}, d={d_n}, exp={exp_d}")
        else:
            d_n = count_line_distances(pts)
            check(d_n == exp_d, f"collinear 2-adic distance count n={n}: d={d_n}, exp={exp_d}")
    print("  2-adic alternating bisection on R: exact C(n,4) OK for n=6..16, distance counts & v2 OK for n=6..40")

    # Cross-check alternative integer doubling sequence on R
    col = [0, 4, 7, 8, 9, 14, 20]
    for k in range(8, 17):
        col.append(2 * col[-1] if k % 2 == 0 else 2 * col[-1] - 4)
    for n in range(6, 17):
        sub = [Fraction(x) for x in col[:n]]
        ok_n, d_n = is_45_line_exact(sub)
        exp_d = n * (n - 1) // 2 - (n - 2)
        check(ok_n and d_n == exp_d, f"integer doubling n={n}: ok={ok_n}, d={d_n}, exp={exp_d}")
    print("  Alternative integer doubling sequence on R: exact C(n,4) OK for n=6..16")


def verify_concyclic():
    print("=== 2. Concyclic witnesses (Theorems 3, 4, 5) ===")
    small_circ = [
        (1, [Fraction(0)], 0),
        (2, [Fraction(0), Fraction(1, 3)], 1),
        (3, [Fraction(0), Fraction(1, 3), Fraction(2, 3)], 1),
        (4, [Fraction(x, 20) for x in [0, 1, 2, 5]], 5),
        (5, [Fraction(x, 32) for x in [0, 1, 2, 5, 8]], 8),
        (6, [Fraction(x, 56) for x in [0, 4, 7, 8, 9, 14]], 11),
        (7, [Fraction(x, 29) for x in [1, 7, 16, 20, 23, 24, 25]], 14),
        (8, [Fraction(x, 57) for x in [0, 1, 2, 5, 9, 33, 46, 52]], 21),
    ]
    for n, pts, exp_d in small_circ:
        ok, d = is_45_circ_exact(pts)
        check(ok and d == exp_d, f"concyclic small n={n}: ok={ok}, d={d}, exp={exp_d}")
    print("  Small cases n=1..8: OK (distances 0, 1, 1, 5, 8, 11, 14, 21)")

    # Verify BOTH Fano extremizers at n=7 and non-isometry
    H1 = [Fraction(x, 29) for x in [1, 7, 16, 20, 23, 24, 25]]
    H2 = [Fraction((2 * x) % 29, 29) for x in [1, 7, 16, 20, 23, 24, 25]]
    ok1, d1 = is_45_circ_exact(H1)
    ok2, d2 = is_45_circ_exact(H2)
    check(ok1 and d1 == 14 and ok2 and d2 == 14, "Both Fano extremizers must achieve 14 distances")

    def sorted_gaps(pts):
        s = sorted(p % 1 for p in pts)
        gaps = [(s[(i + 1) % len(s)] - s[i]) % 1 for i in range(len(s))]
        return sorted(gaps)

    g1 = sorted_gaps(H1)
    g2 = sorted_gaps(H2)
    check(g1 != g2, "Fano extremizers A_7^(1) and A_7^(2) must have distinct gap multisets")
    print("  Fano extremizers A_7^(1), A_7^(2) mod 29: both valid (14 dists), non-isometric (gaps differ)")

    # Base n=9 concyclic set A0 and 2-adic alternating bisection
    A0 = [Fraction(x, 103) for x in [0, 1, 4, 7, 14, 24, 52, 81, 99]]
    ok, d = is_45_circ_exact(A0)
    check(ok and d == 27, f"concyclic base n=9 failed: ok={ok}, d={d}")

    # Verify {0, 81/103} is a free pair in A0
    diffs = {}
    for i in range(9):
        for j in range(i + 1, 9):
            diffs.setdefault(chord_frac(A0[i], A0[j]), []).append((i, j))
    tri_edges = set()
    tri_count = 0
    for dist, pairs in diffs.items():
        if len(pairs) == 2:
            tri_count += 1
            shared = set(pairs[0]) & set(pairs[1])
            check(len(shared) == 1, "repeated chord must share one apex")
            verts = sorted(set(pairs[0]) | set(pairs[1]))
            for a, b in combinations(verts, 2):
                tri_edges.add((a, b))
    check(tri_count == 9, f"expected 9 triangles in A0, got {tri_count}")
    check((0, 7) not in tri_edges, "pair (0, 81/103) must be free in A0")

    pts = list(A0)
    anchors = [Fraction(0, 103), Fraction(1, 103)]
    y = Fraction(81, 103)
    for k in range(1, 32):
        b = anchors[(k - 1) % 2]
        y = ((b + y) / 2) % 1
        check(v2_frac(y) == -k, f"concyclic v2(y_{k}) expected {-k}, got {v2_frac(y)}")
        pts.append(y)
        n = len(pts)
        exp_d = n * (n - 1) // 2 - n
        if n <= 16:
            ok_n, d_n = is_45_circ_exact(pts)
            check(ok_n and d_n == exp_d, f"concyclic 2-adic n={n}: ok={ok_n}, d={d_n}, exp={exp_d}")
        else:
            d_n = count_circ_distances(pts)
            check(d_n == exp_d, f"concyclic 2-adic distance count n={n}: d={d_n}, exp={exp_d}")
    print("  2-adic alternating bisection on S^1: exact C(n,4) OK for n=9..16, distance counts & v2 OK for n=9..40")


def verify_algebraic_certificates():
    print("=== 3. Exact algebraic proof certificates (n=7 and n=8) ===")
    # (a) Fano polynomial identity: Q(S) * (S^3 + S - 2) == S^2 - 8S + 7 (mod S^7 - 1)
    Q = [-3, 3, 1, -1, 1, 1, 0]
    F = [-2, 1, 0, 1, 0, 0, 0]
    prod = [0] * 7
    for i in range(7):
        for j in range(7):
            prod[(i + j) % 7] += Q[i] * F[j]
    check(prod == [7, -8, 1, 0, 0, 0, 0], f"Fano poly identity failed: got {prod}")
    check(math.gcd(58, (7**7 - 1) // 6) == 29, "gcd(58, (7^7-1)/6) must equal 29")
    print("  Fano polynomial identity Q(S)*(S^3+S-2) = (S-1)(S-7) mod (S^7-1) and gcd=29: OK")

    # (b) K_{2,2,2,2} GL_2(F_3) equivalences C2->C1 and C3->C1
    lines = [
        frozenset([(1, 0), (1, 1), (1, 2)]),
        frozenset([(2, 0), (2, 1), (2, 2)]),
        frozenset([(0, 1), (1, 1), (2, 1)]),
        frozenset([(0, 2), (1, 2), (2, 2)]),
        frozenset([(1, 0), (0, 1), (2, 2)]),
        frozenset([(2, 0), (0, 2), (1, 1)]),
        frozenset([(1, 0), (2, 1), (0, 2)]),
        frozenset([(2, 0), (1, 2), (0, 1)]),
    ]
    C1 = {
        lines[0]: (1, 0), lines[1]: (2, 1), lines[2]: (1, 1), lines[3]: (1, 2),
        lines[4]: (2, 2), lines[5]: (2, 0), lines[6]: (0, 2), lines[7]: (0, 1),
    }
    C2 = {
        lines[0]: (1, 0), lines[1]: (2, 1), lines[2]: (1, 1), lines[3]: (2, 2),
        lines[4]: (0, 1), lines[5]: (2, 0), lines[6]: (0, 2), lines[7]: (1, 2),
    }
    C3 = {
        lines[0]: (1, 0), lines[1]: (2, 1), lines[2]: (0, 1), lines[3]: (1, 2),
        lines[4]: (2, 2), lines[5]: (1, 1), lines[6]: (0, 2), lines[7]: (2, 0),
    }

    def apply_mat(M, pt):
        return ((M[0][0] * pt[0] + M[0][1] * pt[1]) % 3, (M[1][0] * pt[0] + M[1][1] * pt[1]) % 3)

    def check_gl2_equiv(M, src, dst, label):
        det = (M[0][0] * M[1][1] - M[0][1] * M[1][0]) % 3
        check(det != 0, f"{label}: determinant must be nonzero mod 3")
        for L, v in src.items():
            ML = frozenset(apply_mat(M, p) for p in L)
            check(ML in dst and dst[ML] == apply_mat(M, v), f"{label}: mismatch on line {L}")

    check_gl2_equiv(((1, 2), (1, 0)), C2, C1, "M2: C2->C1")
    check_gl2_equiv(((1, 2), (2, 0)), C3, C1, "M3: C3->C1")
    print("  GL_2(F_3) equivalences C2 -> C1 and C3 -> C1: OK")

    # (c) Row-combination certificates for Orbits 1, 2, 3
    pts_order = [(1, 0), (2, 0), (0, 1), (0, 2), (1, 1), (2, 2), (1, 2), (2, 1)]
    pidx = {p: i for i, p in enumerate(pts_order)}
    O1 = {
        lines[0]: (1, 0), lines[1]: (2, 0), lines[2]: (0, 1), lines[3]: (0, 2),
        lines[4]: (2, 2), lines[5]: (1, 1), lines[6]: (2, 1), lines[7]: (1, 2),
    }
    O2 = {
        lines[0]: (1, 0), lines[1]: (2, 0), lines[2]: (2, 1), lines[3]: (1, 2),
        lines[4]: (2, 2), lines[5]: (1, 1), lines[6]: (0, 2), lines[7]: (0, 1),
    }

    def build_matrix(C):
        M = []
        for L in lines:
            row = [0] * 8
            v = C[L]
            for u in L:
                row[pidx[u]] = 2 if u == v else -1
            M.append(row)
        return M

    def eval_comb(M, c):
        return [sum(c[r] * M[r][col] for r in range(8)) for col in range(8)]

    def check_cert(M, c, u, v, mult, label):
        vec = eval_comb(M, c)
        expected = [0] * 8
        expected[pidx[u]] = mult
        expected[pidx[v]] = -mult
        check(vec == expected, f"{label}: got {vec}, expected {expected}")

    M_O1 = build_matrix(O1)
    check_cert(M_O1, [2, -2, 0, 0, -1, 1, -1, 1], (1, 0), (2, 0), 6, "O1 pair 0")
    check_cert(M_O1, [0, 0, 2, -2, -1, 1, 1, -1], (0, 1), (0, 2), 6, "O1 pair 1")
    check_cert(M_O1, [-1, 1, -1, 1, -2, 2, 0, 0], (1, 1), (2, 2), 6, "O1 pair 2")
    check_cert(M_O1, [-1, 1, 1, -1, 0, 0, -2, 2], (1, 2), (2, 1), 6, "O1 pair 3")

    M_O2 = build_matrix(O2)
    check_cert(M_O2, [2, -1, 0, 1, 0, 1, 1, 0], (1, 0), (2, 0), 3, "O2 pair 0")
    check_cert(M_O2, [0, 1, 0, 1, 1, 0, -1, 2], (0, 1), (0, 2), 3, "O2 pair 1")

    M_O3 = build_matrix(C1)
    check_cert(M_O3, [0, 1, 1, 0, -1, 2, 1, 0], (2, 0), (2, 2), 3, "O3 pair A")
    check_cert(M_O3, [0, 1, 2, -1, 0, 1, 0, 1], (1, 1), (1, 2), 3, "O3 pair B")
    check(len({(2, 0), (2, 2), (1, 1), (1, 2)}) == 4, "O3 pairs must be disjoint")
    print("  Row-combination certificates for K_{2,2,2,2} Orbits 1, 2, 3: ALL OK")
    return M_O3, pidx


def verify_negative_controls(M_O3, pidx):
    print("=== 4. Negative controls (every bad input MUST be rejected) ===")
    # Neg 1: forbidden {0, 1, 2, 4} on R (only 4 distances: 1, 2, 3, 4)
    ok, _ = is_45_line_exact([Fraction(x) for x in [0, 1, 2, 4]])
    check(not ok, "Neg 1 failed: {0,1,2,4} must be rejected")

    # Neg 2: degenerate isosceles trapezoid {0, 1, 3, 4} on R (4 distances: 1, 2, 3, 4)
    ok, _ = is_45_line_exact([Fraction(x) for x in [0, 1, 3, 4]])
    check(not ok, "Neg 2 failed: {0,1,3,4} must be rejected")

    # Neg 3: bisecting a NON-FREE pair {0, 4/103} (leg of triangle (4,0,99) in A0)
    A0 = [Fraction(x, 103) for x in [0, 1, 4, 7, 14, 24, 52, 81, 99]]
    bad_mid = ((A0[0] + A0[2] + 1) / 2) % 1  # odd numerator -> v2 = -1, but {0, 4/103} is not free
    ok, _ = is_45_circ_exact(A0 + [bad_mid])
    check(not ok, "Neg 3 failed: bisecting non-free pair in A0 must fail (4,5)")

    # Neg 4: reusing the SAME anchor b0 twice in a row in 2-adic bisection
    b0 = Fraction(0, 103)
    y0 = Fraction(81, 103)
    y1 = ((b0 + y0) / 2) % 1
    y2_bad = ((b0 + y1) / 2) % 1
    ok, _ = is_45_circ_exact(A0 + [y1, y2_bad])
    check(not ok, "Neg 4 failed: reusing same anchor b0 twice must fail (4,5)")

    # Neg 5: rectangle / antipodal pair on S^1: {0, 1/6, 1/2, 2/3}
    ok, _ = is_45_circ_exact([Fraction(0), Fraction(1, 6), Fraction(1, 2), Fraction(2, 3)])
    check(not ok, "Neg 5 failed: rectangle on S^1 must be rejected")

    # Neg 6: tampered row-combination certificate for Orbit 3
    bad_c = [1, 1, 1, 0, -1, 2, 1, 0]
    vec = [sum(bad_c[r] * M_O3[r][col] for r in range(8)) for col in range(8)]
    expected = [0] * 8
    expected[pidx[(2, 0)]] = 3
    expected[pidx[(2, 2)]] = -3
    check(vec != expected, "Neg 6 failed: tampered certificate must not match")
    print("  All 6 negative controls rejected for the right reasons: OK")


def main():
    verify_collinear()
    verify_concyclic()
    M_O3, pidx = verify_algebraic_certificates()
    verify_negative_controls(M_O3, pidx)
    print("\nPROGRAM 1 (verify_all.py): ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
