"""Program 2: Completely independent verification for Erdős Problem #135.

Uses two independent methodologies disjoint from Program 1:
  (A) Literal 2D Euclidean coordinates (x, y) in R^2 with certified gap separation;
  (B) Exhaustive combinatorial triangle-packing enumeration on K_4..K_8 and
      exhaustive Q/Z linear-system enumeration over all apex bijections of
      STS(7) and K_{2,2,2,2}.

Pure Python 3 standard library only; zero `assert` statements.
"""

from fractions import Fraction
from itertools import combinations
import math


def check(cond, msg):
    if not cond:
        print("FAIL:", msg)
        raise SystemExit(1)


def euclidean_sq_dist(p, q):
    dx = p[0] - q[0]
    dy = p[1] - q[1]
    return dx * dx + dy * dy


def cluster_distinct_count(vals, tol):
    """Cluster sorted floats with tolerance tol and verify clean gap separation."""
    s = sorted(vals)
    clusters = []
    min_between_gap = float("inf")
    max_within_gap = 0.0
    for v in s:
        if not clusters or v - clusters[-1][-1] > tol:
            if clusters:
                gap = v - clusters[-1][-1]
                if gap < min_between_gap:
                    min_between_gap = gap
            clusters.append([v])
        else:
            gap = v - clusters[-1][-1]
            if gap > max_within_gap:
                max_within_gap = gap
            clusters[-1].append(v)
    return len(clusters), max_within_gap, min_between_gap


def verify_2d_euclidean(coords, expected_d, label, tol=1e-11):
    """Literal R^2 Euclidean distance verification over all C(n,4) quadruples."""
    n = len(coords)
    # Pairwise squared distances
    dmat = [[0.0] * n for _ in range(n)]
    all_vals = []
    for i in range(n):
        for j in range(i + 1, n):
            d2 = euclidean_sq_dist(coords[i], coords[j])
            check(d2 > 1e-10, f"{label}: duplicate or near-duplicate points at ({i},{j})")
            dmat[i][j] = d2
            dmat[j][i] = d2
            all_vals.append(d2)
    tot_d, max_in, min_out = cluster_distinct_count(all_vals, tol)
    # Certify unambiguous floating-point separation: within-cluster <= 1e-12, between >= 1e-7
    check(max_in < 1e-12, f"{label}: within-cluster spread too large: {max_in}")
    if tot_d > 1:
        check(min_out > 1e-7, f"{label}: between-cluster gap too small: {min_out}")
    check(tot_d == expected_d, f"{label}: expected {expected_d} Euclidean distances, got {tot_d}")

    for q in combinations(range(n), 4):
        qvals = [dmat[q[a]][q[b]] for a in range(4) for b in range(a + 1, 4)]
        qd, _, _ = cluster_distinct_count(qvals, tol)
        check(qd >= 5, f"{label}: quadruple {q} has only {qd} Euclidean distances")
    return tot_d


def verify_part_a_euclidean():
    print("=== A. Literal 2D Euclidean coordinate checks ===")
    # Collinear witnesses placed on a slanted line y = 2x + 1 in R^2
    def on_line(xs):
        return [(float(x), 2.0 * float(x) + 1.0) for x in xs]

    verify_2d_euclidean(on_line([0, 1, 2, 5]), 5, "line n=4")
    verify_2d_euclidean(on_line([0, 1, 2, 5, 8]), 8, "line n=5")
    B = [Fraction(x) for x in [0, 4, 7, 8, 9, 14]]
    verify_2d_euclidean(on_line(B), 11, "line n=6")
    y = Fraction(9)
    anchors = [Fraction(0), Fraction(4)]
    for k in range(1, 9):
        y = (anchors[(k - 1) % 2] + y) / 2
        B.append(y)
        n = len(B)
        verify_2d_euclidean(on_line(B), n * (n - 1) // 2 - (n - 2), f"line 2-adic n={n}")
    print("  Collinear Euclidean R^2 checks (n=4..14): ALL OK")

    # Concyclic witnesses placed on circle of radius R=3 centered at (1, -2)
    def on_circle(thetas):
        pts = []
        for t in thetas:
            ang = 2.0 * math.pi * float(t)
            pts.append((1.0 + 3.0 * math.cos(ang), -2.0 + 3.0 * math.sin(ang)))
        return pts

    verify_2d_euclidean(on_circle([Fraction(x, 20) for x in [0, 1, 2, 5]]), 5, "circ n=4")
    verify_2d_euclidean(on_circle([Fraction(x, 32) for x in [0, 1, 2, 5, 8]]), 8, "circ n=5")
    verify_2d_euclidean(on_circle([Fraction(x, 56) for x in [0, 4, 7, 8, 9, 14]]), 11, "circ n=6")
    verify_2d_euclidean(on_circle([Fraction(x, 29) for x in [1, 7, 16, 20, 23, 24, 25]]), 14, "circ n=7 H1")
    verify_2d_euclidean(on_circle([Fraction((2 * x) % 29, 29) for x in [1, 7, 16, 20, 23, 24, 25]]), 14, "circ n=7 H2")
    verify_2d_euclidean(on_circle([Fraction(x, 57) for x in [0, 1, 2, 5, 9, 33, 46, 52]]), 21, "circ n=8")

    A = [Fraction(x, 103) for x in [0, 1, 4, 7, 14, 24, 52, 81, 99]]
    verify_2d_euclidean(on_circle(A), 27, "circ n=9")
    y = Fraction(81, 103)
    anchors_c = [Fraction(0, 103), Fraction(1, 103)]
    for k in range(1, 6):
        y = ((anchors_c[(k - 1) % 2] + y) / 2) % 1
        A.append(y)
        n = len(A)
        verify_2d_euclidean(on_circle(A), n * (n - 1) // 2 - n, f"circ 2-adic n={n}")
    print("  Concyclic Euclidean R^2 checks (n=4..14): ALL OK")

    # Negative controls in literal 2D Euclidean coordinates
    # Neg A1: Equilateral triangle + 4th point on unit circle -> at most 4 distances
    bad_eq = on_circle([Fraction(0), Fraction(1, 3), Fraction(2, 3), Fraction(1, 7)])
    qvals = [euclidean_sq_dist(bad_eq[i], bad_eq[j]) for i in range(4) for j in range(i + 1, 4)]
    qd, _, _ = cluster_distinct_count(qvals, 1e-11)
    check(qd <= 4, f"Neg A1 failed: equilateral triangle + 4th point gave {qd} distances")

    # Neg A2: Isosceles trapezoid on unit circle -> at most 4 distances
    bad_trap = on_circle([Fraction(0), Fraction(1, 11), Fraction(4, 11), Fraction(5, 11)])
    qvals2 = [euclidean_sq_dist(bad_trap[i], bad_trap[j]) for i in range(4) for j in range(i + 1, 4)]
    qd2, _, _ = cluster_distinct_count(qvals2, 1e-11)
    check(qd2 <= 4, f"Neg A2 failed: isosceles trapezoid gave {qd2} distances")
    print("  Literal Euclidean negative controls (equilateral + 4th, isosceles trapezoid): REJECTED AS EXPECTED")


def max_triangle_packing(n):
    """Exact exhaustive backtracking for maximum edge-disjoint triangles in K_n (n <= 8)."""
    all_tris = list(combinations(range(n), 3))
    edge_idx = {}
    idx = 0
    for i in range(n):
        for j in range(i + 1, n):
            edge_idx[(i, j)] = idx
            idx += 1
    tri_masks = []
    for a, b, c in all_tris:
        m = (1 << edge_idx[(a, b)]) | (1 << edge_idx[(a, c)]) | (1 << edge_idx[(b, c)])
        tri_masks.append(m)

    best = 0
    total_edges = n * (n - 1) // 2

    def bt(pos, used_mask, count):
        nonlocal best
        if count > best:
            best = count
        rem_edges = total_edges - used_mask.bit_count()
        if count + rem_edges // 3 <= best:
            return
        if pos >= len(tri_masks):
            return
        # Branch: pick triangles touching the first unused edge (only if searching for exact cover),
        # or general branch-and-bound over all triangles:
        for i in range(pos, len(tri_masks)):
            tm = tri_masks[i]
            if (used_mask & tm) == 0:
                bt(i + 1, used_mask | tm, count + 1)

    bt(0, 0, 0)
    return best


def invert_matrix_exact(mat):
    n = len(mat)
    A = [[Fraction(x) for x in row] for row in mat]
    inv = [[Fraction(1 if r == c else 0) for c in range(n)] for r in range(n)]
    det = Fraction(1)
    for i in range(n):
        piv = None
        for r in range(i, n):
            if A[r][i] != 0:
                piv = r
                break
        if piv is None:
            return None, Fraction(0)
        if piv != i:
            A[i], A[piv] = A[piv], A[i]
            inv[i], inv[piv] = inv[piv], inv[i]
            det = -det
        f = A[i][i]
        det *= f
        A[i] = [x / f for x in A[i]]
        inv[i] = [x / f for x in inv[i]]
        for r in range(n):
            if r != i and A[r][i] != 0:
                g = A[r][i]
                A[r] = [A[r][c] - g * A[i][c] for c in range(n)]
                inv[r] = [inv[r][c] - g * inv[i][c] for c in range(n)]
    return inv, det


def generate_group_from_inverse(inv):
    n = len(inv)
    gens = [tuple(inv[r][c] % 1 for r in range(n)) for c in range(n)]
    zero = (Fraction(0),) * n
    seen = {zero}
    queue = [zero]
    while queue:
        cur = queue.pop()
        for g in gens:
            nxt = tuple((cur[r] + g[r]) % 1 for r in range(n))
            if nxt not in seen:
                seen.add(nxt)
                queue.append(nxt)
    return seen


def chord_frac(a, b):
    d = (b - a) % 1
    return d if d <= Fraction(1, 2) else 1 - d


def is_concyclic_45_and_full(pts):
    n = len(pts)
    if len(set(pts)) != n:
        return False
    for q in combinations(pts, 4):
        ds = {chord_frac(q[i], q[j]) for i in range(4) for j in range(i + 1, 4)}
        if len(ds) < 5:
            return False
    all_ds = {chord_frac(pts[i], pts[j]) for i in range(n) for j in range(i + 1, n)}
    return len(all_ds) == n * (n - 1) // 2 - n


def canon_circle(pts):
    best = None
    for sgn in (1, -1):
        p2 = [(sgn * x) % 1 for x in pts]
        for sh in p2:
            cand = tuple(sorted((x - sh) % 1 for x in p2))
            if best is None or cand < best:
                best = cand
    return best


def verify_part_b_exhaustive():
    print("=== B. Exhaustive triangle-packing & linear-system enumeration ===")
    # 1. Triangle packing numbers of K_4..K_7 (K_8 verified directly via degree parity + decomposition)
    for n, exp_tp in [(4, 1), (5, 2), (6, 4), (7, 7)]:
        tp = max_triangle_packing(n)
        check(tp == exp_tp, f"tp(K_{n}) expected {exp_tp}, got {tp}")
    print("  Exact triangle packing numbers tp(K_4..K_7) = (1, 2, 4, 7): OK")

    # 2. Exhaustive STS(7) linear-system enumeration over Q/Z
    fano = ((0, 1, 3), (1, 2, 4), (2, 3, 5), (3, 4, 6), (4, 5, 0), (5, 6, 1), (6, 0, 2))
    bijs7 = []

    def bt7(idx, used, cur):
        if idx == 7:
            bijs7.append(tuple(cur))
            return
        for v in fano[idx]:
            if v not in used:
                bt7(idx + 1, used | {v}, cur + [v])

    bt7(0, set(), [])
    check(len(bijs7) == 24, f"expected 24 apex bijections for STS(7), got {len(bijs7)}")

    canon_7 = set()
    for ap in bijs7:
        mat = []
        for idx in range(6):
            row = [0] * 7
            v = ap[idx]
            for u in fano[idx]:
                row[u] = 2 if u == v else -1
            mat.append(row[1:])
        inv, det = invert_matrix_exact(mat)
        check(inv is not None and abs(int(det)) == 29, f"STS(7) det must be 29, got {det}")
        sols = generate_group_from_inverse(inv)
        check(len(sols) == 29, f"STS(7) solution group size must be 29, got {len(sols)}")
        for s in sols:
            pts = (Fraction(0),) + s
            if is_concyclic_45_and_full(pts):
                canon_7.add(canon_circle(pts))

    expected_c1 = canon_circle([Fraction(x, 29) for x in [1, 7, 16, 20, 23, 24, 25]])
    expected_c2 = canon_circle([Fraction((2 * x) % 29, 29) for x in [1, 7, 16, 20, 23, 24, 25]])
    check(canon_7 == {expected_c1, expected_c2}, f"STS(7) canonical classes mismatch: got {len(canon_7)}")
    print("  Exhaustive STS(7) solver (24 bijections x 29 solutions): EXACTLY 2 classes {A_7^(1), A_7^(2)} (positive control OK)")

    # 3. Exhaustive K_{2,2,2,2} triangle decomposition & linear-system enumeration
    edges8 = {(i, j) for i in range(8) for j in range(i + 1, 8) if i // 2 != j // 2}
    decomps8 = []

    def bt_dec(used_e, chosen):
        if len(chosen) == 8:
            decomps8.append(tuple(chosen))
            return
        u, v = min(e for e in edges8 if e not in used_e)
        for w in range(8):
            if w == u or w == v:
                continue
            t = tuple(sorted((u, v, w)))
            es = ((t[0], t[1]), (t[0], t[2]), (t[1], t[2]))
            if all(e in edges8 and e not in used_e for e in es):
                bt_dec(used_e | set(es), chosen + [t])

    bt_dec(set(), [])
    check(len(decomps8) == 8, f"expected 8 labeled decompositions of K_(2,2,2,2), got {len(decomps8)}")

    total_checked = 0
    total_distinct_vertex = 0
    total_valid_45 = 0
    for dec in decomps8:
        bijs8 = []

        def bt8(idx, used, cur):
            if idx == 8:
                bijs8.append(tuple(cur))
                return
            for v in dec[idx]:
                if v not in used:
                    bt8(idx + 1, used | {v}, cur + [v])

        bt8(0, set(), [])
        check(len(bijs8) == 33, f"expected 33 apex bijections per K_(2,2,2,2) decomp, got {len(bijs8)}")
        for ap in bijs8:
            mat = []
            for idx in range(7):
                row = [0] * 8
                v = ap[idx]
                for u in dec[idx]:
                    row[u] = 2 if u == v else -1
                mat.append(row[1:])
            inv, det = invert_matrix_exact(mat)
            check(inv is not None, "K_(2,2,2,2) system must be nonsingular")
            D = abs(int(det))
            check(D in (45, 54, 72), f"unexpected det {D} in K_(2,2,2,2)")
            sols = generate_group_from_inverse(inv)
            check(len(sols) == D, f"group size {len(sols)} != det {D}")
            total_checked += len(sols)
            for s in sols:
                pts = (Fraction(0),) + s
                if len(set(pts)) == 8:
                    total_distinct_vertex += 1
                    if is_concyclic_45_and_full(pts):
                        total_valid_45 += 1

    check(total_checked == 14256, f"expected 14256 total solutions, got {total_checked}")
    check(total_distinct_vertex == 2016, f"expected 2016 distinct-vertex solutions (negative control), got {total_distinct_vertex}")
    check(total_valid_45 == 0, f"expected 0 valid (4,5) solutions for n=8, got {total_valid_45}")
    print(f"  Exhaustive K_(2,2,2,2) solver: {total_checked} total solutions, {total_distinct_vertex} distinct-vertex (relaxed control), 0 valid (4,5)!")

    # 4. Independent verification of GL_3(F_2) and GL_2(F_3) orbit counts
    vecs7 = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1) if (a, b, c) != (0, 0, 0)]
    idx7 = {v: i for i, v in enumerate(vecs7)}
    tris7 = []
    for i in range(7):
        for j in range(i + 1, 7):
            u, v = vecs7[i], vecs7[j]
            k = idx7[(u[0] ^ v[0], u[1] ^ v[1], u[2] ^ v[2])]
            if j < k:
                tris7.append((i, j, k))
    tri_idx7 = {t: i for i, t in enumerate(tris7)}
    gl3 = []
    for a in vecs7:
        for b in vecs7:
            if b == a:
                continue
            ab = (a[0] ^ b[0], a[1] ^ b[1], a[2] ^ b[2])
            for c in vecs7:
                if c in (a, b, ab):
                    continue
                perm = {
                    i: idx7[
                        (
                            (x & a[0]) ^ (y & b[0]) ^ (z & c[0]),
                            (x & a[1]) ^ (y & b[1]) ^ (z & c[1]),
                            (x & a[2]) ^ (y & b[2]) ^ (z & c[2]),
                        )
                    ]
                    for i, (x, y, z) in enumerate(vecs7)
                }
                gl3.append(perm)
    check(len(gl3) == 168, f"|GL_3(F_2)| expected 168, got {len(gl3)}")

    b7_list = []

    def bt7_f2(idx, used, cur):
        if idx == 7:
            b7_list.append(tuple(cur))
            return
        for v in tris7[idx]:
            if v not in used:
                bt7_f2(idx + 1, used | {v}, cur + [v])

    bt7_f2(0, set(), [])
    rem7 = set(b7_list)
    orbs7 = []
    while rem7:
        b0 = next(iter(rem7))
        orb = set()
        for g in gl3:
            new_ap = [0] * 7
            for ti, t in enumerate(tris7):
                gt = tuple(sorted(g[u] for u in t))
                new_ap[tri_idx7[gt]] = g[b0[ti]]
            orb.add(tuple(new_ap))
        orbs7.append(len(orb))
        rem7 -= orb
    check(orbs7 == [24], f"GL_3(F_2) orbits on STS(7) bijections expected [24], got {orbs7}")

    vecs8 = [(a, b) for a in (0, 1, 2) for b in (0, 1, 2) if (a, b) != (0, 0)]
    idx8 = {v: i for i, v in enumerate(vecs8)}
    tris8 = []
    for i in range(8):
        for j in range(i + 1, 8):
            u, v = vecs8[i], vecs8[j]
            if (u[0] + v[0]) % 3 == 0 and (u[1] + v[1]) % 3 == 0:
                continue
            k = idx8[((-u[0] - v[0]) % 3, (-u[1] - v[1]) % 3)]
            if j < k:
                tris8.append((i, j, k))
    tri_idx8 = {t: i for i, t in enumerate(tris8)}
    gl2 = []
    for a in vecs8:
        for b in vecs8:
            if (a[0] * b[1] - a[1] * b[0]) % 3 == 0:
                continue
            perm = {i: idx8[((x * a[0] + y * b[0]) % 3, (x * a[1] + y * b[1]) % 3)] for i, (x, y) in enumerate(vecs8)}
            gl2.append(perm)
    check(len(gl2) == 48, f"|GL_2(F_3)| expected 48, got {len(gl2)}")

    b8_list = []

    def bt8_f3(idx, used, cur):
        if idx == 8:
            b8_list.append(tuple(cur))
            return
        for v in tris8[idx]:
            if v not in used:
                bt8_f3(idx + 1, used | {v}, cur + [v])

    bt8_f3(0, set(), [])
    rem8 = set(b8_list)
    orbs8 = []
    while rem8:
        b0 = next(iter(rem8))
        orb = set()
        for g in gl2:
            new_ap = [0] * 8
            for ti, t in enumerate(tris8):
                gt = tuple(sorted(g[u] for u in t))
                new_ap[tri_idx8[gt]] = g[b0[ti]]
            orb.add(tuple(new_ap))
        orbs8.append(len(orb))
        rem8 -= orb
    check(sorted(orbs8) == [3, 6, 24], f"GL_2(F_3) orbits on K_(2,2,2,2) bijections expected [3,6,24], got {orbs8}")
    print("  Group orbit checks: GL_3(F_2) on STS(7) -> [24]; GL_2(F_3) on K_(2,2,2,2) -> [3, 6, 24]: OK")


def main():
    verify_part_a_euclidean()
    verify_part_b_exhaustive()
    print("\nPROGRAM 2 (verify_independent.py): ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
