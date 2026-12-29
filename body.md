# Erdős Problem #135 (Partial Result): Exact Collinear and Concyclic Extremal Functions for All $n$

**Note on status:** The original planar question of Erdős Problem #135 was already answered in the negative by Terence Tao (2024, arXiv:2409.01343). This submission proves exact all-$n$ extremal formulas, a complete $n = 7$ classification, and an $n = 8$ sporadic obstruction for the collinear and concyclic restrictions of the problem.

## Statement
For a finite point set $A \subset \mathbb{R}^2$, let $D(A)$ be the number of distinct positive Euclidean distances determined by $A$. Call $A$ a **$(4,5)$-set** if every $4$-element subset $Q \subseteq A$ satisfies $D(Q) \ge 5$ (vacuous for $|A| \le 3$). Erdős Problem #135 asks whether $\varphi(n) = \min\{D(A) : |A| = n,\ A \subset \mathbb{R}^2 \text{ is a }(4,5)\text{-set}\}$ satisfies $\varphi(n) \gg n^2$. We determine the exact collinear and concyclic extremal functions for every $n \ge 1$:
$$\varphi_{\mathrm{line}}(n) = \min\{D(A) : |A| = n,\ A \text{ collinear }(4,5)\text{-set}\}, \qquad \varphi_{\mathrm{circ}}(n) = \min\{D(A) : |A| = n,\ A \text{ concyclic }(4,5)\text{-set}\}.$$

## Known
- **Tao (2024, arXiv:2409.01343)** disproved Erdős's planar conjecture with planar $n$-point $(4,5)$-sets having $O(n^2/\sqrt{\log n})$ distinct distances, combining Dumitrescu's $8$-pattern analysis with a randomized Thiele–Dumitrescu algebraic construction.
- **Bitmatico (`sfksqx`, verified 2026-12-28; Zenodo 25731423)** computed the exact small planar values $\varphi(5)=5, \varphi(6)=7, \varphi(7)=8, \varphi(8)=10$, uniqueness of the $7$-point planar extremizer, and planar upper bounds for $9 \le n \le 12$.
- On a line (Erdős #757), Gyárfás–Lehel (1995) and Ma–Tang (2026, arXiv:2602.23282, Prop. 2.2, Lemmas 2.4–2.5) already proved the collinear structure in Theorem 1 (weak-Sidon, injective midpoints $m_H \le n-2$, linear 3-AP hypergraph), implying $\varphi_{\mathrm{line}}(n) \ge \binom{n}{2} - (n-2)$, without determining exact $\varphi_{\mathrm{line}}(n)$ or $\varphi_{\mathrm{circ}}(n)$.

## Result (all proved by hand)
1. **Theorem 1 (Edge-Disjoint Isosceles Packing):** For every concyclic (or collinear) $(4,5)$-set $A$ of size $n \ge 4$ with $r = \binom{n}{2} - D(A)$: no two disjoint pairs share a distance; every repeated distance has multiplicity $2$ (forming an isosceles triple $T = \{a, v, b\}$ with apex $v$); distinct repeated distances have distinct apices ($r \le n$ on a circle, $r \le n - 2$ on a line); and the $r$ triangles $T_1, \dots, T_r$ are pairwise edge-disjoint in $K_n$ ($r \le \mathrm{tp}(K_n)$).
2. **Theorem 2 (Collinear, all $n \ge 1$):** $\varphi_{\mathrm{line}}(1..5) = 0, 1, 2, 5, 8$, and
   $$\varphi_{\mathrm{line}}(n) = \binom{n}{2} - (n - 2) \qquad \text{for all } n \ge 6.$$
3. **Theorem 3 (Concyclic, all $n \ge 1$):** $\varphi_{\mathrm{circ}}(1..8) = 0, 1, 1, 5, 8, 11, 14, 21$, and
   $$\varphi_{\mathrm{circ}}(n) = \binom{n}{2} - n \qquad \text{for all } n \ge 9.$$
   The circle attains the apex bound $r = n$ at $n = 7$ and for all $n \ge 9$, with a **unique sporadic drop** $r_{\mathrm{circ}}(8) = 7 < 8$ at $n = 8$.
4. **Theorem 4 ($n = 7$ Classification):** Every concyclic $7$-point $(4,5)$-set achieving $\varphi_{\mathrm{circ}}(7) = 14$ is similar to one of **exactly two** sets of $29$-th roots of unity, $A_7^{(1)} = \{e^{2\pi i h/29} : h \in H\}$ and $A_7^{(2)} = \{e^{4\pi i h/29} : h \in H\}$, where $H = \langle 7 \rangle = \{1, 7, 16, 20, 23, 24, 25\} \subset \mathbb{F}_{29}^\times$ realizes the Fano plane $\mathrm{STS}(7)$ via $7^{k+1} + 7^{k+3} \equiv 2 \cdot 7^k \pmod{29}$.
5. **Theorem 5 ($2$-Adic Alternating Bisection):** Given an odd-denominator concyclic (resp. integer collinear) $(4,5)$-set with a free pair $\{b_0, y_0\}$ ($b_0 + y_0$ odd on $\mathbb{R}$) and anchor $b_1$, choosing the half $y_1$ with $\tilde{v}_2(y_1) = -1$ and bisecting $y_k = (b_{(k-1)\bmod 2} + y_{k-1})/2$ (any half mod $1$ for $k \ge 2$) forces $\tilde{v}_2(y_k) = -k$, adding one point and one repeated distance while preserving $(4,5)$.

## Method
- **Upper bounds:** Theorem 1 plus degree parity in $K_n$ gives $r \le 1, 2, 4, 7, 8$ for $n = 4..8$.
- **Classification at $n = 7$:** Uniqueness of $\mathrm{STS}(7)$ and transitivity of $\operatorname{GL}_3(\mathbb{F}_2)$ on its $24$ apex bijections yield $(S^3 + S - 2)x \equiv 0 \pmod 1$; multiplying by $(-3 + 3S + S^2 - S^3 + S^4 + S^5)$ gives $(S - 1)(S - 7)x \equiv 0$ and $29(x_1 - x_0) \equiv 0$, forcing $x_k \equiv t + c \cdot 7^k/29$.
- **Obstruction at $n = 8$:** Equality $r = 8$ forces the unique triangle decomposition of $K_{2,2,2,2}$ (the $8$ affine lines of $\mathbb{F}_3^2 \setminus \{0\}$). $\operatorname{GL}_2(\mathbb{F}_3)$ splits all $33$ apex bijections into $3$ orbits (sizes $3, 6, 24$), and explicit integer row combinations force disjoint equal chords in every orbit.
- **All-$n$ witnesses:** Theorem 5 applied to $B_0 = \{0,4,7,8,9,14\}$ (line, $n \ge 6$) and $A_0 = \{0,1,4,7,14,24,52,81,99\}/103$ (circle, $n \ge 9$), plus $A_8 = \{0,1,2,5,9,33,46,52\}/57$ at $n = 8$.

## How to check
Repository: https://github.com/palmentropyc/erdos-135
Run `sh run_all.sh` (pure Python 3 stdlib, < 2 s). It runs two independent verifiers (`verify_all.py`: exact `Fraction` + algebraic certificates; `verify_independent.py`: literal 2D Euclidean coordinates + exhaustive packing/group/linear solves over $\mathbb{Q}/\mathbb{Z}$), with positive and negative controls.

## What is not ours
The original problem is due to Erdős; the planar disproof is due to Tao (2024); small planar values $\varphi(5..8)$ and $n \le 12$ bounds are due to Bitmatico (`sfksqx`); the collinear case of Theorem 1 (weak-Sidon, $m_H \le n - 2$, linear 3-AP hypergraph) is due to Gyárfás–Lehel (1995) and Ma–Tang (2026). Proofs, text, and code were written by Google Gemini in Antigravity at Daniel Seijo's request, verified with Python scripts, and not reviewed by a human mathematician.

## Status
Complete hand-proved resolution of $\varphi_{\mathrm{line}}(n)$ and $\varphi_{\mathrm{circ}}(n)$ for all $n \ge 1$; general planar and convex-position asymptotics remain unaddressed here.
