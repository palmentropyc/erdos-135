# Erdős Problem #135 (Partial Result): Exact Collinear and Concyclic Extremal Functions, Fano Extremizers at $n = 7$, and the Sporadic Obstruction at $n = 8$

## 1. Statement and Context

For a finite point set $A \subset \mathbb{R}^2$, let
$$D(A) = \bigl|\{\|x - y\|_2 : x, y \in A,\ x \ne y\}\bigr|$$
denote the number of distinct positive Euclidean distances determined by $A$. We call $A$ a **$(4,5)$-set** if every $4$-element subset $Q \subseteq A$ satisfies $D(Q) \ge 5$ (for $|A| \le 3$, this condition holds vacuously). Let
$$\varphi(n) = \min\{D(A) : A \subset \mathbb{R}^2,\ |A| = n,\ A \text{ is a }(4,5)\text{-set}\}.$$

**Original question (Erdős Problem #135) — already resolved in the negative.** Erdős asked whether $\varphi(n) \gg n^2$ for planar $(4,5)$-sets. Terence Tao (2024, [arXiv:2409.01343](https://arxiv.org/abs/2409.01343)) answered this question in the negative by constructing planar $n$-point $(4,5)$-sets with $D(A) = O(n^2 / \sqrt{\log n})$, combining Dumitrescu's classification of the eight forbidden $4$-point patterns with a randomized version of the parallelogram-free algebraic construction of Thiele and Dumitrescu.

**Existing verified partial results.** On the Erdős Problem a Day / MathMining tracker, Bitmatico (`sfksqx`, verified 2026-12-28; Zenodo 25731423) determined the exact small planar values $\varphi(5) = 5$, $\varphi(6) = 7$, $\varphi(7) = 8$, $\varphi(8) = 10$, proved the uniqueness up to similarity of the $7$-point planar extremizer, and gave planar upper bounds for $9 \le n \le 12$. On a line (Erdős Problem #757), Gyárfás–Lehel (1995, *JCTB* 64, p. 109) and Ma–Tang (2026, arXiv:2602.23282, Prop. 2.2, Lemmas 2.4–2.5) already proved the collinear structure recorded in Theorem 1 (weak-Sidon property, midpoint injectivity $m_H \le n - 2$, and linearity of the $3$-AP hypergraph), implying the lower bound $\varphi_{\mathrm{line}}(n) \ge \binom{n}{2} - (n - 2)$, without determining exact $\varphi_{\mathrm{line}}(n)$ or $\varphi_{\mathrm{circ}}(n)$.

**Scope of this note.** Because Tao's sub-quadratic planar construction lies in a sheared lattice rather than on a line or circle, it is natural to ask for the exact extremal functions when the $n$ points are restricted to a line or a circle:
$$\varphi_{\mathrm{line}}(n) = \min\{D(A) : A \subset \mathbb{R}^2 \text{ collinear},\ |A| = n,\ A \text{ is a }(4,5)\text{-set}\},$$
$$\varphi_{\mathrm{circ}}(n) = \min\{D(A) : A \subset \mathbb{R}^2 \text{ concyclic},\ |A| = n,\ A \text{ is a }(4,5)\text{-set}\}.$$
Equivalently, we determine the maximum number of repeated distances $r_{\mathrm{line}}(n) = \binom{n}{2} - \varphi_{\mathrm{line}}(n)$ and $r_{\mathrm{circ}}(n) = \binom{n}{2} - \varphi_{\mathrm{circ}}(n)$ for every integer $n \ge 1$.

---

## 2. Main Results

All theorems below are **proved by hand**; every finite witness, algebraic identity, and combinatorial classification is additionally double-checked by two independent pure-Python verification programs (`verify_all.py` and `verify_independent.py`).

### Theorem 1 (Edge-Disjoint Isosceles Packing Structure)
Let $n \ge 4$, and let $A \subset \mathbb{R}^2$ be a concyclic (or collinear) $(4,5)$-set of size $n$ with $r = \binom{n}{2} - D(A)$. Then:
1. No two disjoint pairs $\{a, b\}, \{c, d\} \subset A$ determine the same distance.
2. Every positive distance occurring in $A$ has multiplicity $1$ or $2$. Each distance of multiplicity $2$ forms a unique isosceles triple $T = \{a, v, b\}$ (a degenerate triangle / $3$-AP on a line) with distinguished **apex** $v$ satisfying $\|v - a\|_2 = \|v - b\|_2$. Consequently, $r$ equals the exact number of repeated distances.
3. Distinct repeated distances have distinct apices; in particular, $r \le n$ on any circle, and $r \le n - 2$ on any line (since the two extreme points cannot be midpoints).
4. The $r$ repeated-distance triangles $T_1, \dots, T_r$ are pairwise **edge-disjoint** in the complete graph $K_n$ on $A$. In particular, $r \le \mathrm{tp}(K_n)$, where $\mathrm{tp}(K_n)$ is the maximum number of edge-disjoint triangles in $K_n$.

### Theorem 2 (Exact Collinear Extremal Function for All $n \ge 1$)
For every integer $n \ge 1$,
$$\varphi_{\mathrm{line}}(n) = \begin{cases} 0 & n = 1, \\ 1 & n = 2, \\ 2 & n = 3, \\ 5 & n = 4, \\ 8 & n = 5, \\ \binom{n}{2} - (n - 2) & n \ge 6. \end{cases}$$
Equivalently, for $n \ge 4$, the maximum number of repeated distances is $r_{\mathrm{line}}(4) = 1$, $r_{\mathrm{line}}(5) = 2$, and $r_{\mathrm{line}}(n) = n - 2$ for all $n \ge 6$.

### Theorem 3 (Exact Concyclic Extremal Function for All $n \ge 1$)
For every integer $n \ge 1$,
$$\varphi_{\mathrm{circ}}(n) = \begin{cases} 0 & n = 1, \\ 1 & n = 2, \\ 1 & n = 3, \\ 5 & n = 4, \\ 8 & n = 5, \\ 11 & n = 6, \\ 14 & n = 7, \\ 21 & n = 8, \\ \binom{n}{2} - n & n \ge 9. \end{cases}$$
Equivalently, for $n \ge 4$, the maximum number of repeated distances is $r_{\mathrm{circ}}(n) = 1, 2, 4, 7, 7, 9, 10, 11, \dots$: the circle attains the apex bound $r = n$ at $n = 7$ (via a Fano-plane realization) and for every $n \ge 9$, with a unique sporadic obstruction $r_{\mathrm{circ}}(8) = 7 < 8$ at $n = 8$.

### Theorem 4 (Exact Classification of Extremal Concyclic $7$-Point Sets)
Every $7$-point concyclic $(4,5)$-set achieving $\varphi_{\mathrm{circ}}(7) = 14$ is similar (up to rotation, reflection, and circle radius) to one of **exactly two** sets of $29$-th roots of unity:
$$A_7^{(1)} = \{e^{2\pi i h / 29} : h \in H\}, \qquad A_7^{(2)} = \{e^{4\pi i h / 29} : h \in H\},$$
where $H = \langle 7 \rangle = \{1, 7, 16, 20, 23, 24, 25\} \subset \mathbb{F}_{29}^\times$ is the unique subgroup of order $7$. Each realizes the Fano plane $\mathrm{STS}(7)$ via the identity $7^{k+1} + 7^{k+3} \equiv 2 \cdot 7^k \pmod{29}$.

### Theorem 5 (2-Adic Alternating Bisection Extension Lemma)
- **(Concyclic form.)** Let $A_0 \subset \mathbb{Q}/\mathbb{Z}$ be a concyclic $(4,5)$-set of size $n_0 \ge 4$ with $r_0$ repeated distances such that every $x \in A_0$ has odd denominator. Suppose $\{b_0, y_0\} \subset A_0$ is a **free pair** (not an edge of any of the $r_0$ repeated-distance triangles of $A_0$), and let $b_1 \in A_0 \setminus \{b_0, y_0\}$. Choose $\delta_1 \in \{0, 1\}$ so that $y_1 = (b_0 + y_0 + \delta_1)/2 \bmod 1$ has reduced denominator divisible by $2$ (i.e., $2$-adic valuation $-1$), and define recursively for $k \ge 2$ either solution $y_k \in \mathbb{Q}/\mathbb{Z}$ to $2 y_k \equiv b_{(k-1)\bmod 2} + y_{k-1} \pmod 1$ (both halves have $\tilde{v}_2(y_k) = -k$ for $k \ge 2$).
  Then for every $k \ge 1$, the set $A_k = A_0 \cup \{y_1, \dots, y_k\} \subset \mathbb{Q}/\mathbb{Z}$ is a concyclic $(4,5)$-set of size $n_0 + k$ with exactly $r_0 + k$ repeated distances.
- **(Collinear form.)** Let $B_0 \subset \mathbb{Z}$ be a collinear $(4,5)$-set of size $n_0 \ge 4$ with $r_0$ repeated distances. Suppose $\{b_0, y_0\} \subset B_0$ is a free pair with $b_0 + y_0$ odd, and let $b_1 \in B_0 \setminus \{b_0, y_0\}$. Define recursively $y_k = (b_{(k-1)\bmod 2} + y_{k-1})/2 \in \mathbb{Q}$ for $k \ge 1$. Then for every $k \ge 1$, the set $B_k = B_0 \cup \{y_1, \dots, y_k\} \subset \mathbb{Q}$ is a collinear $(4,5)$-set of size $n_0 + k$ with exactly $r_0 + k$ repeated distances.

---

## 3. Proof of Theorem 1

*(Credit note: the collinear case of Theorem 1—weak-Sidon property, midpoint injectivity $m_H \le n - 2$, and linearity of the $3$-AP hypergraph—was already proved by Gyárfás–Lehel (1995, JCTB 64, p. 109) and Ma–Tang (2026, arXiv:2602.23282, Prop. 2.2, Lemmas 2.4–2.5). We present a unified concyclic proof covering $S^1$ and recovering the line case via the arc embedding.)*

By similarity invariance, assume a concyclic set $A$ lies on the unit circle $S^1 = \{e^{2\pi i \theta} : \theta \in \mathbb{R}/\mathbb{Z}\}$, and identify $A$ with a finite subset of $\mathbb{R}/\mathbb{Z}$. For $t \in \mathbb{R}/\mathbb{Z}$, write $\|t\| = \min(\{t\}, 1 - \{t\}) \in [0, 1/2]$, where $\{t\} \in [0, 1)$ is the fractional part. The Euclidean distance between $e^{2\pi i \alpha}$ and $e^{2\pi i \beta}$ is $2 \sin(\pi \|\alpha - \beta\|)$. Since $u \mapsto 2\sin(\pi u)$ is strictly increasing on $[0, 1/2]$, two pairs $\{\alpha, \beta\}$ and $\{\gamma, \delta\}$ have equal Euclidean distance if and only if $\|\alpha - \beta\| = \|\gamma - \delta\|$.

For a collinear set $B \subset \mathbb{R}$, translating and rescaling so that $B \subset [0, 1/4]$ and mapping $x \mapsto e^{2\pi i x} \in S^1$ gives $\|x - y\| = |x - y|$ for all $x, y \in B$, preserving all distance equalities and inequalities identically. Thus it suffices to prove parts (1)–(4) for concyclic sets $A \subset \mathbb{R}/\mathbb{Z}$ of size $n \ge 4$, and then add the extreme-point observation for lines.

**(1) No disjoint equal chords.** Suppose $\{a, b\}$ and $\{c, d\}$ are disjoint pairs in $A$ with $\|a - b\| = \|c - d\|$. Then $b - a \equiv \pm(d - c) \pmod 1$.
- If $b - a \equiv d - c \pmod 1$, then $c - a \equiv d - b \pmod 1$, so $\|c - a\| = \|d - b\|$.
- If $b - a \equiv c - d \pmod 1$, then $d - a \equiv c - b \pmod 1$, so $\|d - a\| = \|c - b\|$.

In either case, the six unordered pairs of $Q = \{a, b, c, d\}$ satisfy two distinct pair-equalities on disjoint pairs of pairs, so $D(Q) \le 6 - 2 = 4$, contradicting the $(4,5)$-property.

**(2) Multiplicity at most $2$ and isosceles triples.** Fix any distance $u \in (0, 1/2]$ realized in $A$, and let $G_u$ be the graph on $A$ whose edges are pairs at circular distance $u$. Every vertex $x \in A$ has at most two neighbors in $G_u$ (namely $x \pm u \pmod 1$, or at most one if $u = 1/2$), so $\Delta(G_u) \le 2$. By (1), $G_u$ has no matching of size $2$. Every graph with at least one edge, maximum degree at most $2$, and no matching of size $2$ is isomorphic to $K_2$, $P_3$ (two adjacent edges on three vertices), or $K_3$: indeed, pick any edge $xy$; every other edge must touch $\{x, y\}$, so at most one extra edge hits $x$ (say $xz$) and at most one hits $y$ (say $yw$); if both exist, they must intersect to avoid a $2$-matching, forcing $z = w$ and $G_u \cong K_3$.

Could $G_u \cong K_3$ on $\{a, b, c\}$? Since $n \ge 4$, pick any $d \in A \setminus \{a, b, c\}$. The $6$ pairs of $\{a, b, c, d\}$ consist of the $3$ edges of $K_3$ (all at distance $u$) plus $3$ pairs incident to $d$, giving $D(\{a, b, c, d\}) \le 1 + 3 = 4$, a contradiction. Thus $G_u \cong K_2$ (multiplicity $1$) or $G_u \cong P_3$ (multiplicity $2$). Each repeated distance $u$ therefore defines a unique triple $T = \{a, v, b\}$ with apex $v$ satisfying $\|v - a\| = \|v - b\| = u$. Since $a \ne b$, we must have $u < 1/2$ (otherwise $v + 1/2 \equiv v - 1/2 \pmod 1$), so $\{a, b\} = \{v - u, v + u\}$ and hence
$$2v \equiv a + b \pmod 1.$$
Because every repeated distance has multiplicity exactly $2$, each contributes $2 - 1 = 1$ to $\binom{n}{2} - D(A)$, so $r = \binom{n}{2} - D(A)$ equals the number of repeated distances.

**(3) Distinct apices.** Suppose a single vertex $v \in A$ is the apex of two distinct repeated-distance paths $a - v - b$ (leg length $u_1$) and $c - v - d$ (leg length $u_2 \ne u_1$). Since $u_1 \ne u_2$, we have $\{a, b\} \cap \{c, d\} = \emptyset$. Also $a + b \equiv 2v \equiv c + d \pmod 1$, so $a - c \equiv d - b \pmod 1$, giving $\|a - c\| = \|d - b\|$ for the disjoint pairs $\{a, c\}$ and $\{d, b\}$, contradicting (1). Therefore $r \le n$ on $S^1$. On a line $\mathbb{R}$, $2v = a + b$ with $a \ne b$ forces $\min(a, b) < v < \max(a, b)$, so neither $\min B$ nor $\max B$ can be an apex; hence $r \le n - 2$ on $\mathbb{R}$.

**(4) Edge-disjoint triangles.** Let $T_1 = \{a_1, v_1, b_1\}$ (apex $v_1$, leg length $u_1$) and $T_2 = \{a_2, v_2, b_2\}$ (apex $v_2 \ne v_1$, leg length $u_2 \ne u_1$) be two distinct repeated-distance triangles.
- *Leg vs. leg:* Impossible because $u_1 \ne u_2$.
- *Base vs. leg:* Suppose $\{a_1, b_1\}$ is a leg of $T_2$; by relabeling, $v_2 = b_1$ and $a_2 = a_1$, so $T_2 = \{a_1, b_1, b_2\}$ with $\|b_1 - a_1\| = \|b_1 - b_2\| = u_2$. If $b_2 = v_1$, then $\|b_1 - v_1\| = \|b_1 - a_1\| = \|v_1 - a_1\|$, making $\{a_1, v_1, b_1\}$ equilateral, impossible by (2). Thus $b_2 \notin \{a_1, v_1, b_1\}$, and in the $4$-set $Q = \{a_1, v_1, b_1, b_2\}$ we have $\|v_1 - a_1\| = \|v_1 - b_1\| = u_1$ and $\|b_1 - a_1\| = \|b_1 - b_2\| = u_2$ (with $u_1 \ne u_2$). These are two disjoint pairs of equal-length edges in $Q$, so $D(Q) \le 6 - 2 = 4$, contradiction.
- *Base vs. base:* Suppose $\{a_1, b_1\} = \{a_2, b_2\}$. Since $v_1 \ne v_2$ and $v_i \notin \{a_1, b_1\}$, the $4$-set $Q = \{a_1, b_1, v_1, v_2\}$ satisfies $\|v_1 - a_1\| = \|v_1 - b_1\| = u_1$ and $\|v_2 - a_1\| = \|v_2 - b_1\| = u_2$, again giving $D(Q) \le 6 - 2 = 4$, contradiction.

Thus $T_1, \dots, T_r$ are pairwise edge-disjoint triangles in $K_n$, so $r \le \mathrm{tp}(K_n)$. $\square$

### Corollary 1.1 (Degree-Parity Bounds for $n = 4, 5, 6, 7, 8$)
Let $H \subseteq K_n$ be the union of $r$ edge-disjoint triangles. Then $|E(H)| = 3r$ and every vertex $v \in V(K_n)$ has even degree $\deg_H(v)$.
- **$n = 4$:** Every vertex of $K_4$ has odd degree $3$, so $\deg_H(v) \le 2$, giving $3r \le \frac{1}{2}(4 \cdot 2) = 4 \implies r \le 1$.
- **$n = 5$:** $K_5$ has $10$ edges and all degrees $4$. If $r = 3$, then $|E(H)| = 9$, so $K_5 \setminus H$ consists of a single edge $uw$, giving $\deg_H(u) = \deg_H(w) = 3$ (odd), impossible. Hence $r \le 2$.
- **$n = 6$:** Every vertex of $K_6$ has odd degree $5$, so $\deg_H(v) \le 4$, giving $3r \le \frac{1}{2}(6 \cdot 4) = 12 \implies r \le 4$.
- **$n = 7$:** $r \le 7$, and equality $r = 7$ forces $|E(H)| = 21 = \binom{7}{2}$, i.e., $H = K_7$, a Steiner triple system $\mathrm{STS}(7)$.
- **$n = 8$:** Every vertex of $K_8$ has odd degree $7$, so $\deg_H(v) \le 6$, giving $3r \le \frac{1}{2}(8 \cdot 6) = 24 \implies r \le 8$. Equality $r = 8$ forces $\deg_H(v) = 6$ for every vertex $v$, so $K_8 \setminus H$ is $1$-regular (a perfect matching $M_4$ of $4$ disjoint edges), and hence $H \cong K_{2,2,2,2}$. $\square$

---

## 4. Proof of Theorem 5 (2-Adic Alternating Bisection Extension Lemma)

Let $v_2 : \mathbb{Q} \to \mathbb{Z} \cup \{+\infty\}$ denote the standard $2$-adic valuation ($v_2(0) = +\infty$, and $v_2(2^e p / q) = e$ for odd integers $p, q$).

**Concyclic case.** Define the truncated valuation $\tilde{v}_2 : \mathbb{Q}/\mathbb{Z} \to \mathbb{Z}_{\le 0}$ by $\tilde{v}_2(t + \mathbb{Z}) = \min(v_2(t), 0)$. This is well-defined because adding any integer $m \in \mathbb{Z}$ (with $v_2(m) \ge 0$) leaves $v_2(t)$ unchanged whenever $v_2(t) < 0$, and preserves $v_2 \ge 0$ otherwise. Moreover:
1. $\tilde{v}_2(-z) = \tilde{v}_2(z) = \tilde{v}_2(\|z\|)$ for all $z \in \mathbb{Q}/\mathbb{Z}$, since $\|z\| \in \{t, 1 - t\}$ for $t \in [0, 1)$, and $1 - t \equiv -t \pmod 1$.
2. $\tilde{v}_2(z + w) \ge \min(\tilde{v}_2(z), \tilde{v}_2(w))$, with equality whenever $\tilde{v}_2(z) \ne \tilde{v}_2(w)$.

By hypothesis, $\tilde{v}_2(x) = 0$ for all $x \in A_0$, and $\tilde{v}_2(y_1) = -1$ by the choice of $\delta_1 \in \{0, 1\}$ (explicitly, if $b_0 = p/M$ and $y_0 = q/M$ with odd $M$, choose $\delta_1 = 0$ when $p + q$ is odd and $\delta_1 = 1$ when $p + q$ is even, so $b_0 + y_0 + \delta_1 = (p + q + M\delta_1)/M$ has odd numerator and dividing by $2$ gives $v_2 = -1$). By induction on $k \ge 2$, since $\tilde{v}_2(b_{(k-1)\bmod 2}) = 0 > -(k-1) = \tilde{v}_2(y_{k-1})$, we have $\tilde{v}_2(b_{(k-1)\bmod 2} + y_{k-1}) = -(k-1)$, and dividing by $2$ gives $\tilde{v}_2(y_k) = -k$.

We now prove by induction on $k \ge 1$ that $A_k = A_{k-1} \cup \{y_k\}$ is a concyclic $(4,5)$-set of size $n_0 + k$ with $r_0 + k$ repeated distances. Write $b = b_{(k-1)\bmod 2} \in \{b_0, b_1\}$.
- *Distinctness:* For every $x \in A_{k-1}$, $\tilde{v}_2(x) \ge -(k-1) > -k = \tilde{v}_2(y_k)$, so $y_k \notin A_{k-1}$ and $|A_k| = n_0 + k$.
- *Valuation separation of new and old chords:* Every old chord $\|x - x'\|$ ($x, x' \in A_{k-1}$) satisfies $\tilde{v}_2(\|x - x'\|) \ge -(k-1)$, while every new chord $\|y_k - x\|$ ($x \in A_{k-1}$) satisfies $\tilde{v}_2(\|y_k - x\|) = \tilde{v}_2(y_k - x) = -k$. Hence **no new chord equals any old chord**.
- *Unique repeated new chord:* Two new chords $\|y_k - x\|$ and $\|y_k - x'\|$ ($x \ne x' \in A_{k-1}$) are equal if and only if $y_k - x \equiv -(y_k - x') \pmod 1$, i.e.,
  $$x + x' \equiv 2 y_k \equiv b + y_{k-1} \pmod 1$$
  (note $\delta_1 \equiv 0 \pmod 1$ when $k = 1$).
  - If $k = 1$ and $\{x, x'\} \ne \{b_0, y_0\}$, then $x, x', b_0, y_0$ are four distinct elements of $A_0$ (if $x = b_0$, then $x' = y_0$) satisfying $x - b_0 \equiv y_0 - x' \pmod 1$, so $\|x - b_0\| = \|y_0 - x'\|$, contradicting Theorem 1(1) for $A_0$.
  - If $k \ge 2$, then $\tilde{v}_2(b + y_{k-1}) = -(k-1)$, whereas every element of $A_{k-1} \setminus \{y_{k-1}\}$ has $\tilde{v}_2 \ge -(k-2)$. Thus at least one of $x, x'$ must equal $y_{k-1}$, forcing the other to equal $b$.
  Consequently, $\|y_k - b\| = \|y_k - y_{k-1}\|$ is the **unique** equality among new chords; all other new chords are distinct from each other and from all old chords. In particular, $A_k$ has exactly $r_0 + k$ repeated distances.
- *Verification of the $(4,5)$-property:* Any $4$-subset of $A_{k-1}$ satisfies $(4,5)$ by the induction hypothesis. Consider any $4$-subset $Q = \{y_k, u, v, w\}$ with distinct $u, v, w \in A_{k-1}$. Its $3$ new chords ($\tilde{v}_2 = -k$) are disjoint from its $3$ old chords ($\tilde{v}_2 \ge -(k-1)$).
  - If $\{b, y_{k-1}\} \not\subset \{u, v, w\}$, the $3$ new chords are pairwise distinct; since $A_{k-1}$ is a $(4,5)$-set of size $\ge 4$, Theorem 1(2) forbids equilateral triangles in $A_{k-1}$, so $\{u, v, w\}$ determines at least $2$ distinct old chords, giving $D(Q) \ge 3 + 2 = 5$.
  - If $\{u, v, w\} = \{b, y_{k-1}, w\}$, the $3$ new chords give $2$ distinct distances. We claim $\{b, y_{k-1}, w\}$ has $3$ distinct old chords, i.e., $\{b, y_{k-1}\}$ is not an edge of any repeated-distance triangle in $A_{k-1}$:
    - For $k = 1$, $\{b_0, y_0\}$ is a free pair in $A_0$ by hypothesis.
    - For $k \ge 2$, every chord in $A_{k-1}$ incident to $y_{k-1}$ has $\tilde{v}_2 = -(k-1)$, while every chord not incident to $y_{k-1}$ has $\tilde{v}_2 \ge -(k-2)$. Thus any isosceles triangle in $A_{k-1}$ containing $y_{k-1}$ must have $y_{k-1}$ as its apex! By the uniqueness proved at step $k - 1$, the unique isosceles triangle in $A_{k-1}$ with apex $y_{k-1}$ is $\{b', y_{k-1}, y_{k-2}\}$, where $b' = b_{(k-2)\bmod 2} \ne b$. We check $b \notin \{b', y_{k-1}, y_{k-2}\}$: $b \ne b'$ by alternation; $b \ne y_{k-1}$ since $\tilde{v}_2(b) = 0 > -(k-1)$; and $b \ne y_{k-2}$ because for $k = 2$ we chose $b_1 \ne y_0$, while for $k \ge 3$ we have $\tilde{v}_2(b) = 0 > -(k-2) = \tilde{v}_2(y_{k-2})$.
    Hence $\{b, y_{k-1}, w\}$ determines $3$ distinct old chords, giving $D(Q) = 2 + 3 = 5$.

**Collinear case.** The proof on $\mathbb{Q}$ is verbatim using the ordinary $2$-adic valuation $v_2$ (with $v_2(0) = +\infty$): every $x \in B_0 \subset \mathbb{Z}$ has $v_2(x) \ge 0$, $v_2(y_1) = v_2((b_0 + y_0)/2) = -1$ because $b_0 + y_0$ is odd, and by induction $v_2(y_k) = -k$ for all $k \ge 1$. Two new distances $|y_k - x|$ and $|y_k - x'|$ ($x \ne x' \in B_{k-1}$) coincide iff $x + x' = 2 y_k = b + y_{k-1}$, and every remaining step carries over word for word (using the fact that no three collinear points can form an equilateral triangle). $\square$

---

## 5. Proof of Theorem 2 (Exact Collinear Formula)

- **$n = 1, 2, 3$:** Clearly $\varphi_{\mathrm{line}}(1) = 0$ ($\{0\}$) and $\varphi_{\mathrm{line}}(2) = 1$ ($\{0, 1\}$). For $n = 3$, the $(4,5)$-condition is vacuous; any $3$ distinct real points $x_1 < x_2 < x_3$ have $x_3 - x_1 > \max(x_2 - x_1, x_3 - x_2)$, so $D(A) \ge 2$, attained by $\{0, 1, 2\}$.
- **$n = 4$:** By definition, $D(A) \ge 5$, attained by $\{0, 1, 2, 5\}$ (distances $\{1, 2, 3, 4, 5\}$).
- **$n = 5$:** By Theorem 1 and Corollary 1.1, $r_{\mathrm{line}}(5) \le \mathrm{tp}(K_5) = 2$, so $\varphi_{\mathrm{line}}(5) \ge \binom{5}{2} - 2 = 8$. Equality is attained by $\{0, 1, 2, 5, 8\}$, whose $8$ distances are $\{1, 2, 3, 4, 5, 6, 7, 8\}$ (repeated distances $1$ and $3$ at midpoints $1$ and $5$; every $4$-subset avoids at least one of the two triples $\{0,1,2\}$ and $\{2,5,8\}$, except none has both since $|\{0,1,2,5,8\}|=5$, and no two disjoint pairs have equal difference).
- **$n \ge 6$:** By Theorem 1(3), $r_{\mathrm{line}}(n) \le n - 2$, so $\varphi_{\mathrm{line}}(n) \ge \binom{n}{2} - (n - 2)$. For the matching upper bound, take the $6$-point integer set
  $$B_0 = \{0, 4, 7, 8, 9, 14\}.$$
  Its $\binom{6}{2} = 15$ pairwise differences are:
  $$1\text{ (twice: }7\text{--}8\text{--}9),\quad 4\text{ (twice: }0\text{--}4\text{--}8),\quad 5\text{ (twice: }4\text{--}9\text{--}14),\quad 7\text{ (twice: }0\text{--}7\text{--}14),$$
  together with the $7$ multiplicity-$1$ differences $\{2, 3, 6, 8, 9, 10, 14\}$ ($11$ distinct distances, $r = 4 = 6 - 2$). To see directly that $B_0$ is a $(4,5)$-set: any $4$-subset $Q \subset B_0$ with $D(Q) \le 4$ would have to contain two repeated distances (since no distance has multiplicity $\ge 3$ and no disjoint pairs share a distance), hence would have to contain two of the four $3$-APs $\{0,4,8\}$, $\{0,7,14\}$, $\{7,8,9\}$, $\{4,9,14\}$. Every pair of these four $3$-APs shares at most one point (so their union has size $\ge 5$), impossible inside a $4$-subset!

  Finally, the four $3$-APs cover $12$ of the $15$ pairs in $B_0$; the $3$ free pairs are $\{0, 9\}$, $\{4, 7\}$, and $\{8, 14\}$. Choosing the free pair $\{b_0, y_0\} = \{0, 9\}$ (note $0 + 9 = 9$ is odd) and $b_1 = 4 \in B_0 \setminus \{0, 9\}$, Theorem 5 (collinear form) yields for every $n = 6 + k \ge 6$ a collinear $(4,5)$-set $B_k \subset \mathbb{Q}$ of size $n$ with $r = 4 + k = n - 2$ repeated distances, i.e., $D(B_k) = \binom{n}{2} - (n - 2)$. (Scaling by $2^k$ gives explicit integer coordinates in $[0, 14 \cdot 2^k]$.) $\square$

---

## 6. Proof of Theorem 4 (Classification of Extremal Concyclic $7$-Point Sets)

Let $A \subset \mathbb{R}/\mathbb{Z}$ be a $7$-point concyclic $(4,5)$-set with $D(A) = 14$, i.e., $r = \binom{7}{2} - 14 = 7$. By Theorem 1 and Corollary 1.1, the $7$ repeated-distance triangles $T_0, \dots, T_6$ partition the $21$ edges of $K_7$ into $7$ edge-disjoint triangles (a Steiner triple system $\mathrm{STS}(7)$) equipped with a bijection $L \mapsto a(L)$ assigning to each triangle $L$ a distinct apex $a(L) \in L$.

**Step 1: Uniqueness of $\mathrm{STS}(7)$.** Label the vertices $\{0, 1, \dots, 6\}$. Since $\deg_{K_7}(0) = 6$, the $3$ triangles containing $0$ partition $\{1, \dots, 6\}$ into $3$ pairs; WLOG they are $\{0,1,3\}$, $\{0,2,6\}$, $\{0,4,5\}$. Vertex $1$ is already paired with $0$ and $3$; its remaining $2$ triangles partition $\{2, 6, 4, 5\}$ without reusing $\{2, 6\}$ or $\{4, 5\}$, so $1$ pairs $2$ with one of $\{4, 5\}$ (WLOG $4$ by swapping $4 \leftrightarrow 5$) and $6$ with the other ($5$), forcing $\{1,2,4\}$ and $\{1,5,6\}$. Of the $6$ remaining edges, only $\{2,3\}$ and $\{2,5\}$ touch vertex $2$, forcing $\{2,3,5\}$ and leaving $\{3,4,6\}$. Thus $\mathcal{T}$ is uniquely the cyclic system $L_k = \{k, k+1, k+3\} \pmod 7$, isomorphic to the projective plane $\mathrm{PG}(2, 2)$ on $\mathbb{F}_2^3 \setminus \{0\}$.

**Step 2: $\operatorname{GL}_3(\mathbb{F}_2)$ acts transitively on all apex bijections of $\mathrm{PG}(2,2)$.** Fix any apex bijection $a$ of $\mathrm{PG}(2,2)$. Pick any point $p_0$, let $L_0 = a^{-1}(p_0)$, and let $q, r$ be the other two points of $L_0$. Then $L_q = a^{-1}(q)$ and $L_r = a^{-1}(r)$ are distinct lines meeting $L_0$ at $q$ and $r$ respectively, so their unique intersection point $s \in L_q \cap L_r$ lies outside $L_0$. Thus $(p_0, q, s)$ is an ordered basis of $\mathbb{F}_2^3$. Applying an element of $\operatorname{GL}_3(\mathbb{F}_2)$, we may assume $p_0 = e_1$, $q = e_2$, $s = e_3$ (so $r = e_1 + e_2$). This fixes:
$$a(\{e_1, e_2, e_1+e_2\}) = e_1, \quad a(\{e_2, e_3, e_2+e_3\}) = e_2, \quad a(\{e_1+e_2, e_3, e_1+e_2+e_3\}) = e_1+e_2.$$
The remaining $4$ points are $e_3, e_1+e_3, e_2+e_3, e_1+e_2+e_3$, and the remaining $4$ lines (listing only their unassigned points) are:
$$M_1: \{e_3, e_1+e_3\}, \quad M_2: \{e_2+e_3, e_1+e_2+e_3\}, \quad M_3: \{e_1+e_3, e_1+e_2+e_3\}, \quad M_4: \{e_1+e_3, e_2+e_3\}.$$
Since $e_3$ appears only in $M_1$, we are forced to set $a(M_1) = e_3$. The remaining three lines form a $3$-cycle on $\{e_1+e_3, e_2+e_3, e_1+e_2+e_3\}$, admitting exactly two completions:
- $a(M_2) = e_2+e_3,\ a(M_3) = e_1+e_2+e_3,\ a(M_4) = e_1+e_3$;
- $a(M_2) = e_1+e_2+e_3,\ a(M_3) = e_1+e_3,\ a(M_4) = e_2+e_3$.

The involution $g \in \operatorname{GL}_3(\mathbb{F}_2)$ defined by $g(e_1) = e_1$, $g(e_2) = e_1 + e_2$, $g(e_3) = e_3$ fixes $L_0$ and $M_1$ (with their apices), swaps $L_q \leftrightarrow L_r$ (with their apices), fixes $M_2$ while swapping $e_2+e_3 \leftrightarrow e_1+e_2+e_3$, and swaps $M_3 \leftrightarrow M_4$. Hence $g$ maps the first completion to the second. Therefore **all apex bijections of $\mathrm{STS}(7)$ lie in a single $\operatorname{GL}_3(\mathbb{F}_2)$-orbit**, so after relabeling we may assume $a(L_k) = k$ for every $k \in \mathbb{Z}/7\mathbb{Z}$.

**Step 3: Exact solution of the Singer circulant system over $\mathbb{R}/\mathbb{Z}$.** The $7$ midpoint equations $2 x_k \equiv x_{k+1} + x_{k+3} \pmod 1$ ($k \in \mathbb{Z}/7\mathbb{Z}$) read $(S^3 + S - 2)x \equiv 0 \pmod 1$, where $(Sx)_k = x_{k+1}$. Direct expansion modulo $S^7 - 1$ verifies the integer polynomial identity
$$(-3 + 3S + S^2 - S^3 + S^4 + S^5)(S^3 + S - 2) \equiv S^2 - 8S + 7 = (S - 1)(S - 7) \pmod{S^7 - 1}.$$
(Coefficient check modulo $S^7 - 1$: $S^0$: $6 + 1 = 7$; $S^1$: $-3 - 6 + 1 = -8$; $S^2$: $3 - 2 = 1$; $S^3$: $-3 + 1 + 2 = 0$; $S^4$: $3 - 1 - 2 = 0$; $S^5$: $1 + 1 - 2 = 0$; $S^6$: $-1 + 1 = 0$.)
Applying this integer operator to $(S^3 + S - 2)x \equiv 0 \pmod 1$ yields $(x_{k+2} - x_{k+1}) \equiv 7(x_{k+1} - x_k) \pmod 1$ for all $k \in \mathbb{Z}/7\mathbb{Z}$. Letting $d = x_1 - x_0 \in \mathbb{R}/\mathbb{Z}$, induction gives $x_{k+1} - x_k \equiv 7^k d \pmod 1$ for $0 \le k \le 6$. Hence:
1. $x_3 - x_0 = (1 + 7 + 49)d = 57d$, so the $k = 0$ equation $(x_3 - x_0) + (x_1 - x_0) \equiv 0 \pmod 1$ gives $58d \equiv 0 \pmod 1$.
2. Summing $x_{k+1} - x_k$ around the $7$-cycle gives $0 \equiv \sum_{k=0}^6 7^k d = \frac{7^7 - 1}{6} d = 137257 d \pmod 1$.

Since $\gcd(58, 137257) = \gcd(2 \cdot 29, 29 \cdot 4733) = 29$, we obtain $29 d \equiv 0 \pmod 1$. Thus $d = a/29 \pmod 1$ for some $a \in \mathbb{F}_{29}^\times$ (as $a = 0$ makes all points coincide). Using $6 \cdot 5 \equiv 1 \pmod{29}$, we have $1 + 7 + \dots + 7^{k-1} \equiv 5(7^k - 1) \pmod{29}$, so setting $c = 5a \in \mathbb{F}_{29}^\times$ and $t = x_0 - c/29 \in \mathbb{R}/\mathbb{Z}$ gives
$$x_k \equiv t + \frac{c \cdot 7^k}{29} \pmod 1 \qquad (k = 0, 1, \dots, 6).$$

**Step 4: Exactly two similarity classes.** Let $H = \langle 7 \rangle = \{1, 7, 16, 20, 23, 24, 25\} \subset \mathbb{F}_{29}^\times$ (order $7$). Multiplying $c$ by $7$ cyclically shifts the index $k$ (same point set), and multiplying $c$ by $-1$ reflects the circle about $t$. Since $|H| = 7$ is odd, $-1 \notin H$, so $H \cdot \{\pm 1\}$ has order $14$, which has index $2$ in $\mathbb{F}_{29}^\times$ (order $28$), with coset representatives $c = 1$ and $c = 2$ (as $2 \notin H \cup (-H)$).

Conversely, both $A_7^{(1)} = \{h/29 : h \in H\}$ and $A_7^{(2)} = \{2h/29 : h \in H\}$ are valid $(4,5)$-sets with $D = 14$: because $c \cdot H$ ($c \in \{1, 2\}$) satisfies $c \cdot 7^{k+1} + c \cdot 7^{k+3} \equiv 2c \cdot 7^k \pmod{29}$, every chord length in $\{1/29, \dots, 14/29\}$ appears among the $21$ pairs—specifically, the $7$ leg lengths $\|c(7^{k+1} - 7^k)/29\| = \|6c \cdot 7^k/29\|$ are the $7$ distinct elements of $\pm 6c H$ (each occurring twice, as the two legs of the $k$-th triangle), and the $7$ base lengths $\|c(7^{k+3} - 7^{k+1})/29\| = \|17c \cdot 7^k/29\|$ are the $7$ distinct elements of $\pm 17c H$ (each occurring once, since $17/6 \equiv 17 \cdot 5 = 85 \equiv -2 \notin H \cup (-H)$!). Thus every distance in $\{1/29, \dots, 14/29\}$ has multiplicity $1$ or $2$, no two disjoint pairs share a distance, and every pair of the $7$ triangles shares at most one vertex (so no $4$-subset can contain two triangles), which guarantees $D(Q) \ge 5$ for every $4$-subset $Q$!

Finally, $A_7^{(1)}$ and $A_7^{(2)}$ are not isometric: sorting $H$ in $\{0, \dots, 28\}$ gives $\{1, 7, 16, 20, 23, 24, 25\}$ with sorted circular gap multiset $\{1, 1, 3, 4, 5, 6, 9\}$, whereas $2H \bmod 29 = \{2, 3, 11, 14, 17, 19, 21\}$ has sorted gap multiset $\{1, 2, 2, 3, 3, 8, 10\}$. $\square$

---

## 7. Proof of Theorem 3 (Exact Concyclic Formula and the $n = 8$ Obstruction)

### 7.1. Small cases $n \le 7$
- **$n = 1, 2$:** $\varphi_{\mathrm{circ}}(1) = 0$, $\varphi_{\mathrm{circ}}(2) = 1$.
- **$n = 3$:** The $(4,5)$-condition is vacuous, and an equilateral triangle $\{0, 1/3, 2/3\} \subset \mathbb{R}/\mathbb{Z}$ gives $\varphi_{\mathrm{circ}}(3) = 1$.
- **$n = 4, 5, 6$:** By Theorem 1 and Corollary 1.1, $r_{\mathrm{circ}}(4) \le 1$, $r_{\mathrm{circ}}(5) \le 2$, $r_{\mathrm{circ}}(6) \le 4$. Embedding the optimal collinear witnesses from Theorem 2 into $[0, 1/4] \subset \mathbb{R}/\mathbb{Z}$—namely $\{0,1,2,5\}/20$, $\{0,1,2,5,8\}/32$, and $\{0,4,7,8,9,14\}/56$—achieves equality, giving $\varphi_{\mathrm{circ}}(4) = 5$, $\varphi_{\mathrm{circ}}(5) = 8$, $\varphi_{\mathrm{circ}}(6) = 11$.
- **$n = 7$:** By Theorem 1(3), $r_{\mathrm{circ}}(7) \le 7$; by Theorem 4, $A_7^{(1)}$ achieves $r = 7$, so $\varphi_{\mathrm{circ}}(7) = 14$.

### 7.2. The Sporadic Obstruction at $n = 8$: Proof that $r_{\mathrm{circ}}(8) = 7$

**Upper bound $r_{\mathrm{circ}}(8) \le 7$ (proved completely by hand).** Suppose for contradiction that an $8$-point concyclic $(4,5)$-set $A \subset \mathbb{R}/\mathbb{Z}$ has $r = 8$ repeated distances. By Theorem 1 and Corollary 1.1, the $8$ repeated-distance triangles decompose $H = K_8 \setminus M_4 \cong K_{2,2,2,2}$, where $M_4$ is a perfect matching of $4$ missing edges, and the triangles carry a bijection $T \mapsto a(T) \in T$ to the $8$ vertices.

**Step 1: Uniqueness of the triangle decomposition of $K_{2,2,2,2}$.** Write the $4$ missing edges (parts) as $P_0 = \{0,1\}$, $P_1 = \{2,3\}$, $P_2 = \{4,5\}$, $P_3 = \{6,7\}$. Every triangle in $K_{2,2,2,2}$ meets $3$ distinct parts. At vertex $0$, the $3$ incident triangles partition $P_1 \cup P_2 \cup P_3$ into $3$ edges, one between each pair of parts (if two edges lay between $P_1$ and $P_2$, the third would be $P_3 = \{6, 7\} \notin E(H)$). Relabeling inside $P_1, P_2, P_3$, assume the $3$ triangles at $0$ are:
$$(0, 2, 4), \qquad (0, 3, 6), \qquad (0, 5, 7).$$
The $3$ triangles at vertex $1$ must form a second $3$-edge matching of $P_1 \cup P_2 \cup P_3$ disjoint from $\{(2,4), (3,6), (5,7)\}$, and the remaining $6$ edges of $K_{2,2,2}$ on $P_1 \cup P_2 \cup P_3$ must decompose into $2$ triangles:
- If $1$ pairs $2$ with $5$, then $(3,6)$ is unavailable, forcing $(1,3,7)$ and $(1,4,6)$; the $6$ leftover edges form the $6$-cycle $3 - 4 - 7 - 2 - 6 - 5 - 3$ (no triangles).
- If $1$ pairs $2$ with $6$, then $(5,7)$ is unavailable, forcing $(1,4,7)$ and $(1,3,5)$; the $6$ leftover edges form the $6$-cycle $2 - 5 - 6 - 4 - 3 - 7 - 2$ (no triangles).
- Thus $1$ must pair $2$ with $7$, giving $(1, 2, 7)$. The two choices for the other two triangles at $1$ are:
  - $(1, 5, 6)$ and $(1, 3, 4)$: leftover $6$-cycle $2 - 5 - 3 - 7 - 4 - 6 - 2$ (no triangles);
  - $(1, 3, 5)$ and $(1, 4, 6)$: leftover edges decompose uniquely into the two triangles $(2, 5, 6)$ and $(3, 4, 7)$!

Hence the triangle decomposition of $K_{2,2,2,2}$ is **unique up to isomorphism**. It is canonically realized on $V = \mathbb{F}_3^2 \setminus \{(0,0)\}$: the $4$ missing edges are the $4$ opposite pairs $\{v, -v\}$, and the $8$ triangles are the $8$ affine lines of $\mathbb{F}_3^2$ not passing through $(0,0)$:
$$L_0: x = 1,\quad L_1: x = 2,\quad L_2: y = 1,\quad L_3: y = 2,$$
$$L_4: x + y = 1,\quad L_5: x + y = 2,\quad L_6: x - y = 1,\quad L_7: x - y = 2.$$
Explicitly, $L_0 = \{(1,0),(1,1),(1,2)\}$, $L_1 = \{(2,0),(2,1),(2,2)\}$, $L_2 = \{(0,1),(1,1),(2,1)\}$, $L_3 = \{(0,2),(1,2),(2,2)\}$, $L_4 = \{(1,0),(0,1),(2,2)\}$, $L_5 = \{(2,0),(0,2),(1,1)\}$, $L_6 = \{(1,0),(2,1),(0,2)\}$, $L_7 = \{(2,0),(1,2),(0,1)\}$. The group $\operatorname{GL}_2(\mathbb{F}_3)$ (order $48$) acts by automorphisms of this incidence structure.

**Step 2: $\operatorname{GL}_2(\mathbb{F}_3)$ classifies all apex bijections into exactly three orbits.** Partition the $8$ lines into the $4$ parallel pairs $\{L_0, L_1\}$, $\{L_2, L_3\}$, $\{L_4, L_5\}$, $\{L_6, L_7\}$, and write $-L$ for the line parallel to $L$.

- **Case A: $a(-L) = -a(L)$ for all $4$ parallel pairs.** Then $a$ induces a derangement $\pi$ of the $4$ one-dimensional subspaces $\mathbb{P}^1(\mathbb{F}_3)$ (mapping the parallel class of $L$ to the line $\langle a(L) \rangle$); conversely, since each line $L$ intersects each non-parallel opposite pair $\{v, -v\}$ in a unique point, $\pi$ uniquely determines $a$. Because $\operatorname{PGL}_2(\mathbb{F}_3) = \operatorname{GL}_2(\mathbb{F}_3)/\{\pm I\} \cong S_4$ acts as the full symmetric group on $\mathbb{P}^1(\mathbb{F}_3)$, the $9$ derangements split into exactly **two orbits**:
  - **Orbit 1 (3 double transpositions):** Representative $O_1$:
    $$a(L_0)=(1,0),\ a(L_1)=(2,0),\ a(L_2)=(0,1),\ a(L_3)=(0,2),$$
    $$a(L_4)=(2,2),\ a(L_5)=(1,1),\ a(L_6)=(2,1),\ a(L_7)=(1,2).$$
  - **Orbit 2 (6 four-cycles):** Representative $O_2$:
    $$a(L_0)=(1,0),\ a(L_1)=(2,0),\ a(L_2)=(2,1),\ a(L_3)=(1,2),$$
    $$a(L_4)=(2,2),\ a(L_5)=(1,1),\ a(L_6)=(0,2),\ a(L_7)=(0,1).$$

- **Case B: $a(-L) \ne -a(L)$ for at least one parallel pair.** Since $\operatorname{GL}_2(\mathbb{F}_3)$ acts transitively on the $24$ incident flags $(v, L)$ with stabilizer of order $2$ (at $((1,0), L_0)$, the reflection $(x, y) \mapsto (x, -y)$), we may map the non-opposite pair so that $a(L_0) = (1, 0)$ and $a(L_1) \in \{(2, 1), (2, 2)\}$; using the reflection, we may assume $a(L_1) = (2, 1)$.

  Now $L_6 = \{(1,0), (2,1), (0,2)\}$ has two points already assigned, forcing $a(L_6) = (0, 2)$. Deleting the assigned points $(1,0), (2,1), (0,2)$ from the remaining five lines leaves:
  $$L_2: \{(0,1), (1,1)\}, \quad L_5: \{(1,1), (2,0)\}, \quad L_4: \{(0,1), (2,2)\}, \quad L_3: \{(2,2), (1,2)\}, \quad L_7: \{(0,1), (1,2), (2,0)\}.$$
  Each of the three choices for $a(L_7)$ uniquely forces the remaining four lines:
  - $a(L_7) = (0,1) \implies$ **Completion $C_1$**: $a(L_2)=(1,1), a(L_5)=(2,0), a(L_4)=(2,2), a(L_3)=(1,2)$.
  - $a(L_7) = (1,2) \implies$ **Completion $C_2$**: $a(L_3)=(2,2), a(L_4)=(0,1), a(L_2)=(1,1), a(L_5)=(2,0)$.
  - $a(L_7) = (2,0) \implies$ **Completion $C_3$**: $a(L_5)=(1,1), a(L_2)=(0,1), a(L_4)=(2,2), a(L_3)=(1,2)$.

  Direct matrix multiplication over $\mathbb{F}_3$ verifies that
  $$M_2 = \begin{pmatrix} 1 & 2 \\ 1 & 0 \end{pmatrix} \in \operatorname{GL}_2(\mathbb{F}_3) \quad (\det = 1), \qquad M_3 = \begin{pmatrix} 1 & 2 \\ 2 & 0 \end{pmatrix} \in \operatorname{GL}_2(\mathbb{F}_3) \quad (\det = 2)$$
  map $C_2 \mapsto C_1$ and $C_3 \mapsto C_1$, respectively. Explicitly, applying $v \mapsto M_2 v$ gives $(1,0)\mapsto(1,1)$, $(2,1)\mapsto(1,2)$, $(1,1)\mapsto(0,1)$, $(2,2)\mapsto(0,2)$, $(0,1)\mapsto(2,0)$, $(2,0)\mapsto(2,2)$, $(0,2)\mapsto(1,0)$, $(1,2)\mapsto(2,1)$, which sends $(L_0,L_1,L_2,L_3,L_4,L_5,L_6,L_7)$ to $(L_2,L_3,L_7,L_6,L_5,L_4,L_0,L_1)$ and carries every apex of $C_2$ to the corresponding apex of $C_1$. Likewise, $v \mapsto M_3 v$ gives $(1,0)\mapsto(1,2)$, $(2,1)\mapsto(1,1)$, $(0,1)\mapsto(2,0)$, $(1,2)\mapsto(2,2)$, $(2,2)\mapsto(0,1)$, $(1,1)\mapsto(0,2)$, $(0,2)\mapsto(1,0)$, $(2,0)\mapsto(2,1)$, which sends $(L_0,L_1,L_2,L_3,L_4,L_5,L_6,L_7)$ to $(L_3,L_2,L_5,L_4,L_7,L_6,L_0,L_1)$ and carries every apex of $C_3$ to the corresponding apex of $C_1$.

  Hence all Case B bijections form a single **Orbit 3** (size $24$) represented by $C_1$.

**Step 3: Explicit integer row-combination contradictions for all three orbits.** For each line $L_j = \{u, v, w\}$ with apex $v = a(L_j)$, write $E_j := 2 x_v - x_u - x_w \equiv 0 \pmod 1$ ($j = 0, \dots, 7$). Any integer linear combination $\sum_{j=0}^7 c_j E_j$ must vanish modulo $1$.

- **Orbit 1 ($O_1$):** Computing directly from $E_0, \dots, E_7$:
  $$2(E_0 - E_1) - (E_4 - E_5) - (E_6 - E_7) = 6\bigl(x_{(1,0)} - x_{(2,0)}\bigr) \equiv 0 \pmod 1,$$
  $$2(E_2 - E_3) - (E_4 - E_5) + (E_6 - E_7) = 6\bigl(x_{(0,1)} - x_{(0,2)}\bigr) \equiv 0 \pmod 1,$$
  $$-(E_0 - E_1) - (E_2 - E_3) - 2(E_4 - E_5) = 6\bigl(x_{(1,1)} - x_{(2,2)}\bigr) \equiv 0 \pmod 1,$$
  $$-(E_0 - E_1) + (E_2 - E_3) - 2(E_6 - E_7) = 6\bigl(x_{(1,2)} - x_{(2,1)}\bigr) \equiv 0 \pmod 1.$$
  Since the $8$ points of $A$ are distinct, each of the $4$ disjoint chords $\|x_v - x_{-v}\|$ is a nonzero element of $\{1/6, 1/3, 1/2\}$. By the pigeonhole principle, two of these $4$ disjoint pairs have the exact same chord length, contradicting Theorem 1(1)!

- **Orbit 2 ($O_2$):** Computing directly from $E_0, \dots, E_7$:
  $$2 E_0 - E_1 + E_3 + E_5 + E_6 = 3\bigl(x_{(1,0)} - x_{(2,0)}\bigr) \equiv 0 \pmod 1,$$
  $$E_1 + E_3 + E_4 - E_6 + 2 E_7 = 3\bigl(x_{(0,1)} - x_{(0,2)}\bigr) \equiv 0 \pmod 1.$$
  Since $x_{(1,0)} \ne x_{(2,0)}$ and $x_{(0,1)} \ne x_{(0,2)}$, both disjoint pairs $\{(1,0),(2,0)\}$ and $\{(0,1),(0,2)\}$ have circular chord length $1/3$, contradicting Theorem 1(1)!

- **Orbit 3 ($C_1$):** Computing directly from $E_0, \dots, E_7$:
  $$E_1 + E_2 - E_4 + 2 E_5 + E_6 = 3\bigl(x_{(2,0)} - x_{(2,2)}\bigr) \equiv 0 \pmod 1,$$
  $$E_1 + 2 E_2 - E_3 + E_5 + E_7 = 3\bigl(x_{(1,1)} - x_{(1,2)}\bigr) \equiv 0 \pmod 1.$$
  Since $\{(2,0), (2,2)\}$ and $\{(1,1), (1,2)\}$ are **disjoint** pairs of distinct points, both have circular chord length $1/3$, contradicting Theorem 1(1)!

Every orbit yields a contradiction, so $r_{\mathrm{circ}}(8) \le 7$ and $\varphi_{\mathrm{circ}}(8) \ge \binom{8}{2} - 7 = 21$.

**Matching witness for $n = 8$ ($r = 7$, $D = 21$).** Take
$$A_8 = \left\{\frac{0}{57}, \frac{1}{57}, \frac{2}{57}, \frac{5}{57}, \frac{9}{57}, \frac{33}{57}, \frac{46}{57}, \frac{52}{57}\right\} \subset \mathbb{Q}/\mathbb{Z}.$$
Its $7$ repeated-distance isosceles triangles $(a, \text{apex}, b)$ modulo $57$ are:
- apex $0$: $(5, 0, 52)$ [$d = 5/57$, since $5 + 52 = 57 \equiv 0$],
- apex $1$: $(0, 1, 2)$ [$d = 1/57$],
- apex $2$: $(52, 2, 9)$ [$d = 7/57$, since $52 + 9 = 61 \equiv 4 = 2 \cdot 2$],
- apex $5$: $(1, 5, 9)$ [$d = 4/57$],
- apex $33$: $(0, 33, 9)$ [$d = 24/57$, since $0 + 9 = 9 \equiv 66 = 2 \cdot 33$],
- apex $46$: $(2, 46, 33)$ [$d = 13/57$, since $2 + 33 = 35 \equiv 92 = 2 \cdot 46$],
- apex $52$: $(1, 52, 46)$ [$d = 6/57$, since $1 + 46 = 47 \equiv 104 = 2 \cdot 52$].

These $7$ triangles have distinct apices and distinct repeated chord lengths $\{1, 4, 5, 6, 7, 13, 24\}/57$, and the remaining $14$ chords have pairwise distinct lengths disjoint from these $7$, giving $D(A_8) = 21$ and $D(Q) \ge 5$ for all $\binom{8}{4} = 70$ quadruples (verified exhaustively in both programs). Hence $\varphi_{\mathrm{circ}}(8) = 21$.

### 7.3. All $n \ge 9$: Base Set $A_0$ and Theorem 5
By Theorem 1(3), $r_{\mathrm{circ}}(n) \le n$, so $\varphi_{\mathrm{circ}}(n) \ge \binom{n}{2} - n$. For the matching upper bound, take the $9$-point base set
$$A_0 = \left\{\frac{0}{103}, \frac{1}{103}, \frac{4}{103}, \frac{7}{103}, \frac{14}{103}, \frac{24}{103}, \frac{52}{103}, \frac{81}{103}, \frac{99}{103}\right\} \subset \mathbb{Q}/\mathbb{Z}.$$
Every element of $A_0$ has odd denominator $103$. Its $9$ repeated-distance isosceles triangles $(a, \text{apex}, b)$ with chord lengths $d/103$ are:
- apex $0$: $(4, 0, 99)$ [$d = 4/103$],
- apex $1$: $(24, 1, 81)$ [$d = 23/103$],
- apex $4$: $(1, 4, 7)$ [$d = 3/103$],
- apex $7$: $(0, 7, 14)$ [$d = 7/103$],
- apex $14$: $(4, 14, 24)$ [$d = 10/103$],
- apex $24$: $(52, 24, 99)$ [$d = 28/103$],
- apex $52$: $(0, 52, 1)$ [$d = 51/103$],
- apex $81$: $(7, 81, 52)$ [$d = 29/103$],
- apex $99$: $(14, 99, 81)$ [$d = 18/103$].

The remaining $36 - 18 = 18$ pairs have pairwise distinct chord lengths disjoint from $\{3, 4, 7, 10, 18, 23, 28, 29, 51\}/103$, giving $D(A_0) = 27 = \binom{9}{2} - 9$, and every $4$-subset of $A_0$ determines at least $5$ distinct distances (the $9$ triangles are edge-disjoint, so any two share at most one vertex and hence cannot lie inside a $4$-subset, while no two disjoint pairs share a distance).

Since $9$ triangles cover $27$ of the $\binom{9}{2} = 36$ pairs in $A_0$, there are $9$ free pairs; in particular, $\{b_0, y_0\} = \{0/103, 81/103\}$ is not an edge of any of the $9$ triangles above! Moreover, $0 + 81 = 81$ is odd, so with $\delta_1 = 0$ we have $y_1 = 81/206$ ($v_2(y_1) = -1$). Choosing $b_1 = 1/103 \in A_0 \setminus \{0/103, 81/103\}$, Theorem 5 (concyclic form) produces for every $n = 9 + k \ge 9$ a concyclic $(4,5)$-set $A_k \subset \mathbb{Q}/\mathbb{Z}$ of size $n$ with $r = 9 + k = n$ repeated distances, i.e., $D(A_k) = \binom{n}{2} - n$. (Each $A_k$ consists of $(103 \cdot 2^k)$-th roots of unity.) $\square$

---

## 8. Computational Verification and Limits

- **What is proved by hand:** All five theorems (Theorems 1–5) are proved completely by hand above, including the uniqueness of $\mathrm{STS}(7)$ and $K_{2,2,2,2}$, the $\operatorname{GL}_3(\mathbb{F}_2)$ and $\operatorname{GL}_2(\mathbb{F}_3)$ orbit classifications, the polynomial identity at $n = 7$, the row-combination certificates at $n = 8$, and the $2$-adic alternating bisection induction for all $n \ge 6$ (line) and $n \ge 9$ (circle).
- **Independent computational checks:** Two separate pure-Python 3 standard-library scripts (`verify_all.py` and `verify_independent.py`, run via `sh run_all.sh` in under $2$ seconds) independently verify:
  1. All collinear and concyclic witnesses in exact `Fraction` arithmetic (brute-force over all $\binom{n}{4}$ quadruples for $n \le 16$, plus $v_2$-invariant and distance counts to $n = 40$) and independently in literal 2D Euclidean coordinates in $\mathbb{R}^2$ with certified cluster separation for $n \le 14$.
  2. Every algebraic identity and $\operatorname{GL}_2(\mathbb{F}_3)$ matrix used in Theorems 3 and 4.
  3. Exhaustive combinatorial triangle packing counts $\mathrm{tp}(K_4..K_7) = (1, 2, 4, 7)$, full $\operatorname{GL}_3(\mathbb{F}_2)$ and $\operatorname{GL}_2(\mathbb{F}_3)$ orbit enumerations, and exhaustive exact $\mathbb{Q}/\mathbb{Z}$ linear-system solves for all $24$ apex bijections of $\mathrm{STS}(7)$ (confirming exactly $2$ similarity classes) and all $8 \times 33 = 264$ systems of $K_{2,2,2,2}$ ($14{,}256$ solutions total, $2{,}016$ with distinct vertices, $0$ valid $(4,5)$-sets).
  4. Positive and negative controls in both scripts.
- **Limits:** These results resolve the collinear and concyclic restrictions of Erdős Problem #135 completely for all $n \ge 1$. They do not determine $\varphi(n)$ for general planar point sets (which Tao proved is $O(n^2/\sqrt{\log n})$) nor for points in general convex position.
