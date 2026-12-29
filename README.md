# Erdős Problem #135 (Partial Result): Exact Collinear and Concyclic Extremal Functions

The original planar question of Erdős Problem #135 (whether every planar $n$-point $(4,5)$-set determines $\gg n^2$ distinct distances) was answered in the negative by Terence Tao (2024, arXiv:2409.01343). This package proves by hand the exact collinear and concyclic extremal functions $\varphi_{\mathrm{line}}(n)$ and $\varphi_{\mathrm{circ}}(n)$ for **all** $n \ge 1$:
- **Collinear (Theorem 2):** $\varphi_{\mathrm{line}}(1..5) = 0, 1, 2, 5, 8$, and $\varphi_{\mathrm{line}}(n) = \binom{n}{2} - (n - 2)$ for all $n \ge 6$.
- **Concyclic (Theorem 3):** $\varphi_{\mathrm{circ}}(1..8) = 0, 1, 1, 5, 8, 11, 14, 21$, and $\varphi_{\mathrm{circ}}(n) = \binom{n}{2} - n$ for all $n \ge 9$, featuring a unique sporadic drop $r_{\mathrm{circ}}(8) = 7 < 8$ caused by the $\operatorname{GL}_2(\mathbb{F}_3)$-rigidity of $K_{2,2,2,2} = \mathrm{AG}(2,3) \setminus \{0\}$.
- **Fano classification at $n = 7$ (Theorem 4):** Every extremal $7$-point concyclic $(4,5)$-set is similar to one of exactly two cosets ($H$ and $2H$) of the order-$7$ subgroup $H = \langle 7 \rangle \subset \mathbb{F}_{29}^\times$ realizing $\mathrm{STS}(7)$.
- **All-$n$ constructions (Theorem 5):** A $2$-adic alternating bisection extension lemma uniformly yields explicit rational and root-of-unity extremizers for all $n \ge 6$ (line) and $n \ge 9$ (circle).

## Files and Reproduction

- `PROOF.md`: complete self-contained hand proof of Theorems 1–5.
- `body.md`: concise submission summary.
- `verify_all.py` and `verify_independent.py`: two independent pure-Python 3 verification suites (exact `Fraction` + algebraic certificates vs. literal 2D Euclidean coordinates + exhaustive packing/group/linear solves), both with positive and negative controls.
- Run `sh run_all.sh` (standard-library `python3` only; finishes in under 3 seconds and writes logs to `logs/`).

## Use of AI

This note, its proofs, and its verification scripts were written by Google Gemini in Antigravity at Daniel Seijo's request. Every computational check and algebraic certificate was verified with the included Python scripts (`sh run_all.sh`), and the work has not been reviewed by a human mathematician.
