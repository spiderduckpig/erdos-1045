# The maximum distance product for a planar set of diameter two

**Brian Yu · 26 December 2026 · Geometric Lean update**

[**Read the paper (PDF)**](paper/Erdos1045.pdf) · [LaTeX source](paper/) · [Proof guide](proof/README.md) · [Exact value rule](proof/ROOT.md) · [Numerical evaluator](proof/maximum.py) · [Lean proof of the value formula](lean/Solution.lean) · [Verification record](proof/proof-2106.log)

This is a proposed solution to [Erdős problem 1045](https://www.erdosproblems.com/1045). The geometric proof is computer-assisted. The manuscript has not been peer reviewed. **Lean formalization is in progress.**

For $n$ points $z_1,\dots,z_n$ in the complex plane with $|z_i-z_j|\le 2$, write

$$
M_n=\max \prod_{i\ne j}|z_i-z_j|.
$$

The product counts each pair twice. It equals the absolute discriminant of the monic polynomial with these roots.

## Main claim

The maximizing configuration is unique up to isometry and relabeling. For odd $n\ge 3$ it is a regular polygon, and

$$
M_n=n^n\sec^{n(n-1)}\!\left(\frac{\pi}{2n}\right).
$$

For even $n=2m\ge 6$ set $b=\lfloor(m+1)/3\rfloor$. Join two points if their distance is exactly two. The resulting graph consists of a cycle on $n-3$ vertices and **three pendant edges**. Their attachment sites divide the cycle into paths of lengths

$$
2b-1,\qquad 2(m-2b)-1,\qquad 2b-1.
$$

The configuration has reflection symmetry, and also threefold rotational symmetry when $6\mid n$. [The algebraic prescription](proof/ROOT.md) gives the value from finitely many roots. At the smaller orders $M_0=M_1=1$, $M_2=4$ and $M_4=4096(7-4\sqrt{3})$.

The proposed contribution is the all-order geometric argument, particularly the treatment of even orders. The predicted structure has a history. See [Cambie et al.](https://arxiv.org/abs/2603.07088), [Hu's eventual result](https://github.com/Rogerhu12/Erdos1045/tree/278303faeaad3d74b9e6eac8a82e2fe51e390a28), [Davis's structural results](https://itsdavis.com/solved-conjectures/results/erdos-1045-even/) and the [references in the proof guide](proof/README.md#related-work).

## Verification status

- The [mathematical draft](proof/README.md) includes the analytic reductions, the finite data and all 17 numerical verification programs. All 17 passed a clean replay with the [37 required file hashes](proof/proof-2106.tsv) checked before and after. This tests the certificates. The reductions and their correspondence with the programs remain open to scrutiny.
- The [Lean value theorem](lean/README.md) proves a separate finite algebraic prescription for every $n$ and constructs a nonempty finite set of optimizers. It passed a clean build and two kernel replays. It does not establish uniqueness.
- The [geometric Lean results](lean/README.md#geometric-results) now include the exact value and classification for every odd order $n\ge3$, for $n=16$ and for **every even order $n\ge128$**. In particular, Lean proves the uniqueness and the three-leaf structure in the large even range. At 4 and 6 there are direct proofs of the maximum. At every even order from 16 onward, every maximizer has a unique perfect matching of diameter pairs.
- The geometric proof for even orders 8 through 14 and 18 through 126 remains in progress. The [combined audit](lean/audit/geometry.txt) gives the statements and axiom checks for the included results.

Independent checks, especially of the finite comparisons and the transitions between ranges, are welcome.
