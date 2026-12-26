# The diameter-constrained distance product

This directory contains the proposed mathematical proof, required certificate data, reproduction scripts and numerical evaluator for Erdős Problem 1045. It uses the ordered product \(M_n=\max\prod_{i\ne j}|z_i-z_j|\) subject to \(|z_i-z_j|\le2\). All references here are relative to the packet root.

## Result

The empty products are one and \(M_2=4\). At odd \(n\ge3\) the unique maximizing shape is regular, with
\[
                 M_n=n^n\sec^{n(n-1)}(\pi/(2n)).
\]
Every regular polygon of even order at least four fails. Indeed translate one pair of opposite points by the same small complex number. All contacts are preserved while the varying product is a positive constant times the squared modulus of a nonconstant polynomial in the translation. Use the maximum modulus principle. At four \(M_4=4096(7-4\sqrt3)\).

At even \(n=2m\ge6\), put \(b=\lfloor(m+1)/3\rfloor\). The maximizing shape is unique. Its diameter graph is a cycle on \(n-3\) vertices with three pendant edges whose attachment vertices cut the cycle into arcs of \(2b-1,\ 2(m-2b)-1,\ 2b-1\) edges. It has a reflection and, when \(6\mid n\), a third-turn symmetry. The exact value is the largest of the finite set of algebraic values specified by [ROOT, equations (1)–(3)](ROOT.md). The free coordinates are sines of contact directions in a symmetry sector, with a single linear closure equation when required. All the retained roots give feasible sites.

## Reading order

1. [SATURATION](SATURATION.md) establishes the local contact structure. [BRIDGE](BRIDGE.md) proves an inequality for both parities and the odd result.
2. [CORE](CORE.md) collects the elementary identities. [SINE](SINE.md) proves the entire graph comparison for even orders 6 through 14.
3. [BOX](BOX.md) gives the finite sign-energy comparisons. [CONE](CONE.md) forces all opposite diameters at even orders from 16.
4. [SECANT](SECANT.md) handles the remaining geometry through 126. [FROZEN](FROZEN.md) handles all even orders from 128. [ROOT](ROOT.md) gives the common value rule and the cases two and four.
5. The supplements [EVALUATION](EVALUATION.md), [DEGREE](DEGREE.md) and [TWELVE](TWELVE.md) provide numerical evaluation, a common field degree bound and an explicit scalar example. These are independent of the main verification chain in the sense that the main proof needs none of these supplements.

## Run from this folder

Use uv, managed Python 3.14 and assertions enabled. Each script has inline dependencies. On a new machine populate the uv cache by running each script listed in proof_replay.py with uv run --managed-python --python 3.14 before the offline replay. The complete verification assumes the uv cache has the declared script dependencies. They include python-flint, NumPy and SciPy. The proof replay runs one check at a time and limits the numerical libraries to one thread.

~~~powershell
uv run --no-project --offline --managed-python --python 3.14 proof_manifest.py proof-2106.tsv
uv run --no-project --offline --managed-python --python 3.14 proof_replay.py proof-2106.tsv
uv run maximum.py 7 10 126 128 132 --digits 30
uv run maximum_validate.py
~~~

[The proof manifest](proof-2106.tsv) fingerprints 37 required files. [The recorded clean replay](proof-2106.log) checked the hashes before and after running all 17 verification programs. The proof is computer-assisted. A replay checks the numerical statements and certificates. The mathematical deductions and correspondence to the programs merit independent inspection. Optional discovery programs and historical logs mentioned in the manuscripts are unnecessary to the reproduction above and are omitted where superseded by the combined replay.

The evaluator reports enclosures with radii. It checks its output at the requested precision and stops on an unsuccessful numerical proposal. See [the first 133 orders](maximum.log) and [selected 100-digit values](hundred.log). A guaranteed alternative approximation procedure appears in EVALUATION Section 5.

## Related work

The original [1958 question on p. 143](https://users.renyi.hu/~p_erdos/1958-05.pdf#page=19) concerns the absolute discriminant. [Hu](https://github.com/Rogerhu12/Erdos1045/tree/278303faeaad3d74b9e6eac8a82e2fe51e390a28) gives an eventual theorem, with an even threshold of \(2^{10^{120}}\). [Zhou](https://aixiv.online/abs/2612.04400) gives the full odd result. [Davis](https://itsdavis.com/solved-conjectures/results/erdos-1045-even/) proves a structural result from 1600. [Liu](https://doi.org/10.5281/zenodo.23433568) reports the maximum through nine.
