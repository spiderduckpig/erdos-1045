# The maximum ordered product at diameter two

This is a standalone snapshot of the exact value result for [Erdős problem 1045](https://www.erdosproblems.com/1045). It includes the Lean proof and instructions for replay. The separate conjecture about the geometry of all maximizing sets remains outside this package.

For n points in the complex plane all at pairwise distance at most two, let Δ be the product of the distances over **ordered** pairs of distinct indices. The theorem gives a finite prescription depending on n alone. It also returns a nonempty finite set of maximizing configurations. Its list of outputs need not exhaust all optimizers.

- The entry point in `Solution.lean` expands the objective and the diameter condition.
- `Erdos1045.erdos_1045` proves the value statement in the [Formal Conjectures formulation](https://google-deepmind.github.io/formal-conjectures/src/FormalConjectures/ErdosProblems/%C2%AB1045%C2%BB/).
- `Erdos1045.Decode.winners_nonempty` and `winner_optimal` give the configuration result.
- `Erdos1045.Decode.sizes` bounds the polynomial degrees, determinant orders, number of coordinate steps and sizes of candidate lists.
- `Erdos1045.exists_optimal_numberField` bounds the degree of a real number field containing all coordinates, squared distances and the optimum of one such configuration.
- `Erdos1045.M_eq_explicitValue` gives a second prescription using a separate determinant, root separation and one rational grid at a prescribed resolution.

The formulas use exact operations on finite lists of algebraic numbers. Lean represents real roots as mathematical objects. The theorem is a correctness proof, and the distribution does not include an efficient executable root solver. The worst-case sizes are enormous even for small n. See [the mathematical description](METHOD.md).

## Replay

Use the Lean version pinned in `lean-toolchain`. This distribution pins mathlib and its dependencies in the Lake manifest. From the package root, run the following in a fresh checkout. The first step obtains the mathlib build cache.

```text
lake exe cache get
lake build Challenge Solution
lake env lean --run audit/Verify.lean
lake env leanchecker -v Solution
lake env leanchecker --fresh -v Solution
```

In the recorded replay the mathlib cache was already in place. The local project build started empty. Both kernel checks passed. The audit checks the type of the value theorem against the target, independently expands the mathematical definitions, and inspects project definitions used in the right side. It rejects references to the original objective, supremum and optimizer predicates there. The printed axiom lists contain only propositional extensionality, classical choice and quotient soundness. A concise transcript is in [audit/replay.txt](audit/replay.txt).

## Scope and context

Algebraicity and algorithmic solvability of bounded polynomial optimization have a substantial history. See [Jeronimo, Perrucci and Tsigaridas](https://arxiv.org/abs/1112.0544) for degree bounds and [Jeronimo and Perrucci](https://arxiv.org/abs/1304.5558) for an exact probabilistic algorithm. This snapshot supplies a specific construction and a checked proof for this objective. It makes no priority claim for algorithmic solvability. For the geometric questions see [Cambie et al.](https://arxiv.org/abs/2603.07088) and [Hu's eventual theorem](https://github.com/Rogerhu12/Erdos1045).
