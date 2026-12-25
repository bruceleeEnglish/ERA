# Lean 4 formalization

Nine source files, about 1,870 lines, on top of Mathlib. There is no `sorry`, and every theorem listed below depends only on `propext`, `Classical.choice` and `Quot.sound`, the three standard axioms of Lean. The numbers are those of the paper; Lemmas A and B are in [section 3 of the theory extension](../README.md#3-the-converse-for-separable-codes).

| file | statement | theorems |
|---|---|---|
| [`Allocation.lean`](FirstPass/Allocation.lean) | Theorem 4.3: the staircase allocation exists for every density and every price, stays in the menu, minimizes the Lagrangian of every segment, and has the least variance among all allocations that read no more bits. Each segment may have its own menu. | `exists_staircase`, `IsStaircase.valid`, `IsStaircase.le`, `lagrangian_min`, `staircase_optimal` |
| | Corollary 4.4 | `isStaircase_subbit`, `subbit_variance` |
| [`Corollaries.lean`](FirstPass/Corollaries.lean) | Corollary 4.5 (a), with the equality case | `sq_sum_div_le`, `sum_sq_div_eq_iff`, `uniform_variance` |
| | Corollary 4.5 (b) | `uniform_isStaircase_iff` |
| | Corollary 4.5 (c) | `sum_scale_le`, `uniform_ratio` |
| | Corollary 4.6 | `subbit_le_global` |
| | Corollary 5.1 | `sketch_interval` |
| [`Pooled.lean`](FirstPass/Pooled.lean) | Proposition 5.2, for independent errors that are sub-Gaussian with the stored variances (which Lemma 3.5 provides) | `pooled_lower_bound` |
| [`Converse.lean`](FirstPass/Converse.lean) | the inequality of Proposition 5.4 and the Jensen step of Theorem 5.6 | `centroid_bound`, `converse_of_cellwise` |
| [`Statements.lean`](FirstPass/Statements.lean) | short steps that complete the statements above: the bits of Corollary 4.4 add up to $`R`$ and its variance is the least; $`W=w_g`$ for proportional profiles in Corollary 4.5 (c); Corollary 5.1 with the price $`\lambda`$ eliminated; $`z_{\mathrm{eff}}^2\ge\min_jz_j^2`$ in Proposition 5.2; the equality case of Proposition 5.4 | `subbit_bits`, `subbit_optimal`, `sum_scale_eq`, `tail_price`, `sketch_iff`, `zeff_ge`, `centroid_eq_iff` |
| [`GaussianDefs.lean`](FirstPass/GaussianDefs.lean), [`Gaussian.lean`](FirstPass/Gaussian.lean) | Lemma B, in the form that the proof uses: for $`N\ge2`$ the tangent of $`g`$ at $`1/N`$ lies above $`g`$ on $`[0,1]`$ | `tangent_bound`, `tangent_at_zero_nonneg`, `tangent_at_one_nonneg`, `exists_Phi_eq` |
| [`HalfSpace.lean`](FirstPass/HalfSpace.lean) | Lemma A, the inequality, for the standard Gaussian measure of a finite-dimensional inner product space | `setIntegral_le_phi`, `norm_setIntegral_stdGaussian_le` |
| [`ConverseGaussian.lean`](FirstPass/ConverseGaussian.lean) | Theorem 5.6, both inequalities, for every $`N\ge2`$, every dimension and every partition into measurable cells, without further assumptions | `converse_stdGaussian`, `energy_per_lookup_le` |

**Not formalized:** the error law (Lemma 3.5), the limit in Proposition 5.4, the closed forms of Lemma 5.5, and the equality and strictness cases of Lemma A and Theorem 5.6. Their proofs are on the [theory page](../README.md). The numerical constants are results of numerical integration and simulation.

## Build

The toolchain (`lean-toolchain`, Lean 4.37.0-rc2) and all packages (`lake-manifest.json`) are pinned. Do not run `lake update`: it would move to another version of Mathlib. Lean and the compiled Mathlib take about 7 GB.

```bash
# once: the Lean version manager
curl https://elan.lean-lang.org/elan-init.sh -sSf | sh
source ~/.elan/env

cd theory/lean
lake exe cache get          # compiled Mathlib; without it, lake would build Mathlib for hours
lake build                  # our files: one to two minutes
lake env lean Audit.lean    # the axioms of all 33 theorems
grep -rnw sorry FirstPass   # no output
```

## Conventions

- `Rate` is the menu of read rates: `sub ρ` for a sub-bit code at rate `ρ`, `planes L` for `L` bit planes. `Rate.Valid` says that a rate belongs to the menu, and the fields of `Menu` are Assumption 4.2.
- The staircase $`\rho(\lambda)`$ is a relation, `IsStaircase m δ λ r`; `exists_staircase` shows that it is defined for all `δ` and `λ`.
- Thresholds appear in product form (`λ ≤ δ² γ_L` for $`\theta_L\le\delta^2/\lambda`$), so that no division by zero needs attention.
- $`I(1/N)`$ is written as `phi τ` with `Phi τ = 1/N`; the inverse of the distribution function does not occur.
