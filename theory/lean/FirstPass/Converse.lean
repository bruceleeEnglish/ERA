/-
The combinatorial steps of the converse for separable codes: inequality (13) and the Jensen
step of Theorem 5.6 of the paper.

Compiles with the pinned versions of Lean and Mathlib; see README.md and Audit.lean.

What is formalized here
* `centroid_bound`         (13): `(Σ pᵢ ⟨cᵢ, μᵢ⟩)² ≤ (Σ pᵢ ‖cᵢ‖²) (Σ pᵢ ‖μᵢ‖²)`
* `sum_le_of_concave_majorant`   the Jensen step: if `ĝ` is concave on `[0,1]`, `g ≤ ĝ` there and
                           `ĝ (1/N) = g (1/N)`, then `Σ g (pᵢ) ≤ N g (1/N)` for a probability vector
* `converse_of_cellwise`   the two steps combined: from the cell-wise bound `pᵢ ‖μᵢ‖² ≤ g (pᵢ)` to
                           `Σ pᵢ ‖μᵢ‖² ≤ N g (1/N)`

The Gaussian analysis (Lemmas A and B) and the full theorem for the standard Gaussian
measure are in Gaussian.lean, HalfSpace.lean and ConverseGaussian.lean; the latter uses the
Jensen step in its tangent-line form, so the abstract statements below are kept for reference.
-/
import Mathlib

namespace FirstPass

open scoped InnerProductSpace

/-- Inequality (13): the energy per lookup is at most the energy of the centroids
(Cauchy–Schwarz twice). -/
theorem centroid_bound {ι E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (s : Finset ι) (p : ι → ℝ) (c μ : ι → E) (hp : ∀ i ∈ s, 0 ≤ p i) :
    (∑ i ∈ s, p i * ⟪c i, μ i⟫_ℝ) ^ 2
      ≤ (∑ i ∈ s, p i * ‖c i‖ ^ 2) * ∑ i ∈ s, p i * ‖μ i‖ ^ 2 := by
  have h1 : |∑ i ∈ s, p i * ⟪c i, μ i⟫_ℝ| ≤ ∑ i ∈ s, p i * ‖c i‖ * ‖μ i‖ := by
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i hi => ?_)
    rw [abs_mul, abs_of_nonneg (hp i hi), mul_assoc]
    exact mul_le_mul_of_nonneg_left (abs_real_inner_le_norm _ _) (hp i hi)
  have h2 : (∑ i ∈ s, p i * ‖c i‖ * ‖μ i‖) ^ 2
      ≤ (∑ i ∈ s, p i * ‖c i‖ ^ 2) * ∑ i ∈ s, p i * ‖μ i‖ ^ 2 :=
    Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul s
      (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
      (fun i hi => mul_nonneg (hp i hi) (sq_nonneg _))
      (fun i _ => le_of_eq (by ring))
  have h3 : (∑ i ∈ s, p i * ⟪c i, μ i⟫_ℝ) ^ 2 ≤ (∑ i ∈ s, p i * ‖c i‖ * ‖μ i‖) ^ 2 := by
    rw [← sq_abs]
    exact pow_le_pow_left₀ (abs_nonneg _) h1 2
  exact h3.trans h2

/-- The Jensen step of Theorem 5.6. -/
theorem sum_le_of_concave_majorant {N : ℕ} (hN : 0 < N) {g ghat : ℝ → ℝ}
    (hconc : ConcaveOn ℝ (Set.Icc (0 : ℝ) 1) ghat)
    (hmaj : ∀ x ∈ Set.Icc (0 : ℝ) 1, g x ≤ ghat x)
    (heq : ghat (1 / N) = g (1 / N))
    (p : Fin N → ℝ) (hp0 : ∀ i, 0 ≤ p i) (hp1 : ∑ i, p i = 1) :
    ∑ i, g (p i) ≤ N * g (1 / N) := by
  have hNpos : (0 : ℝ) < N := by exact_mod_cast hN
  have hmem : ∀ i, p i ∈ Set.Icc (0 : ℝ) 1 := fun i =>
    ⟨hp0 i, by
      calc p i ≤ ∑ j, p j := Finset.single_le_sum (fun j _ => hp0 j) (Finset.mem_univ i)
        _ = 1 := hp1⟩
  have hw1 : ∑ _i : Fin N, (1 / N : ℝ) = 1 := by
    rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    field_simp
  have hJ := hconc.le_map_sum (t := Finset.univ) (w := fun _ : Fin N => (1 / N : ℝ)) (p := p)
    (fun _ _ => by positivity) hw1 (fun i _ => hmem i)
  simp only [smul_eq_mul, ← Finset.mul_sum, hp1, mul_one] at hJ
  -- hJ : 1 / N * ∑ i, ghat (p i) ≤ ghat (1 / N)
  have h3 : ∑ i, ghat (p i) ≤ N * ghat (1 / N) := by
    have h4 := mul_le_mul_of_nonneg_left hJ hNpos.le
    have h5 : (N : ℝ) * (1 / N * ∑ i, ghat (p i)) = ∑ i, ghat (p i) := by
      field_simp
    linarith
  calc ∑ i, g (p i) ≤ ∑ i, ghat (p i) := Finset.sum_le_sum fun i _ => hmaj _ (hmem i)
    _ ≤ N * ghat (1 / N) := h3
    _ = N * g (1 / N) := by rw [heq]

/-- The two steps combined: the cell-wise half-space bound implies the converse. -/
theorem converse_of_cellwise {N : ℕ} (hN : 0 < N) {g ghat : ℝ → ℝ}
    (hconc : ConcaveOn ℝ (Set.Icc (0 : ℝ) 1) ghat)
    (hmaj : ∀ x ∈ Set.Icc (0 : ℝ) 1, g x ≤ ghat x)
    (heq : ghat (1 / N) = g (1 / N))
    (p : Fin N → ℝ) (hp0 : ∀ i, 0 ≤ p i) (hp1 : ∑ i, p i = 1)
    (e : Fin N → ℝ) (hcell : ∀ i, e i ≤ g (p i)) :
    ∑ i, e i ≤ N * g (1 / N) :=
  (Finset.sum_le_sum fun i _ => hcell i).trans
    (sum_le_of_concave_majorant hN hconc hmaj heq p hp0 hp1)

end FirstPass
