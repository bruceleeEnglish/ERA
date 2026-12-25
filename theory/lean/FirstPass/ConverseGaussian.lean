/-
The converse for separable codes: Theorem 5.6 of the paper, for the
standard Gaussian measure on a finite-dimensional real inner product space.

Main results
* `converse_stdGaussian`    for every measurable partition `A₁, …, A_N` (`N ≥ 2`) of the space,
      `Σ_i ‖∫_{A_i} z dγ‖² / γ(A_i) ≤ N² φ(τ_N)²`   with `Φ(τ_N) = 1/N`,
  that is, `Σ_i p_i ‖μ_i‖² ≤ N² I(1/N)²` (cells of measure zero contribute zero);
* `energy_per_lookup_le`    for any code words `c₁, …, c_N`,
      `(Σ_i ⟪c_i, ∫_{A_i} z dγ⟫)² ≤ (Σ_i γ(A_i) ‖c_i‖²) · N² φ(τ_N)²`,
  that is, `m = (E⟪c(z), z⟫)² / E‖c(z)‖² ≤ N² I(1/N)²`: inequality (14).

Here `φ = phi` is the standard normal density, `Φ = Phi` its distribution function and
`I(p) = φ(Φ⁻¹(p))`; the statements avoid `Φ⁻¹` by naming the point `τ_N` with `Φ(τ_N) = 1/N`
(it exists by `exists_Phi_eq`).

The proof combines
* `norm_setIntegral_stdGaussian_le` (HalfSpace.lean, Lemma A): a cell of measure `P(Z > a)` has
  a first moment of norm at most `φ(a)`;
* `tangent_bound`, `tangent_at_zero_nonneg`, `tangent_at_one_nonneg` (Gaussian.lean, Lemma B in
  tangent form): the tangent of `g(p) = I(p)² / p` at `p = 1/N` lies above `g` on `[0, 1]`;
* summation over the cells (the Jensen step, here in its tangent-line form).
-/
import FirstPass.Gaussian
import FirstPass.HalfSpace

noncomputable section

namespace FirstPass

open MeasureTheory ProbabilityTheory Function
open scoped InnerProductSpace

/-- `P(Z > -τ) = Φ(τ)`. -/
theorem gaussianReal_Ioi_neg (τ : ℝ) :
    gaussianReal 0 1 (Set.Ioi (-τ)) = ENNReal.ofReal (Phi τ) := by
  have h1 : (gaussianReal 0 1).real (Set.Ioi (-τ)) = Phi τ := by
    have h := probReal_compl_eq_one_sub (μ := gaussianReal 0 1) (measurableSet_Iic (a := -τ))
    rw [Set.compl_Iic] at h
    have h2 : (gaussianReal 0 1).real (Set.Iic (-τ)) = Phi (-τ) := rfl
    rw [h, h2, Phi_neg]
    ring
  rw [← h1, ofReal_measureReal]

/-- The tangent of `g(p) = I(p)² / p` at `p₀ = Φ(τ₀)`. -/
def tangent (τ₀ p : ℝ) : ℝ := phi τ₀ ^ 2 / Phi τ₀ + slope τ₀ * (p - Phi τ₀)

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]
  [MeasurableSpace E] [BorelSpace E]

/-- Lemma A in the coordinate `τ`: a cell of measure `Φ(τ)` has a first moment of norm at most
`φ(τ)`. -/
theorem cell_bound {A : Set E} (hA : MeasurableSet A) {τ : ℝ}
    (hτ : (stdGaussian E).real A = Phi τ) :
    ‖∫ z in A, z ∂(stdGaussian E)‖ ≤ phi τ := by
  have hp : stdGaussian E A = gaussianReal 0 1 (Set.Ioi (-τ)) := by
    rw [gaussianReal_Ioi_neg, ← hτ, ofReal_measureReal]
  have h := norm_setIntegral_stdGaussian_le hA hp
  rwa [phi_neg] at h

/-- The energy of one cell is below the tangent, for every cell (of any measure in `[0, 1]`). -/
theorem cell_energy_le {τ₀ : ℝ} (hτ₀ : τ₀ ≤ 0) {A : Set E} (hA : MeasurableSet A) :
    ‖∫ z in A, z ∂(stdGaussian E)‖ ^ 2 / (stdGaussian E).real A
      ≤ tangent τ₀ ((stdGaussian E).real A) := by
  have hp0 : 0 ≤ (stdGaussian E).real A := measureReal_nonneg
  have hp1 : (stdGaussian E).real A ≤ 1 := measureReal_le_one
  rcases eq_or_lt_of_le hp0 with h0 | h0
  · -- a cell of measure zero
    rw [← h0, div_zero]
    have h := tangent_at_zero_nonneg hτ₀
    unfold tangent
    linarith
  rcases eq_or_lt_of_le hp1 with h1 | h1
  · -- a cell of full measure: its first moment is the mean, which is zero
    have hA1 : stdGaussian E A = 1 := (ENNReal.toReal_eq_one_iff _).mp h1
    have hAc : stdGaussian E Aᶜ = 0 := (prob_compl_eq_zero_iff hA).mpr hA1
    have hint : Integrable (fun z : E => z) (stdGaussian E) := IsGaussian.integrable_id
    have hsum := integral_add_compl hA hint
    rw [setIntegral_measure_zero _ hAc, add_zero, integral_id_stdGaussian] at hsum
    rw [hsum, norm_zero, h1]
    have h := tangent_at_one_nonneg hτ₀
    unfold tangent
    simpa using h
  · -- a cell of measure in `(0, 1)`
    obtain ⟨τ, hτ⟩ := exists_Phi_eq h0 h1
    have hc := cell_bound hA hτ.symm
    have ht := tangent_bound hτ₀ τ
    have hG : ‖∫ z in A, z ∂(stdGaussian E)‖ ^ 2 / (stdGaussian E).real A
        ≤ phi τ ^ 2 / Phi τ := by
      rw [hτ]
      gcongr
    unfold tangent
    rw [← hτ] at hG ⊢
    linarith

/-- **Theorem 5.6** (second inequality of (14)): for every measurable partition of the space
into `N ≥ 2` cells, `Σ_i p_i ‖μ_i‖² ≤ N² I(1/N)²`. -/
theorem converse_stdGaussian {N : ℕ} (hN : 2 ≤ N) (A : Fin N → Set E)
    (hA : ∀ i, MeasurableSet (A i)) (hdisj : Pairwise (Disjoint on A))
    (hcover : ⋃ i, A i = Set.univ) {τN : ℝ} (hτN : Phi τN = 1 / N) :
    ∑ i, ‖∫ z in A i, z ∂(stdGaussian E)‖ ^ 2 / (stdGaussian E).real (A i)
      ≤ (N : ℝ) ^ 2 * phi τN ^ 2 := by
  have h2 : (2 : ℝ) ≤ N := by exact_mod_cast hN
  have hNpos : (0 : ℝ) < N := by linarith
  have hτ0 : τN ≤ 0 := by
    by_contra h
    have hlt := Phi_strictMono (not_le.mp h)
    rw [Phi_zero, hτN] at hlt
    have : (1 : ℝ) / N ≤ 1 / 2 := one_div_le_one_div_of_le (by norm_num) h2
    linarith
  have hsum : ∑ i, (stdGaussian E).real (A i) = 1 := by
    rw [← measureReal_iUnion_fintype hdisj hA, hcover, probReal_univ]
  calc ∑ i, ‖∫ z in A i, z ∂(stdGaussian E)‖ ^ 2 / (stdGaussian E).real (A i)
      ≤ ∑ i, tangent τN ((stdGaussian E).real (A i)) :=
        Finset.sum_le_sum fun i _ => cell_energy_le hτ0 (hA i)
    _ = (N : ℝ) ^ 2 * phi τN ^ 2 := by
        unfold tangent
        rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib, hsum]
        simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul, hτN]
        field_simp
        ring

/-- **Theorem 5.6**, inequality (14): for any code words `c_i`, the energy per lookup
`m = (E⟪c(z), z⟫)² / E‖c(z)‖²` of the code that selects `c_i` on the cell `A_i` satisfies
`m ≤ N² I(1/N)²`.  Here `E⟪c(z), z⟫ = Σ_i ⟪c_i, ∫_{A_i} z dγ⟫` and
`E‖c(z)‖² = Σ_i γ(A_i) ‖c_i‖²`. -/
theorem energy_per_lookup_le {N : ℕ} (hN : 2 ≤ N) (A : Fin N → Set E)
    (hA : ∀ i, MeasurableSet (A i)) (hdisj : Pairwise (Disjoint on A))
    (hcover : ⋃ i, A i = Set.univ) {τN : ℝ} (hτN : Phi τN = 1 / N) (c : Fin N → E) :
    (∑ i, ⟪c i, ∫ z in A i, z ∂(stdGaussian E)⟫_ℝ) ^ 2
      ≤ (∑ i, (stdGaussian E).real (A i) * ‖c i‖ ^ 2) * ((N : ℝ) ^ 2 * phi τN ^ 2) := by
  have hconv := converse_stdGaussian hN A hA hdisj hcover hτN
  have hCS : (∑ i, ⟪c i, ∫ z in A i, z ∂(stdGaussian E)⟫_ℝ) ^ 2
      ≤ (∑ i, (stdGaussian E).real (A i) * ‖c i‖ ^ 2)
        * ∑ i, ‖∫ z in A i, z ∂(stdGaussian E)‖ ^ 2 / (stdGaussian E).real (A i) := by
    refine Finset.sum_sq_le_sum_mul_sum_of_sq_le_mul Finset.univ
      (fun i _ => mul_nonneg measureReal_nonneg (sq_nonneg _))
      (fun i _ => div_nonneg (sq_nonneg _) measureReal_nonneg) (fun i _ => ?_)
    have hp0 : 0 ≤ (stdGaussian E).real (A i) := measureReal_nonneg
    rcases eq_or_lt_of_le hp0 with h0 | h0
    · -- a cell of measure zero has first moment zero
      have hA0 : stdGaussian E (A i) = 0 := (measureReal_eq_zero_iff).mp h0.symm
      rw [setIntegral_measure_zero _ hA0, inner_zero_right]
      simp
    · have habs := abs_real_inner_le_norm (c i) (∫ z in A i, z ∂(stdGaussian E))
      have hsq : ⟪c i, ∫ z in A i, z ∂(stdGaussian E)⟫_ℝ ^ 2
          ≤ (‖c i‖ * ‖∫ z in A i, z ∂(stdGaussian E)‖) ^ 2 := by
        rw [← sq_abs]
        exact pow_le_pow_left₀ (abs_nonneg _) habs 2
      have e : (stdGaussian E).real (A i) * ‖c i‖ ^ 2
          * (‖∫ z in A i, z ∂(stdGaussian E)‖ ^ 2 / (stdGaussian E).real (A i))
          = (‖c i‖ * ‖∫ z in A i, z ∂(stdGaussian E)‖) ^ 2 := by
        field_simp
      rw [e]
      exact hsq
  have hf : 0 ≤ ∑ i, (stdGaussian E).real (A i) * ‖c i‖ ^ 2 :=
    Finset.sum_nonneg fun i _ => mul_nonneg measureReal_nonneg (sq_nonneg _)
  exact hCS.trans (mul_le_mul_of_nonneg_left hconv hf)

end FirstPass

end
