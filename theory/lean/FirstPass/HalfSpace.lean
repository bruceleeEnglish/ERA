/-
Half-spaces have the longest first moment.

If `Y` is a standard normal random variable on a probability space `(Ω, μ)` and `A` is a
measurable set with `μ A = P(Z > a)`, then `∫_A Y dμ ≤ φ(a) = ∫_{Y > a} Y dμ` (bathtub
principle).  Consequently, for a probability measure on a real inner product space all of whose
unit one-dimensional marginals are standard normal (e.g. the standard Gaussian measure),
`‖∫_A z dμ‖ ≤ φ(a)` whenever `μ A = P(Z > a)`.
-/
import Mathlib
import FirstPass.Gaussian

noncomputable section

namespace FirstPass

open MeasureTheory ProbabilityTheory Filter Set
open scoped Topology

/-! ### The standard normal density -/

/-- Mathlib's Gaussian density with mean `0` and variance `1` is `phi`. -/
theorem gaussianPDFReal_zero_one (x : ℝ) : gaussianPDFReal 0 1 x = phi x := by
  simp [gaussianPDFReal, phi, div_eq_inv_mul]

/-- `-φ` is an antiderivative of `s ↦ s φ(s)`. -/
theorem hasDerivAt_neg_phi (x : ℝ) : HasDerivAt (fun t => -phi t) (x * phi x) x := by
  have h1 : HasDerivAt (fun t : ℝ => -t ^ 2 / 2) (-x) x := by
    have h := ((hasDerivAt_pow 2 x).neg).div_const 2
    convert h using 1
    simp only [Nat.cast_ofNat, Nat.add_one_sub_one, pow_one]
    ring
  have h2 := (h1.exp.div_const (√(2 * Real.pi))).neg
  unfold phi
  convert h2 using 1
  ring

/-- `φ` vanishes at `+∞`. -/
theorem tendsto_neg_phi_atTop : Tendsto (fun t => -phi t) atTop (𝓝 0) := by
  have h0 : Tendsto (fun t : ℝ => t ^ 2) atTop atTop := tendsto_pow_atTop two_ne_zero
  have h1 : Tendsto (fun t : ℝ => -t ^ 2 / 2) atTop atBot :=
    (tendsto_neg_atTop_atBot.comp h0).atBot_div_const two_pos
  have h2 := ((Real.tendsto_exp_atBot.comp h1).div_const (√(2 * Real.pi))).neg
  simpa [phi, Function.comp_def] using h2

/-- `s ↦ s φ(s)` is Lebesgue integrable. -/
theorem integrable_mul_phi : Integrable (fun x : ℝ => x * phi x) := by
  have h := (integrable_mul_exp_neg_mul_sq (b := 1 / 2) (by norm_num)).div_const (√(2 * Real.pi))
  refine h.congr (ae_of_all _ fun x => ?_)
  simp only [phi]
  ring_nf

/-- `∫_{(a,∞)} s dN(0,1)(s) = φ(a)`. -/
theorem integral_Ioi_gaussianReal (a : ℝ) :
    ∫ s in Set.Ioi a, s ∂(gaussianReal 0 1) = phi a := by
  rw [gaussianReal_of_var_ne_zero 0 one_ne_zero,
    setIntegral_withDensity_eq_setIntegral_toReal_smul (measurable_gaussianPDF 0 1)
      (ae_of_all _ fun _ => gaussianPDF_lt_top) _ measurableSet_Ioi]
  have h : ∀ x : ℝ, (gaussianPDF 0 1 x).toReal • x = x * phi x := by
    intro x
    rw [toReal_gaussianPDF, gaussianPDFReal_zero_one, smul_eq_mul, mul_comm]
  simp_rw [h]
  have key := integral_Ioi_of_hasDerivAt_of_tendsto' (a := a) (f := fun t => -phi t)
    (f' := fun x => x * phi x) (m := 0) (fun x _ => hasDerivAt_neg_phi x)
    integrable_mul_phi.integrableOn tendsto_neg_phi_atTop
  simpa using key

/-! ### The bathtub lemma -/

/-- Bathtub lemma for a standard normal variable: among the events of probability `P(Z > a)`,
the half-line event `{Y > a}` maximizes `∫_A Y dμ`, and the maximum is `φ(a)`. -/
theorem setIntegral_le_phi {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω}
    [IsProbabilityMeasure μ] {Y : Ω → ℝ} (hY : Measurable Y)
    (hlaw : μ.map Y = gaussianReal 0 1) {A : Set Ω} (hA : MeasurableSet A) {a : ℝ}
    (hp : μ A = gaussianReal 0 1 (Set.Ioi a)) :
    ∫ ω in A, Y ω ∂μ ≤ phi a := by
  -- the half-space `H = {Y > a}`
  obtain ⟨H, hHdef⟩ : ∃ H : Set Ω, H = Y ⁻¹' Set.Ioi a := ⟨_, rfl⟩
  have hH : MeasurableSet H := hHdef ▸ hY measurableSet_Ioi
  have hmemH : ∀ ω, ω ∈ H ↔ a < Y ω := fun ω => by rw [hHdef]; rfl
  have hμH : μ H = μ A := by
    rw [hp, ← hlaw, Measure.map_apply hY measurableSet_Ioi, hHdef]
  -- `Y` is integrable
  have hYint : Integrable Y μ := by
    have h : Integrable (fun x : ℝ => x) (μ.map Y) := by
      rw [hlaw]
      exact memLp_one_iff_integrable.1 (memLp_id_gaussianReal 1)
    exact (integrable_map_measure (by fun_prop) hY.aemeasurable).1 h
  -- the first moment of `Y` on `H` is `φ(a)`
  have hHint : ∫ ω in H, Y ω ∂μ = phi a := by
    rw [← integral_Ioi_gaussianReal a, ← hlaw,
      setIntegral_map measurableSet_Ioi (by fun_prop) hY.aemeasurable, hHdef]
  -- bathtub: `1_A (Y - a) ≤ 1_H (Y - a)` pointwise
  have hg : Integrable (fun ω => Y ω - a) μ := hYint.sub (integrable_const a)
  have key : ∫ ω in A, (Y ω - a) ∂μ ≤ ∫ ω in H, (Y ω - a) ∂μ := by
    rw [← integral_indicator hA, ← integral_indicator hH]
    refine integral_mono (hg.indicator hA) (hg.indicator hH) fun ω => ?_
    by_cases hωH : ω ∈ H
    · have hpos : 0 ≤ Y ω - a := sub_nonneg.2 ((hmemH ω).1 hωH).le
      by_cases hωA : ω ∈ A <;> simp [Set.indicator, hωH, hωA, hpos]
    · have hneg : Y ω - a ≤ 0 := sub_nonpos.2 (not_lt.1 fun h => hωH ((hmemH ω).2 h))
      by_cases hωA : ω ∈ A <;> simp [Set.indicator, hωH, hωA, hneg]
  -- the constants cancel because `μ A = μ H`
  rw [integral_sub hYint.integrableOn (integrable_const a),
    integral_sub hYint.integrableOn (integrable_const a), setIntegral_const, setIntegral_const,
    smul_eq_mul, smul_eq_mul] at key
  have hreal : μ.real A = μ.real H := by simp [Measure.real, hμH]
  rw [hreal, hHint] at key
  linarith

/-! ### The centroid version -/

/-- Centroid version in an inner product space: if every unit one-dimensional marginal of `μ` is
standard normal and `μ A = P(Z > a)`, then the (unnormalized) centroid of `A` has norm at most
`φ(a)`. -/
theorem norm_setIntegral_le_phi {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [MeasurableSpace E] [BorelSpace E] [CompleteSpace E] [SecondCountableTopology E]
    {μ : Measure E} [IsProbabilityMeasure μ] (hint : Integrable (fun z : E => z) μ)
    (hlaw : ∀ θ : E, ‖θ‖ = 1 → μ.map (fun z => inner ℝ θ z) = gaussianReal 0 1)
    {A : Set E} (hA : MeasurableSet A) {a : ℝ} (hp : μ A = gaussianReal 0 1 (Set.Ioi a)) :
    ‖∫ z in A, z ∂μ‖ ≤ phi a := by
  obtain ⟨v, hv⟩ : ∃ v : E, v = ∫ z in A, z ∂μ := ⟨_, rfl⟩
  rw [← hv]
  by_cases hv0 : v = 0
  · rw [hv0, norm_zero]
    exact (phi_pos a).le
  · have hnorm : ‖v‖ ≠ 0 := norm_ne_zero_iff.2 hv0
    obtain ⟨θ, hθ⟩ : ∃ θ : E, θ = ‖v‖⁻¹ • v := ⟨_, rfl⟩
    have hθ1 : ‖θ‖ = 1 := by
      rw [hθ, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hnorm]
    have h1 : inner ℝ θ v = ‖v‖ := by
      rw [hθ, real_inner_smul_left, real_inner_self_eq_norm_sq, pow_two, ← mul_assoc,
        inv_mul_cancel₀ hnorm, one_mul]
    have h2 : inner ℝ θ v = ∫ z in A, inner ℝ θ z ∂μ := by
      rw [hv, integral_inner hint.integrableOn θ]
    rw [← h1, h2]
    exact setIntegral_le_phi (continuous_const.inner continuous_id).measurable (hlaw θ hθ1) hA hp

/-! ### The standard Gaussian measure -/

/-- Every unit one-dimensional marginal of the standard Gaussian measure is standard normal. -/
theorem stdGaussian_map_inner {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E] (θ : E) (hθ : ‖θ‖ = 1) :
    (stdGaussian E).map (fun z => inner ℝ θ z) = gaussianReal 0 1 := by
  have h := IsGaussian.map_eq_gaussianReal (μ := stdGaussian E) (innerSL ℝ θ)
  rw [integral_strongDual_stdGaussian, variance_dual_stdGaussian, innerSL_apply_norm, hθ] at h
  simpa using h

/-- Half-space lemma for the standard Gaussian measure. -/
theorem norm_setIntegral_stdGaussian_le {E : Type*} [NormedAddCommGroup E]
    [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] [MeasurableSpace E] [BorelSpace E]
    {A : Set E} (hA : MeasurableSet A) {a : ℝ}
    (hp : stdGaussian E A = gaussianReal 0 1 (Set.Ioi a)) :
    ‖∫ z in A, z ∂(stdGaussian E)‖ ≤ phi a :=
  norm_setIntegral_le_phi IsGaussian.integrable_fun_id stdGaussian_map_inner hA hp

end FirstPass

end
