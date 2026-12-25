/-
Corollaries 4.5, 4.6 and 5.1 of the paper.

Correspondence with the paper
* `sum_sq_div_sub`, `sq_sum_div_le`, `sum_sq_div_eq_iff`   Corollary 4.5(a): `F ≥ 1`, with equality iff
                                                          all energy densities are equal
* `uniform_variance`                                      the variance of the uniform one-bit first pass
* `uniform_isStaircase_iff`                               Corollary 4.5(b)
* `sum_scale_le`, `uniform_ratio`                         Corollary 4.5(c)
* `budget_lt_of_subbit`, `subbit_le_global`               Corollary 4.6
* `sqrt_div_le_iff`, `lt_sqrt_div_iff`, `sketch_interval` Corollary 5.1
-/
import FirstPass.Allocation

noncomputable section

namespace FirstPass

section Segments

variable {S : Type*} [Fintype S]

/-! ### Corollary 4.5(a) -/

/-- `Σ w²/d − W²/D = Σ d (w/d − W/D)²`. -/
theorem sum_sq_div_sub [Nonempty S] (w : S → ℝ) {d : S → ℝ} (hd : ∀ s, 0 < d s) :
    ∑ s, w s ^ 2 / d s - (∑ s, w s) ^ 2 / ∑ s, d s
      = ∑ s, d s * (w s / d s - (∑ t, w t) / ∑ t, d t) ^ 2 := by
  have hD : 0 < ∑ t, d t := Finset.sum_pos (fun s _ => hd s) Finset.univ_nonempty
  have hD' : (∑ t, d t) ≠ 0 := hD.ne'
  have term : ∀ s, d s * (w s / d s - (∑ t, w t) / ∑ t, d t) ^ 2
      = w s ^ 2 / d s - 2 * ((∑ t, w t) / ∑ t, d t) * w s
        + ((∑ t, w t) / ∑ t, d t) ^ 2 * d s := by
    intro s
    have hds : d s ≠ 0 := (hd s).ne'
    field_simp
    ring
  rw [Finset.sum_congr rfl fun s _ => term s, Finset.sum_add_distrib, Finset.sum_sub_distrib,
    ← Finset.mul_sum, ← Finset.mul_sum]
  field_simp
  ring

/-- Corollary 4.5(a): `W² / D ≤ Σ w²/d`, that is `F ≥ 1`. -/
theorem sq_sum_div_le [Nonempty S] (w : S → ℝ) {d : S → ℝ} (hd : ∀ s, 0 < d s) :
    (∑ s, w s) ^ 2 / ∑ s, d s ≤ ∑ s, w s ^ 2 / d s := by
  have h := sum_sq_div_sub w hd
  have h0 : 0 ≤ ∑ s, d s * (w s / d s - (∑ t, w t) / ∑ t, d t) ^ 2 :=
    Finset.sum_nonneg fun s _ => mul_nonneg (hd s).le (sq_nonneg _)
  linarith

/-- Corollary 4.5(a), equality case: `F = 1` iff all energy densities are equal. -/
theorem sum_sq_div_eq_iff [Nonempty S] (w : S → ℝ) {d : S → ℝ} (hd : ∀ s, 0 < d s) :
    ∑ s, w s ^ 2 / d s = (∑ s, w s) ^ 2 / ∑ s, d s
      ↔ ∀ s, w s / d s = (∑ t, w t) / ∑ t, d t := by
  rw [← sub_eq_zero, sum_sq_div_sub w hd,
    Finset.sum_eq_zero_iff_of_nonneg fun s _ => mul_nonneg (hd s).le (sq_nonneg _)]
  constructor
  · intro h s
    have h1 := h s (Finset.mem_univ s)
    have h2 : (w s / d s - (∑ t, w t) / ∑ t, d t) ^ 2 = 0 := by
      rcases mul_eq_zero.mp h1 with h3 | h3
      · exact absurd h3 (hd s).ne'
      · exact h3
    exact sub_eq_zero.mp ((pow_eq_zero_iff two_ne_zero).mp h2)
  · intro h s _
    rw [h s, sub_self]
    simp

/-- The variance of the uniform one-bit first pass. -/
theorem uniform_variance (m : Menu) (w d : S → ℝ) :
    V (fun _ => m) w d (fun _ => .planes 1) = m.κ 1 * ∑ s, w s ^ 2 / d s := by
  unfold V
  simp only [Rate.K]
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun s _ => mul_comm _ _

/-! ### Corollary 4.5(b) -/

/-- Corollary 4.5(b): the uniform one-bit first pass is of the form `ρ(λ)` iff
`δ_s² γ₂ < δ_t² γ₁` for all segments `s, t`, that is, iff
`max δ² / min δ² < γ₁ / γ₂ = θ₂ / θ₁`. -/
theorem uniform_isStaircase_iff [Nonempty S] (m : Menu) (hB : 2 ≤ m.B) (hγ2 : 0 ≤ m.γ 2)
    (δ : S → ℝ) :
    (∃ lam, 0 < lam ∧ ∀ s, IsStaircase m (δ s) lam (.planes 1))
      ↔ ∀ s t, δ s ^ 2 * m.γ 2 < δ t ^ 2 * m.γ 1 := by
  have h1B : 1 < m.B := hB
  constructor
  · rintro ⟨lam, _, h⟩ s t
    have hs := (isStaircase_planes _ _ _ _).mp (h s)
    have ht := (isStaircase_planes _ _ _ _).mp (h t)
    exact lt_of_lt_of_le (hs.2.2.2 h1B) ht.2.2.1
  · intro h
    obtain ⟨t₀, -, hmin⟩ := Finset.exists_min_image Finset.univ
      (fun t => δ t ^ 2 * m.γ 1) Finset.univ_nonempty
    refine ⟨δ t₀ ^ 2 * m.γ 1, ?_, fun s => ?_⟩
    · exact lt_of_le_of_lt (mul_nonneg (sq_nonneg _) hγ2) (h t₀ t₀)
    · exact (isStaircase_planes _ _ _ _).mpr
        ⟨le_rfl, h1B.le, hmin s (Finset.mem_univ s), fun _ => h s t₀⟩

/-! ### Corollary 4.5(c) -/

/-- `W = Σ 2 a_s b_s ≤ 2 ‖a‖ ‖b‖ = w_g` (Cauchy–Schwarz). -/
theorem sum_scale_le (a b : S → ℝ) :
    ∑ s, 2 * a s * b s ≤ 2 * √(∑ s, a s ^ 2) * √(∑ s, b s ^ 2) := by
  have h := Real.sum_mul_le_sqrt_mul_sqrt Finset.univ a b
  have e : ∑ s, 2 * a s * b s = 2 * ∑ s, a s * b s := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun s _ => by ring
  rw [e]
  nlinarith

/-- Corollary 4.5(c): the ratio of the uniform one-bit first pass to one rotation of all
dimensions is `F (W / w_g)²`. -/
theorem uniform_ratio {κ₁ Q W D wg : ℝ} (hκ : κ₁ ≠ 0) (hW : W ≠ 0) (hD : D ≠ 0) (hwg : wg ≠ 0) :
    κ₁ * Q / (κ₁ * wg ^ 2 / D) = D * Q / W ^ 2 * (W / wg) ^ 2 := by
  field_simp

/-! ### Corollary 4.6 -/

/-- In the sub-bit regime the budget is below `ρ₀ D`. -/
theorem budget_lt_of_subbit [Nonempty S] {w d : S → ℝ} (hw : ∀ s, 0 < w s) (hd : ∀ s, 0 < d s)
    {ρ₀ Rb : ℝ} (hreg : ∀ s, w s / d s * Rb < ρ₀ * ∑ t, w t) :
    Rb < ρ₀ * ∑ s, d s := by
  have hW : 0 < ∑ t, w t := Finset.sum_pos (fun s _ => hw s) Finset.univ_nonempty
  have hterm : ∀ s, w s * Rb < ρ₀ * (∑ t, w t) * d s := by
    intro s
    have h1 := mul_lt_mul_of_pos_right (hreg s) (hd s)
    have e : w s / d s * Rb * d s = w s * Rb := by
      have := (hd s).ne'
      field_simp
    linarith
  have hsum : ∑ s, w s * Rb < ∑ s, ρ₀ * (∑ t, w t) * d s :=
    Finset.sum_lt_sum_of_nonempty Finset.univ_nonempty fun s _ => hterm s
  rw [← Finset.sum_mul, ← Finset.mul_sum] at hsum
  -- hsum : W * Rb < ρ₀ * W * D
  by_contra hcon
  have h2 := mul_le_mul_of_nonneg_left (not_lt.mp hcon) hW.le
  nlinarith

/-- Corollary 4.6: in the sub-bit regime the optimal segmented allocation is at least as good
as one rotation of all dimensions read through the same sub-bit code. -/
theorem subbit_le_global [Nonempty S] (m : Menu) {w d : S → ℝ} (hw : ∀ s, 0 < w s)
    (hd : ∀ s, 0 < d s) {Rb wg : ℝ} (hR : 0 < Rb)
    (hreg : ∀ s, w s / d s * Rb < m.ρ₀ * ∑ t, w t) (hwg : ∑ s, w s ≤ wg) :
    m.c * (∑ s, w s) ^ 2 / Rb - ∑ s, w s ^ 2 / d s
      ≤ wg ^ 2 * (m.c / Rb - 1 / ∑ s, d s) := by
  have hW : 0 < ∑ t, w t := Finset.sum_pos (fun s _ => hw s) Finset.univ_nonempty
  have hD : 0 < ∑ t, d t := Finset.sum_pos (fun s _ => hd s) Finset.univ_nonempty
  have hRD : Rb < m.ρ₀ * ∑ s, d s := budget_lt_of_subbit hw hd hreg
  have h1 := sq_sum_div_le w hd
  -- the common factor is non-negative
  have hfac : 0 ≤ m.c / Rb - 1 / ∑ s, d s := by
    have hcD : Rb < m.c * ∑ s, d s := by
      have := mul_lt_mul_of_pos_right m.ρ₀_lt_c hD
      linarith
    rw [sub_nonneg, div_le_div_iff₀ hD hR]
    linarith
  have hsq : (∑ s, w s) ^ 2 ≤ wg ^ 2 := pow_le_pow_left₀ hW.le hwg 2
  have h2 := mul_le_mul_of_nonneg_right hsq hfac
  have e : m.c * (∑ s, w s) ^ 2 / Rb - (∑ s, w s) ^ 2 / ∑ s, d s
      = (∑ s, w s) ^ 2 * (m.c / Rb - 1 / ∑ s, d s) := by
    ring
  linarith

end Segments

/-! ### Corollary 5.1 -/

theorem mul_sqrt_div {δ₀ cT lam : ℝ} (hδ : 0 < δ₀) :
    δ₀ * √(cT / lam) = √(δ₀ ^ 2 * (cT / lam)) := by
  rw [Real.sqrt_mul (sq_nonneg δ₀), Real.sqrt_sq hδ.le]

/-- `√(c_T θ) ≤ M / (d₀ W_T / w₀)` iff the plane with gain `γ = 1 / θ` is worth its bits;
here `M / (d₀ W_T / w₀) = δ₀ √(c_T / λ)`. -/
theorem sqrt_div_le_iff {δ₀ cT lam γ : ℝ} (hδ : 0 < δ₀) (hc : 0 < cT) (hl : 0 < lam)
    (hγ : 0 < γ) : √(cT / γ) ≤ δ₀ * √(cT / lam) ↔ lam ≤ δ₀ ^ 2 * γ := by
  rw [mul_sqrt_div hδ, Real.sqrt_le_sqrt_iff (by positivity), show δ₀ ^ 2 * (cT / lam)
    = δ₀ ^ 2 * cT / lam by ring, div_le_div_iff₀ hγ hl]
  constructor
  · intro h
    have : cT * (δ₀ ^ 2 * γ - lam) ≥ 0 := by nlinarith
    by_contra hcon
    have : δ₀ ^ 2 * γ - lam < 0 := by linarith [not_le.mp hcon]
    nlinarith
  · intro h
    nlinarith [mul_le_mul_of_nonneg_left h hc.le]

theorem lt_sqrt_div_iff {δ₀ cT lam γ : ℝ} (hδ : 0 < δ₀) (hc : 0 < cT) (hl : 0 < lam)
    (hγ : 0 < γ) : δ₀ * √(cT / lam) < √(cT / γ) ↔ δ₀ ^ 2 * γ < lam := by
  rw [← not_le, sqrt_div_le_iff hδ hc hl hγ, not_le]

/-- Corollary 5.1: with `x = M / (d₀ W_T / w₀) = δ₀ √(c_T / λ)`, the lead is read at `L` planes
iff `√(c_T θ_L) ≤ x < √(c_T θ_{L+1})`, where `θ_L = 1 / γ_L`.  Index 0 is the leading segment
(index 1 in the paper). -/
theorem sketch_interval (m₀ : Menu) {δ₀ cT lam : ℝ} (hδ : 0 < δ₀) (hc : 0 < cT) (hl : 0 < lam)
    {L : ℕ} (hL1 : 1 ≤ L) (hLB : L ≤ m₀.B) (hγpos : ∀ k, 1 ≤ k → k ≤ m₀.B → 0 < m₀.γ k) :
    IsStaircase m₀ δ₀ lam (.planes L) ↔
      √(cT / m₀.γ L) ≤ δ₀ * √(cT / lam) ∧
        (L < m₀.B → δ₀ * √(cT / lam) < √(cT / m₀.γ (L + 1))) := by
  rw [isStaircase_planes, sqrt_div_le_iff hδ hc hl (hγpos L hL1 hLB)]
  constructor
  · rintro ⟨_, _, h1, h2⟩
    exact ⟨h1, fun hlt =>
      (lt_sqrt_div_iff hδ hc hl (hγpos (L + 1) (Nat.le_add_left 1 L) hlt)).mpr (h2 hlt)⟩
  · rintro ⟨h1, h2⟩
    exact ⟨hL1, hLB, h1, fun hlt =>
      (lt_sqrt_div_iff hδ hc hl (hγpos (L + 1) (Nat.le_add_left 1 L) hlt)).mp (h2 hlt)⟩

end FirstPass

end
