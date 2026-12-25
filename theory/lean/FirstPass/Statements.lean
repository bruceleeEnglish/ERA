/-
Short steps that complete five statements of the paper.

Compiles with the pinned versions of Lean and Mathlib; see README.md and Audit.lean.

Correspondence with the paper
* `subbit_bits`, `subbit_optimal`   Corollary 4.4: the allocation reads exactly `R` bits, and no
                                    allocation that reads at most `R` bits has a smaller variance
* `sum_scale_eq`                    Corollary 4.5(c): `W = w_g` for proportional energy profiles, so
                                    the ratio of `uniform_ratio` is `F`
* `tail_price`, `sketch_iff`        Corollary 5.1 with the price eliminated: the tail is read at `M`
                                    bits iff `λ = c_T W_T² / M²`
* `zeff_ge`                         Proposition 5.2: `z_eff² ≥ min z_j²`
* `centroid_eq_iff`                 the equality case of (13) in Proposition 5.4
-/
import FirstPass.Corollaries
import FirstPass.Converse

noncomputable section

namespace FirstPass

/-! ### Corollary 4.4 -/

section Segments

variable {S : Type*} [Fintype S] [Nonempty S]

/-- The allocation `r_s = R w_s / W` reads exactly `R` bits. -/
theorem subbit_bits {w d : S → ℝ} (hw : ∀ s, 0 < w s) (hd : ∀ s, 0 < d s) {Rb : ℝ} :
    R d (fun s => .sub (w s / d s * Rb / ∑ t, w t)) = Rb := by
  have hW : 0 < ∑ t, w t := Finset.sum_pos (fun s _ => hw s) Finset.univ_nonempty
  unfold R
  simp only [Rate.val]
  have e : ∀ s, d s * (w s / d s * Rb / ∑ t, w t) = w s * (Rb / ∑ t, w t) := by
    intro s
    have := (hd s).ne'
    field_simp
  rw [Finset.sum_congr rfl fun s _ => e s, ← Finset.sum_mul]
  field_simp

/-- Corollary 4.4: in the sub-bit regime, `c W² / R - Σ w_s² / d_s` is the least variance among
all allocations that read at most `R` bits. -/
theorem subbit_optimal (m : Menu) {w d : S → ℝ} (hw : ∀ s, 0 < w s) (hd : ∀ s, 0 < d s)
    {Rb : ℝ} (hR : 0 < Rb) (hreg : ∀ s, w s / d s * Rb < m.ρ₀ * ∑ t, w t)
    {r : S → Rate} (hr : ∀ s, (r s).Valid m) (hb : R d r ≤ Rb) :
    m.c * (∑ t, w t) ^ 2 / Rb - ∑ s, w s ^ 2 / d s ≤ V (fun _ => m) w d r := by
  have hW : 0 < ∑ t, w t := Finset.sum_pos (fun s _ => hw s) Finset.univ_nonempty
  rw [← subbit_variance m hw hd hR]
  refine staircase_optimal (fun _ => m) hw hd (lam := m.c * (∑ t, w t) ^ 2 / Rb ^ 2)
    (by have := m.c_pos; positivity)
    (fun s => isStaircase_subbit m (div_pos (hw s) (hd s)) hW hR (hreg s)) hr ?_
  rw [subbit_bits hw hd]
  exact hb

end Segments

/-! ### Corollary 4.5(c) -/

/-- Equality in `sum_scale_le` for proportional energy profiles. -/
theorem sum_scale_eq {S : Type*} [Fintype S] (a b : S → ℝ) (t : ℝ) (ht : 0 ≤ t)
    (hp : ∀ s, b s = t * a s) :
    ∑ s, 2 * a s * b s = 2 * √(∑ s, a s ^ 2) * √(∑ s, b s ^ 2) := by
  have h1 : ∑ s, 2 * a s * b s = 2 * t * ∑ s, a s ^ 2 := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun s _ => by rw [hp s]; ring
  have h2 : ∑ s, b s ^ 2 = t ^ 2 * ∑ s, a s ^ 2 := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun s _ => by rw [hp s]; ring
  have h0 : 0 ≤ ∑ s, a s ^ 2 := Finset.sum_nonneg fun s _ => sq_nonneg _
  rw [h1, h2, Real.sqrt_mul (sq_nonneg t), Real.sqrt_sq ht]
  have := Real.mul_self_sqrt h0
  nlinarith

/-! ### Corollary 5.1 -/

/-- The sub-bit branch reads the tail (scale `W_T`) at `M` bits iff `λ = c_T W_T² / M²`. -/
theorem tail_price {cT WT M lam : ℝ} (hc : 0 < cT) (hW : 0 < WT) (hM : 0 < M) (hl : 0 < lam) :
    WT * √(cT / lam) = M ↔ lam = cT * WT ^ 2 / M ^ 2 := by
  constructor
  · intro h
    have h2 : WT ^ 2 * (cT / lam) = M ^ 2 := by
      rw [← h, mul_pow, Real.sq_sqrt (by positivity)]
    rw [← h2]
    field_simp
  · intro h
    have e : cT / lam = (M / WT) ^ 2 := by
      rw [h]
      field_simp
    rw [e, Real.sqrt_sq (by positivity)]
    field_simp

/-- Corollary 5.1 as printed: some price `λ` reads the lead at `L` planes and the tail at
`M < ρ₀ D_T` bits iff `√(c_T θ_L) ≤ M / (d₁ W_T / w₁) < √(c_T θ_{L+1})`. -/
theorem sketch_iff (lead tail : Menu) {d1 w1 DT WT M : ℝ} (hd : 0 < d1) (hw : 0 < w1)
    (hDT : 0 < DT) (hWT : 0 < WT) (hM : 0 < M) (hMlt : M < tail.ρ₀ * DT) {L : ℕ} (hL1 : 1 ≤ L)
    (hLB : L ≤ lead.B) (hγ : ∀ k, 1 ≤ k → k ≤ lead.B → 0 < lead.γ k) :
    (∃ lam, 0 < lam ∧ IsStaircase lead (w1 / d1) lam (.planes L) ∧
        IsStaircase tail (WT / DT) lam (.sub (M / DT)))
      ↔ √(tail.c / lead.γ L) ≤ M / (d1 * WT / w1) ∧
        (L < lead.B → M / (d1 * WT / w1) < √(tail.c / lead.γ (L + 1))) := by
  have hc : 0 < tail.c := tail.c_pos
  have hx : ∀ lam, 0 < lam → WT * √(tail.c / lam) = M →
      w1 / d1 * √(tail.c / lam) = M / (d1 * WT / w1) := by
    intro lam _ h
    rw [← h]
    field_simp
  constructor
  · rintro ⟨lam, hl, h1, h2⟩
    rcases (isStaircase_sub _ _ _ _).mp h2 with ⟨_, h3⟩ | ⟨_, _, h3⟩
    · have h4 : WT * √(tail.c / lam) = M := by
        have : M = DT * (WT / DT * √(tail.c / lam)) := by
          rw [← h3]
          field_simp
        rw [this]
        field_simp
      have h5 := (sketch_interval lead (div_pos hw hd) hc hl hL1 hLB hγ).mp h1
      rw [hx lam hl h4] at h5
      exact h5
    · exfalso
      have : M = tail.ρ₀ * DT := by
        rw [← h3]
        field_simp
      linarith
  · intro h
    have hl : 0 < tail.c * WT ^ 2 / M ^ 2 := by positivity
    have h4 := (tail_price hc hWT hM hl).mpr rfl
    refine ⟨_, hl, ?_, ?_⟩
    · apply (sketch_interval lead (div_pos hw hd) hc hl hL1 hLB hγ).mpr
      rw [hx _ hl h4]
      exact h
    · have h6 := isStaircase_subbit tail (δ := WT / DT) (W := WT) (Rb := M)
        (div_pos hWT hDT) hWT hM (by
          have : WT / DT * M < WT / DT * (tail.ρ₀ * DT) :=
            mul_lt_mul_of_pos_left hMlt (div_pos hWT hDT)
          have e : WT / DT * (tail.ρ₀ * DT) = tail.ρ₀ * WT := by field_simp
          linarith)
      have e : WT / DT * M / WT = M / DT := by field_simp
      rw [e] at h6
      exact h6

/-! ### Proposition 5.2 -/

/-- `z_eff² = Σ z_j² a_j / Σ a_j` with `a_j = w_j² ε_j²` is a weighted mean of the `z_j²`, so it is
at least every lower bound of them. -/
theorem zeff_ge {ι : Type*} (s : Finset ι) (z a : ι → ℝ) (ha : ∀ i ∈ s, 0 ≤ a i)
    (hpos : 0 < ∑ i ∈ s, a i) {b : ℝ} (hb : ∀ i ∈ s, b ≤ z i ^ 2) :
    b ≤ (∑ i ∈ s, z i ^ 2 * a i) / ∑ i ∈ s, a i := by
  rw [le_div_iff₀ hpos, Finset.mul_sum]
  exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_right (hb i hi) (ha i hi)

/-! ### Proposition 5.4 -/

open scoped InnerProductSpace

/-- Equality in `centroid_bound` iff, for one `a > 0`, `c_i = a μ_i` whenever `p_i > 0`. -/
theorem centroid_eq_iff {ι E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (s : Finset ι) (p : ι → ℝ) (c μ : ι → E) (hp : ∀ i ∈ s, 0 ≤ p i)
    (hX : 0 < ∑ i ∈ s, p i * ⟪c i, μ i⟫_ℝ) :
    (∑ i ∈ s, p i * ⟪c i, μ i⟫_ℝ) ^ 2 = (∑ i ∈ s, p i * ‖c i‖ ^ 2) * ∑ i ∈ s, p i * ‖μ i‖ ^ 2
      ↔ ∃ a : ℝ, 0 < a ∧ ∀ i ∈ s, 0 < p i → c i = a • μ i := by
  have hexp : ∀ a : ℝ, ∑ i ∈ s, p i * ‖c i - a • μ i‖ ^ 2
      = (∑ i ∈ s, p i * ‖c i‖ ^ 2) - 2 * a * (∑ i ∈ s, p i * ⟪c i, μ i⟫_ℝ)
        + a ^ 2 * ∑ i ∈ s, p i * ‖μ i‖ ^ 2 := by
    intro a
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [norm_sub_sq_real, inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]
    ring
  have hle := centroid_bound s p c μ hp
  have hB0 : 0 ≤ ∑ i ∈ s, p i * ‖μ i‖ ^ 2 :=
    Finset.sum_nonneg fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)
  have hB : 0 < ∑ i ∈ s, p i * ‖μ i‖ ^ 2 := by
    rcases hB0.lt_or_eq with h | h
    · exact h
    · exfalso
      rw [← h, mul_zero] at hle
      nlinarith
  constructor
  · intro h
    refine ⟨(∑ i ∈ s, p i * ⟪c i, μ i⟫_ℝ) / ∑ i ∈ s, p i * ‖μ i‖ ^ 2, div_pos hX hB, ?_⟩
    have hz : ∑ i ∈ s, p i * ‖c i - ((∑ i ∈ s, p i * ⟪c i, μ i⟫_ℝ)
        / ∑ i ∈ s, p i * ‖μ i‖ ^ 2) • μ i‖ ^ 2 = 0 := by
      rw [hexp]
      have hB' := hB.ne'
      field_simp
      linarith
    intro i hi hpi
    have h0 := (Finset.sum_eq_zero_iff_of_nonneg
      fun i hi => mul_nonneg (hp i hi) (sq_nonneg _)).mp hz i hi
    rcases mul_eq_zero.mp h0 with h1 | h1
    · exact absurd h1 hpi.ne'
    · exact sub_eq_zero.mp (norm_eq_zero.mp ((pow_eq_zero_iff two_ne_zero).mp h1))
  · rintro ⟨a, _, h⟩
    have hz : ∑ i ∈ s, p i * ‖c i - a • μ i‖ ^ 2 = 0 := by
      refine Finset.sum_eq_zero fun i hi => ?_
      rcases (hp i hi).lt_or_eq with h1 | h1
      · rw [h i hi h1]
        simp
      · rw [← h1]
        simp
    rw [hexp] at hz
    nlinarith [sq_nonneg (a * (∑ i ∈ s, p i * ‖μ i‖ ^ 2) - ∑ i ∈ s, p i * ⟪c i, μ i⟫_ℝ),
      mul_nonneg hB.le (le_of_eq hz.symm)]

end FirstPass

end
