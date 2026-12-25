/-
Lemma B of theory/README.md (the tangent inequality for `g(p) = I(p)² / p`), written directly
with the standard normal density `phi` and distribution function `Phi`
(definitions in `GaussianDefs.lean`).
-/
import Mathlib
import FirstPass.GaussianDefs

open MeasureTheory ProbabilityTheory Set Filter Topology

noncomputable section

namespace FirstPass

/-! ### Generic helpers -/

lemma monotoneOn_of_hasDerivAt {D : Set ℝ} (hD : Convex ℝ D) {f f' : ℝ → ℝ}
    (hf : ∀ x ∈ D, HasDerivAt f (f' x) x) (hf' : ∀ x ∈ D, 0 ≤ f' x) : MonotoneOn f D := by
  apply monotoneOn_of_deriv_nonneg hD
  · exact fun x hx => (hf x hx).continuousAt.continuousWithinAt
  · exact fun x hx => (hf x (interior_subset hx)).differentiableAt.differentiableWithinAt
  · intro x hx
    rw [(hf x (interior_subset hx)).deriv]
    exact hf' x (interior_subset hx)

lemma antitoneOn_of_hasDerivAt {D : Set ℝ} (hD : Convex ℝ D) {f f' : ℝ → ℝ}
    (hf : ∀ x ∈ D, HasDerivAt f (f' x) x) (hf' : ∀ x ∈ D, f' x ≤ 0) : AntitoneOn f D := by
  apply antitoneOn_of_deriv_nonpos hD
  · exact fun x hx => (hf x hx).continuousAt.continuousWithinAt
  · exact fun x hx => (hf x (interior_subset hx)).differentiableAt.differentiableWithinAt
  · intro x hx
    rw [(hf x (interior_subset hx)).deriv]
    exact hf' x (interior_subset hx)

/-- A function that is monotone on `(-∞, a]` and tends to `0` at `-∞` is non-negative there. -/
lemma nonneg_of_monotoneOn_of_tendsto {f : ℝ → ℝ} {a : ℝ} (hmono : MonotoneOn f (Iic a))
    (hlim : Tendsto f atBot (𝓝 0)) {t : ℝ} (ht : t ≤ a) : 0 ≤ f t := by
  refine le_of_tendsto hlim ?_
  filter_upwards [Iic_mem_atBot t] with s hs
  exact hmono (mem_Iic.2 (le_trans hs ht)) (mem_Iic.2 ht) hs

/-! ### The density `phi` -/

theorem phi_pos (t : ℝ) : 0 < phi t := by
  unfold phi
  positivity

theorem phi_neg (t : ℝ) : phi (-t) = phi t := by
  simp [phi]

theorem hasDerivAt_phi (t : ℝ) : HasDerivAt phi (-t * phi t) t := by
  have h1 : HasDerivAt (fun s : ℝ => -s ^ 2 / 2) (-t) t := by
    have h := ((hasDerivAt_pow 2 t).neg).div_const 2
    convert h using 1
    ring
  have h2 := h1.exp.div_const (√(2 * Real.pi))
  have h3 : phi = fun s : ℝ => Real.exp (-s ^ 2 / 2) / √(2 * Real.pi) := rfl
  rw [h3]
  convert h2 using 1
  ring

lemma continuous_phi : Continuous phi :=
  continuous_iff_continuousAt.2 fun t => (hasDerivAt_phi t).continuousAt

lemma phi_eq_gaussianPDFReal : phi = gaussianPDFReal 0 1 := by
  funext t
  simp [phi, gaussianPDFReal, div_eq_inv_mul]

lemma integrable_phi : Integrable phi := by
  rw [phi_eq_gaussianPDFReal]
  exact integrable_gaussianPDFReal 0 1

lemma tendsto_phi_atBot : Tendsto phi atBot (𝓝 0) := by
  have h1 : Tendsto (fun t : ℝ => -t ^ 2 / 2) atBot atBot := by
    have h2 : Tendsto (fun t : ℝ => t ^ 2) atBot atTop := by
      have : Tendsto (fun t : ℝ => t * t) atBot atTop := tendsto_id.atBot_mul_atBot₀ tendsto_id
      simpa [sq] using this
    have h3 : Tendsto (fun t : ℝ => t ^ 2 / 2) atBot atTop := h2.atTop_div_const two_pos
    have h4 := tendsto_neg_atTop_atBot.comp h3
    refine h4.congr fun t => ?_
    simp [neg_div]
  have h5 : Tendsto (fun t : ℝ => Real.exp (-t ^ 2 / 2)) atBot (𝓝 0) :=
    Real.tendsto_exp_atBot.comp h1
  have h6 := h5.div_const (√(2 * Real.pi))
  rw [zero_div] at h6
  exact h6

/-! ### The distribution function `Phi` -/

theorem Phi_eq_integral (t : ℝ) : Phi t = ∫ x in Set.Iic t, phi x := by
  rw [Phi, measureReal_def, gaussianReal_apply_eq_integral 0 one_ne_zero, phi_eq_gaussianPDFReal,
    ENNReal.toReal_ofReal]
  exact setIntegral_nonneg measurableSet_Iic fun x _ => gaussianPDFReal_nonneg 0 1 x

theorem hasDerivAt_Phi (t : ℝ) : HasDerivAt Phi (phi t) t := by
  have h : Phi = fun s => Phi (t - 1) + ∫ x in (t - 1)..s, phi x := by
    funext s
    rw [Phi_eq_integral, Phi_eq_integral,
      ← intervalIntegral.integral_Iic_sub_Iic integrable_phi.integrableOn
        integrable_phi.integrableOn]
    ring
  rw [h]
  exact ((continuous_phi.integral_hasStrictDerivAt (t - 1) t).hasDerivAt).const_add _

lemma continuous_Phi : Continuous Phi :=
  continuous_iff_continuousAt.2 fun t => (hasDerivAt_Phi t).continuousAt

lemma Phi_eq_cdf : Phi = cdf (gaussianReal 0 1) := by
  funext t
  rw [cdf_eq_real]
  rfl

lemma tendsto_Phi_atBot : Tendsto Phi atBot (𝓝 0) := by
  rw [Phi_eq_cdf]
  exact tendsto_cdf_atBot _

lemma tendsto_Phi_atTop : Tendsto Phi atTop (𝓝 1) := by
  rw [Phi_eq_cdf]
  exact tendsto_cdf_atTop _

lemma Phi_nonneg (t : ℝ) : 0 ≤ Phi t := measureReal_nonneg

lemma Phi_le_one (t : ℝ) : Phi t ≤ 1 := measureReal_le_one

theorem Phi_strictMono : StrictMono Phi := by
  apply strictMono_of_deriv_pos
  intro t
  rw [(hasDerivAt_Phi t).deriv]
  exact phi_pos t

theorem Phi_pos (t : ℝ) : 0 < Phi t :=
  lt_of_le_of_lt (Phi_nonneg (t - 1)) (Phi_strictMono (by linarith))

theorem Phi_lt_one (t : ℝ) : Phi t < 1 :=
  lt_of_lt_of_le (Phi_strictMono (by linarith : t < t + 1)) (Phi_le_one (t + 1))

theorem Phi_neg (t : ℝ) : Phi (-t) = 1 - Phi t := by
  have hd : ∀ s : ℝ, HasDerivAt (fun s => Phi (-s) + Phi s) 0 s := by
    intro s
    have h1 : HasDerivAt (fun s : ℝ => Phi (-s)) (phi (-s) * (-1)) s :=
      (hasDerivAt_Phi (-s)).comp s (hasDerivAt_neg s)
    have h2 := h1.add (hasDerivAt_Phi s)
    convert h2 using 1
    rw [phi_neg]
    ring
  have hconst : ∀ s : ℝ, Phi (-s) + Phi s = Phi (-t) + Phi t := fun s =>
    is_const_of_deriv_eq_zero (fun s => (hd s).differentiableAt) (fun s => (hd s).deriv) s t
  have hlim : Tendsto (fun s : ℝ => Phi (-s) + Phi s) atTop (𝓝 (0 + 1)) :=
    (tendsto_Phi_atBot.comp tendsto_neg_atTop_atBot).add tendsto_Phi_atTop
  have hlim' : Tendsto (fun s : ℝ => Phi (-s) + Phi s) atTop (𝓝 (Phi (-t) + Phi t)) := by
    simp only [hconst]
    exact tendsto_const_nhds
  have := tendsto_nhds_unique hlim hlim'
  linarith

theorem Phi_zero : Phi 0 = 1 / 2 := by
  have := Phi_neg 0
  rw [neg_zero] at this
  linarith

theorem exists_Phi_eq {p : ℝ} (hp0 : 0 < p) (hp1 : p < 1) : ∃ t, Phi t = p := by
  have h1 : ∃ a, Phi a ≤ p := by
    have := (tendsto_Phi_atBot.eventually (eventually_lt_nhds hp0)).exists
    obtain ⟨a, ha⟩ := this
    exact ⟨a, ha.le⟩
  have h2 : ∃ b, p ≤ Phi b := by
    have := (tendsto_Phi_atTop.eventually (eventually_gt_nhds hp1)).exists
    obtain ⟨b, hb⟩ := this
    exact ⟨b, hb.le⟩
  exact mem_range_of_exists_le_of_exists_ge continuous_Phi h1 h2

/-! ### (L3) `t Φ(t) + φ(t) > 0` -/

lemma hasDerivAt_k (t : ℝ) : HasDerivAt (fun s => s * Phi s + phi s) (Phi t) t := by
  have h := ((hasDerivAt_id' t).fun_mul (hasDerivAt_Phi t)).fun_add (hasDerivAt_phi t)
  convert h using 1
  ring

lemma k_nonneg_of_neg {t : ℝ} (ht : t < 0) : 0 ≤ t * Phi t + phi t := by
  have hd : ∀ x ∈ Iic t, HasDerivAt (fun s => phi s / (-s) - Phi s) (phi x / x ^ 2) x := by
    intro x hx
    have hx0 : x < 0 := lt_of_le_of_lt hx ht
    have hx' : x ≠ 0 := hx0.ne
    have hne : -x ≠ 0 := neg_ne_zero.2 hx'
    have h := ((hasDerivAt_phi x).fun_div (hasDerivAt_neg' x) hne).fun_sub (hasDerivAt_Phi x)
    convert h using 1
    field_simp
    ring
  have hmono : MonotoneOn (fun s => phi s / (-s) - Phi s) (Iic t) :=
    monotoneOn_of_hasDerivAt (convex_Iic t) hd
      (fun x _ => div_nonneg (phi_pos x).le (sq_nonneg x))
  have hlim : Tendsto (fun s => phi s / (-s) - Phi s) atBot (𝓝 0) := by
    have h1 : Tendsto (fun s : ℝ => (-s)⁻¹) atBot (𝓝 0) :=
      tendsto_inv_atTop_zero.comp tendsto_neg_atBot_atTop
    have h2 := (tendsto_phi_atBot.mul h1).sub tendsto_Phi_atBot
    simpa [div_eq_mul_inv] using h2
  have h : 0 ≤ phi t / (-t) - Phi t := nonneg_of_monotoneOn_of_tendsto hmono hlim le_rfl
  have h' : Phi t ≤ phi t / (-t) := by linarith
  rw [le_div_iff₀ (by linarith)] at h'
  linarith

/-- (L3) -/
lemma k_pos (t : ℝ) : 0 < t * Phi t + phi t := by
  have hmono : StrictMono (fun s => s * Phi s + phi s) := by
    apply strictMono_of_deriv_pos
    intro s
    rw [(hasDerivAt_k s).deriv]
    exact Phi_pos s
  have h1 : min t 0 - 1 < 0 := by
    have := min_le_right t 0
    linarith
  have h2 : min t 0 - 1 < t := by
    have := min_le_left t 0
    linarith
  have h3 : (min t 0 - 1) * Phi (min t 0 - 1) + phi (min t 0 - 1) < t * Phi t + phi t :=
    hmono h2
  have h4 := k_nonneg_of_neg h1
  linarith

/-! ### (L4) `(1 - t) Φ(t) - φ(t) ≥ 0` for `t ≤ 0` -/

lemma r_nonneg {t : ℝ} (ht : t ≤ 0) : 0 ≤ (1 - t) * Phi t - phi t := by
  have hd : ∀ x ∈ Iic (0 : ℝ),
      HasDerivAt (fun s => Phi s - phi s / (1 - s)) (phi x * (-x) / (1 - x) ^ 2) x := by
    intro x hx
    have hx0 : x ≤ 0 := hx
    have hne : 1 - x ≠ 0 := by linarith
    have h := (hasDerivAt_Phi x).fun_sub
      ((hasDerivAt_phi x).fun_div ((hasDerivAt_const x (1 : ℝ)).fun_sub (hasDerivAt_id' x)) hne)
    convert h using 1
    field_simp
    ring
  have hmono : MonotoneOn (fun s => Phi s - phi s / (1 - s)) (Iic 0) :=
    monotoneOn_of_hasDerivAt (convex_Iic 0) hd
      (fun x hx => div_nonneg (mul_nonneg (phi_pos x).le (by linarith [mem_Iic.1 hx]))
        (sq_nonneg _))
  have hlim : Tendsto (fun s => Phi s - phi s / (1 - s)) atBot (𝓝 0) := by
    have h0 : Tendsto (fun s : ℝ => 1 - s) atBot atTop := by
      have := tendsto_atTop_add_const_left atBot (1 : ℝ) tendsto_neg_atBot_atTop
      refine this.congr fun s => ?_
      ring
    have h1 : Tendsto (fun s : ℝ => (1 - s)⁻¹) atBot (𝓝 0) := tendsto_inv_atTop_zero.comp h0
    have h2 := tendsto_Phi_atBot.sub (tendsto_phi_atBot.mul h1)
    simpa [div_eq_mul_inv] using h2
  have h : 0 ≤ Phi t - phi t / (1 - t) := nonneg_of_monotoneOn_of_tendsto hmono hlim ht
  have h1t : 0 < 1 - t := by linarith
  have h' : phi t / (1 - t) ≤ Phi t := by linarith
  rw [div_le_iff₀ h1t] at h'
  linarith

/-! ### (L5) `slope` is antitone on `(-∞, 0]` -/

lemma mills_bounds {x : ℝ} (hx : x ≤ 0) :
    0 < x + phi x / Phi x ∧ x + phi x / Phi x ≤ 1 := by
  have hP := Phi_pos x
  constructor
  · have h : x + phi x / Phi x = (x * Phi x + phi x) / Phi x := by
      field_simp
    rw [h]
    exact div_pos (k_pos x) hP
  · have h : phi x / Phi x ≤ 1 - x := by
      rw [div_le_iff₀ hP]
      linarith [r_nonneg hx]
    linarith

lemma hasDerivAt_ratio (x : ℝ) :
    HasDerivAt (fun s => phi s / Phi s)
      (-(x * (phi x / Phi x)) - (phi x / Phi x) ^ 2) x := by
  have hP : Phi x ≠ 0 := (Phi_pos x).ne'
  have h := (hasDerivAt_phi x).fun_div (hasDerivAt_Phi x) hP
  convert h using 1
  field_simp

lemma hasDerivAt_slope (x : ℝ) :
    HasDerivAt slope (-(2 * (phi x / Phi x) * (1 - (x + phi x / Phi x) ^ 2))) x := by
  have hm := hasDerivAt_ratio x
  have h1 : HasDerivAt (fun s : ℝ => 2 * s) 2 x := by
    simpa using (hasDerivAt_id' x).const_mul (2 : ℝ)
  have h2 : HasDerivAt (fun s => (phi s / Phi s) ^ 2)
      (2 * (phi x / Phi x) * (-(x * (phi x / Phi x)) - (phi x / Phi x) ^ 2)) x := by
    simpa using hm.fun_pow 2
  have h := ((h1.fun_mul hm).fun_add h2).fun_neg
  have hs : slope = fun s => -(2 * s * (phi s / Phi s) + (phi s / Phi s) ^ 2) := rfl
  rw [hs]
  convert h using 1
  ring

/-- (L5) -/
lemma slope_antitoneOn : AntitoneOn slope (Iic 0) := by
  apply antitoneOn_of_hasDerivAt (convex_Iic 0) (fun x _ => hasDerivAt_slope x)
  intro x hx
  obtain ⟨h1, h2⟩ := mills_bounds (mem_Iic.1 hx)
  have hm : 0 < phi x / Phi x := div_pos (phi_pos x) (Phi_pos x)
  have h3 : (x + phi x / Phi x) ^ 2 ≤ 1 := by nlinarith
  have h4 : 0 ≤ 2 * (phi x / Phi x) * (1 - (x + phi x / Phi x) ^ 2) :=
    mul_nonneg (by positivity) (by linarith)
  linarith

/-! ### (L6) the tangent bound for `τ ≤ 0` -/

lemma hasDerivAt_G (x : ℝ) : HasDerivAt (fun s => phi s ^ 2 / Phi s) (phi x * slope x) x := by
  have hP : Phi x ≠ 0 := (Phi_pos x).ne'
  have h1 : HasDerivAt (fun s => phi s ^ 2) (2 * phi x * (-x * phi x)) x := by
    simpa using (hasDerivAt_phi x).fun_pow 2
  have h := h1.fun_div (hasDerivAt_Phi x) hP
  convert h using 1
  unfold slope
  field_simp
  ring

lemma tangent_bound_nonpos {τ₀ : ℝ} (hτ₀ : τ₀ ≤ 0) {τ : ℝ} (hτ : τ ≤ 0) :
    phi τ ^ 2 / Phi τ ≤ phi τ₀ ^ 2 / Phi τ₀ + slope τ₀ * (Phi τ - Phi τ₀) := by
  have hDd : ∀ x, HasDerivAt
      (fun s => phi τ₀ ^ 2 / Phi τ₀ + slope τ₀ * (Phi s - Phi τ₀) - phi s ^ 2 / Phi s)
      (phi x * (slope τ₀ - slope x)) x := by
    intro x
    have h := ((((hasDerivAt_Phi x).sub_const (Phi τ₀)).const_mul (slope τ₀)).const_add
      (phi τ₀ ^ 2 / Phi τ₀)).fun_sub (hasDerivAt_G x)
    convert h using 1
    ring
  rcases le_total τ τ₀ with h | h
  · have hanti := antitoneOn_of_hasDerivAt (convex_Iic τ₀) (fun x _ => hDd x)
      (fun x hx => by
        have hs : slope τ₀ ≤ slope x :=
          slope_antitoneOn (mem_Iic.2 (le_trans (mem_Iic.1 hx) hτ₀)) (mem_Iic.2 hτ₀)
            (mem_Iic.1 hx)
        exact mul_nonpos_of_nonneg_of_nonpos (phi_pos x).le (by linarith))
    have h0 := hanti (mem_Iic.2 h) (mem_Iic.2 le_rfl) h
    simp only at h0
    linarith
  · have hmono := monotoneOn_of_hasDerivAt (convex_Icc τ₀ 0) (fun x _ => hDd x)
      (fun x hx => by
        have hs : slope x ≤ slope τ₀ :=
          slope_antitoneOn (mem_Iic.2 hτ₀) (mem_Iic.2 hx.2) hx.1
        exact mul_nonneg (phi_pos x).le (by linarith))
    have h0 := hmono (left_mem_Icc.2 hτ₀) ⟨h, hτ⟩ h
    simp only at h0
    linarith

/-! ### (L7) `(2/π) Φ (1 - Φ) - φ² ≥ 0` -/

/-- `H(t) = (2/π) Φ(t) (1 - Φ(t)) - φ(t)²` -/
def Hfun (t : ℝ) : ℝ := 2 / Real.pi * Phi t * (1 - Phi t) - phi t ^ 2

/-- `J(t) = (2/π) (1 - 2 Φ(t)) + 2 t φ(t)`, so that `H' = φ J` -/
def Jfun (t : ℝ) : ℝ := 2 / Real.pi * (1 - 2 * Phi t) + 2 * t * phi t

lemma hasDerivAt_Hfun (x : ℝ) : HasDerivAt Hfun (phi x * Jfun x) x := by
  have h1 : HasDerivAt (fun s => phi s ^ 2) (2 * phi x * (-x * phi x)) x := by
    simpa using (hasDerivAt_phi x).fun_pow 2
  have h := ((((hasDerivAt_Phi x).const_mul (2 / Real.pi)).fun_mul
    ((hasDerivAt_Phi x).const_sub 1))).fun_sub h1
  have hH : Hfun = fun s => 2 / Real.pi * Phi s * (1 - Phi s) - phi s ^ 2 := rfl
  rw [hH]
  convert h using 1
  unfold Jfun
  ring

lemma hasDerivAt_Jfun (x : ℝ) :
    HasDerivAt Jfun (2 * phi x * (1 - 2 / Real.pi - x ^ 2)) x := by
  have h1 : HasDerivAt (fun s : ℝ => 2 * s) 2 x := by
    simpa using (hasDerivAt_id' x).const_mul (2 : ℝ)
  have h := ((((hasDerivAt_Phi x).const_mul 2).const_sub 1).const_mul (2 / Real.pi)).fun_add
    (h1.fun_mul (hasDerivAt_phi x))
  have hJ : Jfun = fun s => 2 / Real.pi * (1 - 2 * Phi s) + 2 * s * phi s := rfl
  rw [hJ]
  convert h using 1
  ring

lemma phi_zero_sq : phi 0 ^ 2 = 1 / (2 * Real.pi) := by
  have h : phi 0 = 1 / √(2 * Real.pi) := by simp [phi]
  rw [h, div_pow, Real.sq_sqrt (by positivity), one_pow]

lemma Jfun_zero : Jfun 0 = 0 := by
  simp [Jfun, Phi_zero]

lemma Hfun_zero : Hfun 0 = 0 := by
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  rw [Hfun, phi_zero_sq, Phi_zero]
  field_simp
  ring

lemma tendsto_Hfun_atBot : Tendsto Hfun atBot (𝓝 0) := by
  have h := (((tendsto_Phi_atBot.const_mul (2 / Real.pi)).mul
    (tendsto_Phi_atBot.const_sub 1))).sub (tendsto_phi_atBot.pow 2)
  have hH : Hfun = fun s => 2 / Real.pi * Phi s * (1 - Phi s) - phi s ^ 2 := rfl
  rw [hH]
  simpa using h

lemma Hfun_neg (t : ℝ) : Hfun (-t) = Hfun t := by
  simp only [Hfun, Phi_neg, phi_neg]
  ring

lemma Hfun_nonneg_of_nonpos {t : ℝ} (ht : t ≤ 0) : 0 ≤ Hfun t := by
  have hc : 0 < 1 - 2 / Real.pi := by
    have hpi : (3 : ℝ) < Real.pi := Real.pi_gt_three
    have : 2 / Real.pi < 1 := by
      rw [div_lt_one (by linarith)]
      linarith
    linarith
  set t₁ : ℝ := √(1 - 2 / Real.pi) with ht₁
  have ht₁0 : 0 ≤ t₁ := Real.sqrt_nonneg _
  have ht₁sq : t₁ ^ 2 = 1 - 2 / Real.pi := Real.sq_sqrt hc.le
  -- Step A: on `[-t₁, 0]`
  have hA : ∀ s ∈ Icc (-t₁) 0, 0 ≤ Hfun s := by
    have hJmono : MonotoneOn Jfun (Icc (-t₁) 0) :=
      monotoneOn_of_hasDerivAt (convex_Icc _ _) (fun x _ => hasDerivAt_Jfun x)
        (fun x hx => by
          have hx2 : x ^ 2 ≤ t₁ ^ 2 := sq_le_sq' hx.1 (le_trans hx.2 ht₁0)
          exact mul_nonneg (mul_nonneg zero_le_two (phi_pos x).le) (by linarith))
    have hJle : ∀ x ∈ Icc (-t₁) 0, Jfun x ≤ 0 := by
      intro x hx
      have := hJmono hx (right_mem_Icc.2 (by linarith)) hx.2
      rwa [Jfun_zero] at this
    have hHanti : AntitoneOn Hfun (Icc (-t₁) 0) :=
      antitoneOn_of_hasDerivAt (convex_Icc _ _) (fun x _ => hasDerivAt_Hfun x)
        (fun x hx => mul_nonpos_of_nonneg_of_nonpos (phi_pos x).le (hJle x hx))
    intro s hs
    have := hHanti hs (right_mem_Icc.2 (by linarith)) hs.2
    rwa [Hfun_zero] at this
  rcases le_or_gt (-t₁) t with h | h
  · exact hA t ⟨h, ht⟩
  -- Step B: `t < -t₁`
  have hJanti : AntitoneOn Jfun (Iic (-t₁)) :=
    antitoneOn_of_hasDerivAt (convex_Iic _) (fun x _ => hasDerivAt_Jfun x)
      (fun x hx => by
        have hx1 : t₁ ≤ -x := by
          have := mem_Iic.1 hx
          linarith
        have hx2 : t₁ ^ 2 ≤ x ^ 2 := by
          have := mul_self_le_mul_self ht₁0 hx1
          nlinarith
        exact mul_nonpos_of_nonneg_of_nonpos (mul_nonneg zero_le_two (phi_pos x).le)
          (by linarith))
  rcases le_or_gt 0 (Jfun t) with hJ | hJ
  · -- `J ≥ 0` on `(-∞, t]`, so `H` is monotone there and tends to `0` at `-∞`
    have hHmono : MonotoneOn Hfun (Iic t) :=
      monotoneOn_of_hasDerivAt (convex_Iic _) (fun x _ => hasDerivAt_Hfun x)
        (fun x hx => by
          have hxt : x ≤ t := hx
          have := hJanti (mem_Iic.2 (by linarith)) (mem_Iic.2 h.le) hxt
          exact mul_nonneg (phi_pos x).le (by linarith))
    exact nonneg_of_monotoneOn_of_tendsto hHmono tendsto_Hfun_atBot le_rfl
  · -- `J < 0` on `[t, -t₁]`, so `H` is antitone there
    have hHanti : AntitoneOn Hfun (Icc t (-t₁)) :=
      antitoneOn_of_hasDerivAt (convex_Icc _ _) (fun x _ => hasDerivAt_Hfun x)
        (fun x hx => by
          have := hJanti (mem_Iic.2 h.le) (mem_Iic.2 hx.2) hx.1
          exact mul_nonpos_of_nonneg_of_nonpos (phi_pos x).le (by linarith))
    have h1 := hHanti (left_mem_Icc.2 h.le) (right_mem_Icc.2 h.le) h.le
    have h2 := hA (-t₁) ⟨le_rfl, by linarith⟩
    linarith

/-- (L7) -/
lemma Hfun_nonneg (t : ℝ) : 0 ≤ Hfun t := by
  rcases le_total t 0 with h | h
  · exact Hfun_nonneg_of_nonpos h
  · rw [← Hfun_neg]
    exact Hfun_nonneg_of_nonpos (by linarith)

/-! ### (L8) the tangent bound for `τ > 0`, and the end points -/

lemma G_zero : phi 0 ^ 2 / Phi 0 = 1 / Real.pi := by
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  rw [phi_zero_sq, Phi_zero]
  field_simp

lemma slope_zero : slope 0 = -(2 / Real.pi) := by
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have h : slope 0 = -(phi 0 ^ 2 / Phi 0 ^ 2) := by
    simp [slope, div_pow]
  rw [h, phi_zero_sq, Phi_zero]
  field_simp

/-- For `p ≥ 1/2` the tangent at `τ₀ ≤ 0` lies above the chord `(2/π)(1 - p)`. -/
lemma tangent_ge_chord {τ₀ : ℝ} (hτ₀ : τ₀ ≤ 0) {p : ℝ} (hp : 1 / 2 ≤ p) :
    2 / Real.pi * (1 - p) ≤ phi τ₀ ^ 2 / Phi τ₀ + slope τ₀ * (p - Phi τ₀) := by
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have h1 := tangent_bound_nonpos hτ₀ (le_refl (0 : ℝ))
  rw [G_zero, Phi_zero] at h1
  have h2 : slope 0 ≤ slope τ₀ := slope_antitoneOn (mem_Iic.2 hτ₀) (mem_Iic.2 le_rfl) hτ₀
  rw [slope_zero] at h2
  have h3 : -(2 / Real.pi) * (p - 1 / 2) ≤ slope τ₀ * (p - 1 / 2) :=
    mul_le_mul_of_nonneg_right h2 (by linarith)
  have h4 : 2 / Real.pi * (1 - p) = 1 / Real.pi + -(2 / Real.pi) * (p - 1 / 2) := by
    field_simp
    ring
  have h5 : phi τ₀ ^ 2 / Phi τ₀ + slope τ₀ * (p - Phi τ₀)
      = (phi τ₀ ^ 2 / Phi τ₀ + slope τ₀ * (1 / 2 - Phi τ₀)) + slope τ₀ * (p - 1 / 2) := by
    ring
  rw [h4, h5]
  linarith

/-- the tangent of g(p) = I(p)²/p at p₀ = Phi τ₀ ≤ 1/2 lies above g on (0,1) -/
theorem tangent_bound {τ₀ : ℝ} (hτ₀ : τ₀ ≤ 0) (τ : ℝ) :
    phi τ ^ 2 / Phi τ ≤ phi τ₀ ^ 2 / Phi τ₀ + slope τ₀ * (Phi τ - Phi τ₀) := by
  rcases le_or_gt τ 0 with hτ | hτ
  · exact tangent_bound_nonpos hτ₀ hτ
  · have hP : 1 / 2 ≤ Phi τ := by
      rw [← Phi_zero]
      exact (Phi_strictMono hτ).le
    have h1 := tangent_ge_chord hτ₀ hP
    have h2 : phi τ ^ 2 / Phi τ ≤ 2 / Real.pi * (1 - Phi τ) := by
      rw [div_le_iff₀ (Phi_pos τ)]
      have := Hfun_nonneg τ
      unfold Hfun at this
      linarith
    linarith

-- The hypothesis `hτ₀` is part of the stated signature but is not needed: the inequality
-- holds for every `τ₀`, by (L3).
set_option linter.unusedVariables false in
/-- the tangent is non-negative at p = 0 -/
theorem tangent_at_zero_nonneg {τ₀ : ℝ} (hτ₀ : τ₀ ≤ 0) :
    0 ≤ phi τ₀ ^ 2 / Phi τ₀ - slope τ₀ * Phi τ₀ := by
  have hP : Phi τ₀ ≠ 0 := (Phi_pos τ₀).ne'
  have h : phi τ₀ ^ 2 / Phi τ₀ - slope τ₀ * Phi τ₀
      = 2 * (phi τ₀ / Phi τ₀) * (τ₀ * Phi τ₀ + phi τ₀) := by
    unfold slope
    field_simp
    ring
  rw [h]
  exact mul_nonneg (mul_nonneg zero_le_two (div_pos (phi_pos τ₀) (Phi_pos τ₀)).le)
    (k_pos τ₀).le

/-- the tangent is non-negative at p = 1 -/
theorem tangent_at_one_nonneg {τ₀ : ℝ} (hτ₀ : τ₀ ≤ 0) :
    0 ≤ phi τ₀ ^ 2 / Phi τ₀ + slope τ₀ * (1 - Phi τ₀) := by
  have h := tangent_ge_chord hτ₀ (by norm_num : (1 : ℝ) / 2 ≤ 1)
  simpa using h

end FirstPass

end
