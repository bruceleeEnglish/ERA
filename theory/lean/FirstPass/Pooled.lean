/-
The pooled lower bound: Proposition 5.2 of the paper.

What is formalized
* `lb_gt_iff`           the lower bound (10) exceeds the distance iff the pooled error exceeds the margin
* `pooled_tail`         Chernoff bound for a sum of independent sub-Gaussian errors against the margin
                        `√(Σ z_j² σ_j²)`: probability at most `exp(-z_eff² / 2)`,
                        `z_eff² = Σ z_j² σ_j² / Σ σ_j²`
* `pooled_lower_bound`  Proposition 5.2

What enters as a hypothesis
* the errors `w_j (η_j - η̂_j)` are independent and sub-Gaussian with variance proxy `σ_j² = (w_j ε_j)²`.
  In the paper this is Lemma 3.5 (the error law of a rotated code) together with the independence
  of the rotations; Lemma 3.5 is proved in theory/README.md and is not formalized here.
-/
import Mathlib

open MeasureTheory ProbabilityTheory
open scoped NNReal

namespace FirstPass

variable {ι : Type*}

/-- With `dist² = Σ (A_j - w_j η_j)` and `LB = Σ (A_j - w_j η̂_j) - margin`, the bound fails
iff the pooled error exceeds the margin. -/
theorem lb_gt_iff (s : Finset ι) (A w η ηhat : ι → ℝ) (margin : ℝ) :
    ∑ i ∈ s, (A i - w i * η i) < ∑ i ∈ s, (A i - w i * ηhat i) - margin
      ↔ margin < ∑ i ∈ s, w i * (η i - ηhat i) := by
  have e : ∑ i ∈ s, w i * (η i - ηhat i)
      = ∑ i ∈ s, (A i - w i * ηhat i) - ∑ i ∈ s, (A i - w i * η i) := by
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun i _ => by ring
  rw [e]
  constructor <;> intro h <;> linarith

variable {Ω : Type*} {mΩ : MeasurableSpace Ω} {μ : Measure Ω}

/-- Chernoff bound for the pooled margin. -/
theorem pooled_tail {X : ι → Ω → ℝ} (hind : iIndepFun X μ) {σ : ι → ℝ≥0} {s : Finset ι}
    (hsub : ∀ i ∈ s, HasSubgaussianMGF (X i) (σ i ^ 2) μ) (z : ι → ℝ) :
    μ.real {ω | √(∑ i ∈ s, z i ^ 2 * (σ i : ℝ) ^ 2) ≤ ∑ i ∈ s, X i ω}
      ≤ Real.exp (-(∑ i ∈ s, z i ^ 2 * (σ i : ℝ) ^ 2) / (2 * ∑ i ∈ s, (σ i : ℝ) ^ 2)) := by
  have h := HasSubgaussianMGF.measure_sum_ge_le_of_iIndepFun hind hsub
    (ε := √(∑ i ∈ s, z i ^ 2 * (σ i : ℝ) ^ 2)) (Real.sqrt_nonneg _)
  rw [Real.sq_sqrt (Finset.sum_nonneg fun i _ => by positivity)] at h
  push_cast at h
  exact h

/-- Proposition 5.2.  `A j = ‖u_j‖² + ‖v_j‖²`, `w j` the scale, `η j` the true cosine and
`ηhat j` its estimate from the bits read; the errors `w_j (η_j - η̂_j)` are independent and
sub-Gaussian with variance proxy `σ_j² = (w_j ε_j)²`.  The lower bound (10) with the pooled
margin `√(Σ z_j² σ_j²)` exceeds the true distance with probability at most
`exp(-z_eff² / 2)`, `z_eff² = Σ z_j² σ_j² / Σ σ_j²`. -/
theorem pooled_lower_bound [IsProbabilityMeasure μ] (s : Finset ι) (A w η : ι → ℝ)
    (ηhat : ι → Ω → ℝ) (σ : ι → ℝ≥0) (z : ι → ℝ)
    (hind : iIndepFun (fun i ω => w i * (η i - ηhat i ω)) μ)
    (hsub : ∀ i ∈ s, HasSubgaussianMGF (fun ω => w i * (η i - ηhat i ω)) (σ i ^ 2) μ) :
    μ.real {ω | ∑ i ∈ s, (A i - w i * η i)
        < ∑ i ∈ s, (A i - w i * ηhat i ω) - √(∑ i ∈ s, z i ^ 2 * (σ i : ℝ) ^ 2)}
      ≤ Real.exp (-(∑ i ∈ s, z i ^ 2 * (σ i : ℝ) ^ 2) / (2 * ∑ i ∈ s, (σ i : ℝ) ^ 2)) := by
  refine le_trans (measureReal_mono ?_) (pooled_tail hind hsub z)
  intro ω hω
  have h := (lb_gt_iff s A w η (fun i => ηhat i ω) _).mp hω
  exact h.le

end FirstPass
