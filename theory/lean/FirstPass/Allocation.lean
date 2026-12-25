/-
Optimal allocation of the first-pass bits: Theorem 4.3 of the paper
and Corollary 4.4.

Compiles with the pinned versions of Lean and Mathlib; see README.md and Audit.lean.

Correspondence with the paper
* `Menu`                  Assumption 4.2 (the gains per bit `γ L`; the thresholds are `θ_L = 1 / γ L`,
                          and every condition `θ_L ≤ δ² / λ` is written here as `λ ≤ δ² * γ L`)
* `Rate`, `Rate.Valid`    the menu `(0, ρ₀] ∪ {1, …, B}`
* `h`                     the Lagrangian of one segment per dimension, `δ² K(ρ) + λ ρ`
* `IsStaircase`           the allocation (7)
* `exists_staircase`      for every `δ, λ > 0` the staircase is defined
* `IsStaircase.valid`, `IsStaircase.le`   it lies in the menu and minimizes `h` over the menu
* `lagrangian_min`, `staircase_optimal`   Theorem 4.3 for `S` segments (each with its own menu)
* `isStaircase_subbit`, `subbit_variance` Corollary 4.4
-/
import Mathlib

noncomputable section

namespace FirstPass

/-- The menu of Assumption 4.2 for one segment. -/
structure Menu where
  /-- constant of the sub-bit code: `K ρ = c / ρ - 1` for `0 < ρ ≤ ρ₀` -/
  c : ℝ
  /-- largest rate of the sub-bit code -/
  ρ₀ : ℝ
  /-- largest number of bit planes -/
  B : ℕ
  /-- variance factor of `L` bit planes, used for `1 ≤ L ≤ B` -/
  κ : ℕ → ℝ
  /-- gain per bit of the `L`-th plane, used for `1 ≤ L ≤ B` -/
  γ : ℕ → ℝ
  ρ₀_pos : 0 < ρ₀
  ρ₀_le_one : ρ₀ ≤ 1
  ρ₀_lt_c : ρ₀ < c
  one_le_B : 1 ≤ B
  /-- `γ 1` is the gain per bit of going from rate `ρ₀` to one full plane; for `ρ₀ = 1` this
  reads `κ 1 = c - 1` -/
  γ_one : γ 1 * (1 - ρ₀) = c / ρ₀ - 1 - κ 1
  γ_succ : ∀ L, 1 ≤ L → L < B → γ (L + 1) = κ L - κ (L + 1)
  /-- the gains per bit do not increase -/
  γ_anti : ∀ L, 1 ≤ L → L < B → γ (L + 1) ≤ γ L
  γ_one_le : γ 1 ≤ c / ρ₀ ^ 2

/-- A read rate: a sub-bit rate or a number of bit planes. -/
inductive Rate where
  | sub (ρ : ℝ)
  | planes (L : ℕ)

/-- The rate belongs to the menu. -/
def Rate.Valid (m : Menu) : Rate → Prop
  | .sub ρ => 0 < ρ ∧ ρ ≤ m.ρ₀
  | .planes L => 1 ≤ L ∧ L ≤ m.B

theorem Rate.valid_sub (m : Menu) (ρ : ℝ) : (Rate.sub ρ).Valid m ↔ 0 < ρ ∧ ρ ≤ m.ρ₀ := Iff.rfl

theorem Rate.valid_planes (m : Menu) (L : ℕ) : (Rate.planes L).Valid m ↔ 1 ≤ L ∧ L ≤ m.B :=
  Iff.rfl

/-- Bits per dimension. -/
def Rate.val : Rate → ℝ
  | .sub ρ => ρ
  | .planes L => (L : ℝ)

/-- Variance factor `K`. -/
def Rate.K (m : Menu) : Rate → ℝ
  | .sub ρ => m.c / ρ - 1
  | .planes L => m.κ L

/-- Lagrangian of one segment, per dimension: `δ² K(ρ) + λ ρ`. -/
def h (m : Menu) (δ lam : ℝ) (r : Rate) : ℝ := δ ^ 2 * r.K m + lam * r.val

theorem h_sub (m : Menu) (δ lam ρ : ℝ) :
    h m δ lam (.sub ρ) = δ ^ 2 * (m.c / ρ - 1) + lam * ρ := rfl

theorem h_planes (m : Menu) (δ lam : ℝ) (L : ℕ) :
    h m δ lam (.planes L) = δ ^ 2 * m.κ L + lam * (L : ℝ) := rfl

/-- The staircase (7), with the thresholds written multiplicatively. -/
def IsStaircase (m : Menu) (δ lam : ℝ) : Rate → Prop
  | .sub ρ =>
      (δ ^ 2 * m.c < lam * m.ρ₀ ^ 2 ∧ ρ = δ * Real.sqrt (m.c / lam)) ∨
      (lam * m.ρ₀ ^ 2 ≤ δ ^ 2 * m.c ∧ δ ^ 2 * m.γ 1 < lam ∧ ρ = m.ρ₀)
  | .planes L =>
      1 ≤ L ∧ L ≤ m.B ∧ lam ≤ δ ^ 2 * m.γ L ∧ (L < m.B → δ ^ 2 * m.γ (L + 1) < lam)

theorem isStaircase_sub (m : Menu) (δ lam ρ : ℝ) :
    IsStaircase m δ lam (.sub ρ) ↔
      (δ ^ 2 * m.c < lam * m.ρ₀ ^ 2 ∧ ρ = δ * Real.sqrt (m.c / lam)) ∨
      (lam * m.ρ₀ ^ 2 ≤ δ ^ 2 * m.c ∧ δ ^ 2 * m.γ 1 < lam ∧ ρ = m.ρ₀) := Iff.rfl

theorem isStaircase_planes (m : Menu) (δ lam : ℝ) (L : ℕ) :
    IsStaircase m δ lam (.planes L) ↔
      1 ≤ L ∧ L ≤ m.B ∧ lam ≤ δ ^ 2 * m.γ L ∧ (L < m.B → δ ^ 2 * m.γ (L + 1) < lam) := Iff.rfl

namespace Menu

theorem c_pos (m : Menu) : 0 < m.c := m.ρ₀_pos.trans m.ρ₀_lt_c

/-- The gains per bit are antitone on `1 … B`. -/
theorem γ_le (m : Menu) {L : ℕ} (hL : 1 ≤ L) :
    ∀ L', L ≤ L' → L' ≤ m.B → m.γ L' ≤ m.γ L := by
  intro L' hLL'
  induction L', hLL' using Nat.le_induction with
  | base => intro _; exact le_rfl
  | succ n hn ih =>
    intro hB
    have h1 : n < m.B := hB
    exact (m.γ_anti n (hL.trans hn) h1).trans (ih h1.le)

/-- `γ 1 ρ₀² ≤ c`: the gain of the first plane is at most the gain at the end of the sub-bit
range. -/
theorem γ_one_mul_le (m : Menu) : m.γ 1 * m.ρ₀ ^ 2 ≤ m.c := by
  have hρ := m.ρ₀_pos
  calc m.γ 1 * m.ρ₀ ^ 2 ≤ m.c / m.ρ₀ ^ 2 * m.ρ₀ ^ 2 :=
        mul_le_mul_of_nonneg_right m.γ_one_le (by positivity)
    _ = m.c := by field_simp

end Menu

/-! ### The Lagrangian on the sub-bit range -/

/-- On `(0, ∞)` the sub-bit branch of `h` is minimal at `δ √(c / λ)`. -/
theorem h_sub_opt (m : Menu) {δ lam ρ : ℝ} (hδ : 0 < δ) (hl : 0 < lam) (hρ : 0 < ρ) :
    h m δ lam (.sub (δ * Real.sqrt (m.c / lam))) ≤ h m δ lam (.sub ρ) := by
  have hc : 0 < m.c := m.c_pos
  have hs0 : 0 < Real.sqrt (m.c / lam) := Real.sqrt_pos.mpr (div_pos hc hl)
  have hs2 : Real.sqrt (m.c / lam) ^ 2 = m.c / lam := Real.sq_sqrt (div_pos hc hl).le
  generalize Real.sqrt (m.c / lam) = s at hs0 hs2 ⊢
  have hc' : m.c = lam * s ^ 2 := by rw [hs2]; field_simp
  have hδ' : δ ≠ 0 := hδ.ne'
  have hs' : s ≠ 0 := hs0.ne'
  have hρ' : ρ ≠ 0 := hρ.ne'
  rw [h_sub, h_sub, hc']
  have e1 : δ ^ 2 * (lam * s ^ 2 / (δ * s) - 1) + lam * (δ * s) = 2 * δ * lam * s - δ ^ 2 := by
    field_simp
    ring
  have e2 : δ ^ 2 * (lam * s ^ 2 / ρ - 1) + lam * ρ - (2 * δ * lam * s - δ ^ 2)
      = lam * (δ * s - ρ) ^ 2 / ρ := by
    field_simp
    ring
  have e3 : 0 ≤ lam * (δ * s - ρ) ^ 2 / ρ := by positivity
  linarith

/-- If `λ ρ₀² ≤ δ² c`, the sub-bit branch of `h` decreases on `(0, ρ₀]`. -/
theorem h_sub_boundary (m : Menu) {δ lam ρ : ℝ} (hl : 0 < lam) (hρ : 0 < ρ)
    (hρ₀ : ρ ≤ m.ρ₀) (hb : lam * m.ρ₀ ^ 2 ≤ δ ^ 2 * m.c) :
    h m δ lam (.sub m.ρ₀) ≤ h m δ lam (.sub ρ) := by
  have h0 := m.ρ₀_pos
  have hρ' : ρ ≠ 0 := hρ.ne'
  have h0' : m.ρ₀ ≠ 0 := h0.ne'
  rw [h_sub, h_sub]
  have e : δ ^ 2 * (m.c / ρ - 1) + lam * ρ - (δ ^ 2 * (m.c / m.ρ₀ - 1) + lam * m.ρ₀)
      = (m.ρ₀ - ρ) * (δ ^ 2 * m.c - lam * ρ * m.ρ₀) / (ρ * m.ρ₀) := by
    field_simp
    ring
  have h1 : 0 ≤ m.ρ₀ - ρ := sub_nonneg.mpr hρ₀
  have h2 : 0 ≤ δ ^ 2 * m.c - lam * ρ * m.ρ₀ := by
    have := mul_le_mul_of_nonneg_left hρ₀ (mul_nonneg hl.le h0.le)
    nlinarith
  have h3 : 0 ≤ (m.ρ₀ - ρ) * (δ ^ 2 * m.c - lam * ρ * m.ρ₀) / (ρ * m.ρ₀) :=
    div_nonneg (mul_nonneg h1 h2) (by positivity)
  linarith

/-! ### The Lagrangian on the planes -/

theorem h_planes_succ (m : Menu) (δ lam : ℝ) {L : ℕ} (hL : 1 ≤ L) (hLB : L < m.B) :
    h m δ lam (.planes (L + 1)) - h m δ lam (.planes L) = lam - δ ^ 2 * m.γ (L + 1) := by
  rw [h_planes, h_planes, m.γ_succ L hL hLB]
  push_cast
  ring

/-- If no plane beyond `a` is worth its bits, `h` does not decrease from `a` on. -/
theorem h_planes_le_of_gt (m : Menu) {δ lam : ℝ} {a : ℕ} (ha : 1 ≤ a)
    (hgt : ∀ k, a < k → k ≤ m.B → δ ^ 2 * m.γ k < lam) :
    ∀ n, a ≤ n → n ≤ m.B → h m δ lam (.planes a) ≤ h m δ lam (.planes n) := by
  intro n han
  induction n, han using Nat.le_induction with
  | base => intro _; exact le_rfl
  | succ n hn ih =>
    intro hB
    have hnB : n < m.B := hB
    have hstep := h_planes_succ m δ lam (ha.trans hn) hnB
    have hk := hgt (n + 1) (Nat.lt_succ_of_le hn) hB
    have hi := ih hnB.le
    linarith

/-- If every plane from `a + 1` to `b` is worth its bits, `h` does not increase from `a` to `b`. -/
theorem h_planes_le_of_le (m : Menu) {δ lam : ℝ} {a : ℕ} (ha : 1 ≤ a) :
    ∀ b, a ≤ b → b ≤ m.B → (∀ k, a < k → k ≤ b → lam ≤ δ ^ 2 * m.γ k) →
      h m δ lam (.planes b) ≤ h m δ lam (.planes a) := by
  intro b hab
  induction b, hab using Nat.le_induction with
  | base => intro _ _; exact le_rfl
  | succ n hn ih =>
    intro hB hP
    have hnB : n < m.B := hB
    have hstep := h_planes_succ m δ lam (ha.trans hn) hnB
    have h1 := hP (n + 1) (Nat.lt_succ_of_le hn) le_rfl
    have h2 := ih hnB.le (fun k hk hkn => hP k hk (hkn.trans (Nat.le_succ n)))
    linarith

/-- Between the end of the sub-bit range and one plane. -/
theorem h_planes_one_sub (m : Menu) (δ lam : ℝ) :
    h m δ lam (.planes 1) - h m δ lam (.sub m.ρ₀) = (1 - m.ρ₀) * (lam - δ ^ 2 * m.γ 1) := by
  rw [h_planes, h_sub]
  have hγ := m.γ_one
  push_cast
  linear_combination (δ ^ 2) * hγ

/-! ### The staircase minimizes the Lagrangian of one segment -/

/-- For every `δ, λ > 0` the staircase (7) is defined. -/
theorem exists_staircase (m : Menu) (δ lam : ℝ) : ∃ r, IsStaircase m δ lam r := by
  by_cases h1 : δ ^ 2 * m.c < lam * m.ρ₀ ^ 2
  · exact ⟨.sub _, (isStaircase_sub _ _ _ _).mpr (Or.inl ⟨h1, rfl⟩)⟩
  · by_cases h2 : δ ^ 2 * m.γ 1 < lam
    · exact ⟨.sub m.ρ₀, (isStaircase_sub _ _ _ _).mpr (Or.inr ⟨not_lt.mp h1, h2, rfl⟩)⟩
    · classical
      have hP1 : 1 ≤ 1 ∧ lam ≤ δ ^ 2 * m.γ 1 := ⟨le_rfl, not_lt.mp h2⟩
      have hspec := Nat.findGreatest_spec (P := fun L => 1 ≤ L ∧ lam ≤ δ ^ 2 * m.γ L)
        m.one_le_B hP1
      refine ⟨.planes (Nat.findGreatest (fun L => 1 ≤ L ∧ lam ≤ δ ^ 2 * m.γ L) m.B),
        (isStaircase_planes _ _ _ _).mpr
          ⟨hspec.1, Nat.findGreatest_le _, hspec.2, fun hlt => ?_⟩⟩
      by_contra hcon
      exact Nat.findGreatest_is_greatest (Nat.lt_succ_self _) hlt
        ⟨Nat.succ_le_succ (Nat.zero_le _), not_lt.mp hcon⟩

/-- The staircase lies in the menu. -/
theorem IsStaircase.valid (m : Menu) {δ lam : ℝ} (hδ : 0 < δ) (hl : 0 < lam) {r : Rate}
    (hr : IsStaircase m δ lam r) : r.Valid m := by
  cases r with
  | sub ρ =>
    rcases (isStaircase_sub _ _ _ _).mp hr with ⟨hlt, rfl⟩ | ⟨_, _, rfl⟩
    · have hc : 0 < m.c := m.c_pos
      have hs0 : 0 < Real.sqrt (m.c / lam) := Real.sqrt_pos.mpr (div_pos hc hl)
      have hs2 : Real.sqrt (m.c / lam) ^ 2 = m.c / lam := Real.sq_sqrt (div_pos hc hl).le
      show 0 < δ * Real.sqrt (m.c / lam) ∧ δ * Real.sqrt (m.c / lam) ≤ m.ρ₀
      refine ⟨mul_pos hδ hs0, ?_⟩
      by_contra hcon
      have hcon' : m.ρ₀ < δ * Real.sqrt (m.c / lam) := not_le.mp hcon
      have key : (δ * Real.sqrt (m.c / lam)) ^ 2 * lam = δ ^ 2 * m.c := by
        rw [mul_pow, hs2]
        field_simp
      have hsq : m.ρ₀ ^ 2 < (δ * Real.sqrt (m.c / lam)) ^ 2 := by
        have hp := mul_pos (sub_pos.mpr hcon')
          (add_pos m.ρ₀_pos (mul_pos hδ hs0))
        nlinarith
      have := mul_lt_mul_of_pos_right hsq hl
      rw [key] at this
      linarith
    · show 0 < m.ρ₀ ∧ m.ρ₀ ≤ m.ρ₀
      exact ⟨m.ρ₀_pos, le_rfl⟩
  | planes L =>
    have hr' := (isStaircase_planes _ _ _ _).mp hr
    show 1 ≤ L ∧ L ≤ m.B
    exact ⟨hr'.1, hr'.2.1⟩

/-- The staircase minimizes the Lagrangian of a segment over its menu (first claim of
Theorem 4.3, for one segment). -/
theorem IsStaircase.le (m : Menu) {δ lam : ℝ} (hδ : 0 < δ) (hl : 0 < lam) {r : Rate}
    (hr : IsStaircase m δ lam r) {r' : Rate} (hr' : r'.Valid m) :
    h m δ lam r ≤ h m δ lam r' := by
  have hρ := m.ρ₀_pos
  have h1ρ : 0 ≤ 1 - m.ρ₀ := sub_nonneg.mpr m.ρ₀_le_one
  have hD := h_planes_one_sub m δ lam
  have hγc := mul_le_mul_of_nonneg_left m.γ_one_mul_le (sq_nonneg δ)
  -- `δ² γ₁ < λ` makes every plane beyond the first not worth its bits
  have hgt_of : δ ^ 2 * m.γ 1 < lam → ∀ k, 1 < k → k ≤ m.B → δ ^ 2 * m.γ k < lam := by
    intro hlt k hk hkB
    have := mul_le_mul_of_nonneg_left (m.γ_le le_rfl k hk.le hkB) (sq_nonneg δ)
    linarith
  cases r with
  | sub ρ =>
    rcases (isStaircase_sub _ _ _ _).mp hr with ⟨hlt, rfl⟩ | ⟨hb, hγ1, rfl⟩
    · -- sub-bit regime
      have hγ1 : δ ^ 2 * m.γ 1 < lam := by
        by_contra hcon
        have h2 := mul_le_mul_of_nonneg_right (not_lt.mp hcon) (sq_nonneg m.ρ₀)
        nlinarith
      cases r' with
      | sub ρ' => exact h_sub_opt m hδ hl hr'.1
      | planes L =>
        have h0 := h_sub_opt m hδ hl hρ (ρ := m.ρ₀)
        have hup := h_planes_le_of_gt m le_rfl (hgt_of hγ1) L hr'.1 hr'.2
        have hprod := mul_nonneg h1ρ (sub_nonneg.mpr hγ1.le)
        linarith
    · -- plateau at `ρ₀`
      cases r' with
      | sub ρ' => exact h_sub_boundary m hl hr'.1 hr'.2 hb
      | planes L =>
        have hup := h_planes_le_of_gt m le_rfl (hgt_of hγ1) L hr'.1 hr'.2
        have hprod := mul_nonneg h1ρ (sub_nonneg.mpr hγ1.le)
        linarith
  | planes L =>
    obtain ⟨hL1, hLB, hγL, hnext⟩ := (isStaircase_planes _ _ _ _).mp hr
    -- every plane up to `L` is worth its bits
    have hle_of : ∀ k, 1 ≤ k → k ≤ L → lam ≤ δ ^ 2 * m.γ k := by
      intro k hk hkL
      have := mul_le_mul_of_nonneg_left (m.γ_le hk L hkL hLB) (sq_nonneg δ)
      linarith
    -- no plane beyond `L` is
    have hgt : ∀ k, L < k → k ≤ m.B → δ ^ 2 * m.γ k < lam := by
      intro k hk hkB
      have hLB' : L < m.B := lt_of_lt_of_le hk hkB
      have := mul_le_mul_of_nonneg_left
        (m.γ_le (Nat.succ_le_succ (Nat.zero_le L)) k hk hkB) (sq_nonneg δ)
      have := hnext hLB'
      linarith
    cases r' with
    | sub ρ' =>
      have hγ1 := hle_of 1 le_rfl hL1
      have hb : lam * m.ρ₀ ^ 2 ≤ δ ^ 2 * m.c := by
        have h2 := mul_le_mul_of_nonneg_right hγ1 (sq_nonneg m.ρ₀)
        nlinarith
      have hdown := h_planes_le_of_le m le_rfl L hL1 hLB (fun k hk hkL => hle_of k hk.le hkL)
      have hprod := mul_nonneg h1ρ (sub_nonneg.mpr hγ1)
      have hsub := h_sub_boundary m hl hr'.1 hr'.2 hb
      linarith
    | planes L' =>
      rcases le_total L' L with hLL | hLL
      · exact h_planes_le_of_le m hr'.1 L hLL hLB
          (fun k hk hkL => hle_of k (hr'.1.trans hk.le) hkL)
      · exact h_planes_le_of_gt m hL1 hgt L' hLL hr'.2

/-! ### Theorem 4.3 for `S` segments -/

section Segments

variable {S : Type*} [Fintype S]

/-- Variance of an allocation, eq. (6); segment `s` has scale `w s`, dimension `d s` and its
own menu `m s`. -/
def V (m : S → Menu) (w d : S → ℝ) (r : S → Rate) : ℝ :=
  ∑ s, w s ^ 2 / d s * (r s).K (m s)

/-- Bits read by an allocation, eq. (6). -/
def R (d : S → ℝ) (r : S → Rate) : ℝ := ∑ s, d s * (r s).val

/-- First claim of Theorem 4.3: the staircase minimizes `V + λ R` over the menu. -/
theorem lagrangian_min (m : S → Menu) {w d : S → ℝ} (hw : ∀ s, 0 < w s) (hd : ∀ s, 0 < d s)
    {lam : ℝ} (hl : 0 < lam) {rs : S → Rate}
    (hrs : ∀ s, IsStaircase (m s) (w s / d s) lam (rs s))
    {r : S → Rate} (hr : ∀ s, (r s).Valid (m s)) :
    V m w d rs + lam * R d rs ≤ V m w d r + lam * R d r := by
  have key : ∀ q : S → Rate,
      V m w d q + lam * R d q = ∑ s, d s * h (m s) (w s / d s) lam (q s) := by
    intro q
    unfold V R
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun s _ => ?_
    have hds : d s ≠ 0 := (hd s).ne'
    unfold h
    field_simp
  rw [key, key]
  exact Finset.sum_le_sum fun s _ =>
    mul_le_mul_of_nonneg_left
      ((hrs s).le (m s) (div_pos (hw s) (hd s)) hl (hr s)) (hd s).le

/-- Second claim of Theorem 4.3: the staircase has the smallest variance among all allocations
from the menu that read no more bits. -/
theorem staircase_optimal (m : S → Menu) {w d : S → ℝ} (hw : ∀ s, 0 < w s) (hd : ∀ s, 0 < d s)
    {lam : ℝ} (hl : 0 < lam) {rs : S → Rate}
    (hrs : ∀ s, IsStaircase (m s) (w s / d s) lam (rs s))
    {r : S → Rate} (hr : ∀ s, (r s).Valid (m s)) (hbudget : R d r ≤ R d rs) :
    V m w d rs ≤ V m w d r := by
  have h1 := lagrangian_min m hw hd hl hrs hr
  have h2 := mul_le_mul_of_nonneg_left hbudget hl.le
  linarith

/-! ### Corollary 4.4: the sub-bit regime -/

/-- With `λ = c W² / R²` a segment of density `δ < ρ₀ W / R` is read at `δ R / W`. -/
theorem isStaircase_subbit (m : Menu) {δ W Rb : ℝ} (hδ : 0 < δ) (hW : 0 < W) (hR : 0 < Rb)
    (hreg : δ * Rb < m.ρ₀ * W) :
    IsStaircase m δ (m.c * W ^ 2 / Rb ^ 2) (.sub (δ * Rb / W)) := by
  have hc : 0 < m.c := m.c_pos
  have hW' : W ≠ 0 := hW.ne'
  have hR' : Rb ≠ 0 := hR.ne'
  have hc' : m.c ≠ 0 := hc.ne'
  refine (isStaircase_sub _ _ _ _).mpr (Or.inl ⟨?_, ?_⟩)
  · have e1 : δ ^ 2 * m.c = m.c * (δ * Rb) ^ 2 / Rb ^ 2 := by
      field_simp
    have e2 : m.c * W ^ 2 / Rb ^ 2 * m.ρ₀ ^ 2 = m.c * (m.ρ₀ * W) ^ 2 / Rb ^ 2 := by
      ring
    rw [e1, e2]
    have hδR : 0 < δ * Rb := mul_pos hδ hR
    gcongr
  · have e : m.c / (m.c * W ^ 2 / Rb ^ 2) = (Rb / W) ^ 2 := by
      field_simp
    rw [e, Real.sqrt_sq (div_pos hR hW).le]
    ring

/-- The variance of the allocation `r_s = R w_s / W`, eq. (8). -/
theorem subbit_variance [Nonempty S] (m : Menu) {w d : S → ℝ} (hw : ∀ s, 0 < w s)
    (hd : ∀ s, 0 < d s) {Rb : ℝ} (hR : 0 < Rb) :
    V (fun _ => m) w d (fun s => .sub (w s / d s * Rb / ∑ t, w t))
      = m.c * (∑ t, w t) ^ 2 / Rb - ∑ s, w s ^ 2 / d s := by
  have hW : 0 < ∑ t, w t := Finset.sum_pos (fun s _ => hw s) Finset.univ_nonempty
  have term : ∀ s, w s ^ 2 / d s * (m.c / (w s / d s * Rb / ∑ t, w t) - 1)
      = m.c * (∑ t, w t) / Rb * w s - w s ^ 2 / d s := by
    intro s
    have h1 : w s ≠ 0 := (hw s).ne'
    have h2 : d s ≠ 0 := (hd s).ne'
    have h3 : (∑ t, w t) ≠ 0 := hW.ne'
    have h4 : Rb ≠ 0 := hR.ne'
    field_simp
  unfold V
  simp only [Rate.K]
  rw [Finset.sum_congr rfl fun s _ => term s, Finset.sum_sub_distrib, ← Finset.mul_sum]
  ring

end Segments

end FirstPass

end
