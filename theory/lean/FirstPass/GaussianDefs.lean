/-
Shared definitions for the Gaussian part of the converse (Theorem 5.6 of the paper):
the standard normal density and distribution function, and the slope of the tangent of
`g(p) = I(p)² / p` written in the coordinate `τ` with `p = Phi τ`.
-/
import Mathlib

noncomputable section

namespace FirstPass

/-- The standard normal density. -/
def phi (t : ℝ) : ℝ := Real.exp (-t ^ 2 / 2) / √(2 * Real.pi)

/-- The standard normal distribution function. -/
def Phi (t : ℝ) : ℝ := (ProbabilityTheory.gaussianReal 0 1).real (Set.Iic t)

/-- With `p = Phi τ` and `g(p) = I(p)² / p = phi τ ^ 2 / Phi τ`, the derivative of `g` with
respect to `p`, as a function of `τ`. -/
def slope (τ : ℝ) : ℝ := -(2 * τ * (phi τ / Phi τ) + (phi τ / Phi τ) ^ 2)

end FirstPass

end
