import FirstPass
/-! Axioms used by every theorem that corresponds to a statement of the paper.
Run with `lake env lean Audit.lean`; each line must list only `propext`, `Classical.choice`, `Quot.sound`. -/
-- Theorem 4.3
#print axioms FirstPass.exists_staircase
#print axioms FirstPass.IsStaircase.valid
#print axioms FirstPass.IsStaircase.le
#print axioms FirstPass.lagrangian_min
#print axioms FirstPass.staircase_optimal
-- Corollary 4.4
#print axioms FirstPass.isStaircase_subbit
#print axioms FirstPass.subbit_variance
-- Corollary 4.5
#print axioms FirstPass.sq_sum_div_le
#print axioms FirstPass.sum_sq_div_eq_iff
#print axioms FirstPass.uniform_variance
#print axioms FirstPass.uniform_isStaircase_iff
#print axioms FirstPass.sum_scale_le
#print axioms FirstPass.uniform_ratio
-- Corollary 4.6
#print axioms FirstPass.subbit_le_global
-- Corollary 5.1
#print axioms FirstPass.sketch_interval
-- Proposition 5.2
#print axioms FirstPass.pooled_lower_bound
-- (13) and the Jensen step of Theorem 5.6
#print axioms FirstPass.centroid_bound
#print axioms FirstPass.converse_of_cellwise
-- short steps that complete Corollaries 4.4, 4.5 (c) and 5.1 and Propositions 5.2 and 5.4
#print axioms FirstPass.subbit_bits
#print axioms FirstPass.subbit_optimal
#print axioms FirstPass.sum_scale_eq
#print axioms FirstPass.tail_price
#print axioms FirstPass.sketch_iff
#print axioms FirstPass.zeff_ge
#print axioms FirstPass.centroid_eq_iff
-- Lemma B (tangent form) and Lemma A
#print axioms FirstPass.tangent_bound
#print axioms FirstPass.tangent_at_zero_nonneg
#print axioms FirstPass.tangent_at_one_nonneg
#print axioms FirstPass.exists_Phi_eq
#print axioms FirstPass.setIntegral_le_phi
#print axioms FirstPass.norm_setIntegral_stdGaussian_le
-- Theorem 5.6
#print axioms FirstPass.converse_stdGaussian
#print axioms FirstPass.energy_per_lookup_le
