///|
test "bayesian_ab_beta symmetry and expected loss identity" {
  // Identical arms must yield P(B > A) = 0.5 and identical expected losses
  let sym = @abtest.bayesian_ab_beta(100, 1000, 100, 1000)
  assert_close(sym.prob_b_beats_a, 0.5, 1.0e-6)
  assert_close(
    sym.expected_loss_choosing_b,
    sym.expected_loss_choosing_a,
    1.0e-7,
  )
  // Clearly superior variant B: 1120/10000 vs 1000/10000
  let res = @abtest.bayesian_ab_beta(1000, 10000, 1120, 10000)
  assert_true(res.prob_b_beats_a > 0.995)
  assert_true(res.expected_loss_choosing_b < 0.0001)
  assert_true(res.expected_loss_choosing_a > 0.011)
  // Exact identity: E[max(pA - pB, 0)] - E[max(pB - pA, 0)] == E[pA] - E[pB]
  let lhs = res.expected_loss_choosing_b - res.expected_loss_choosing_a
  let rhs = res.posterior_mean_a - res.posterior_mean_b
  assert_close(lhs, rhs, 1.0e-7)
  // Credible intervals should bracket the posterior means
  assert_true(
    res.credible_interval_a.lower < res.posterior_mean_a &&
    res.posterior_mean_a < res.credible_interval_a.upper,
  )
  assert_true(
    res.credible_interval_b.lower < res.posterior_mean_b &&
    res.posterior_mean_b < res.credible_interval_b.upper,
  )
}
