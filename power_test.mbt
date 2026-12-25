///|
test "sample_size_proportion round-trips cleanly with power_proportion" {
  // Baseline 10%, absolute MDE +1% (10% relative lift), alpha=0.05, power=0.80
  let s = @abtest.sample_size_proportion(0.10, 0.01)
  assert_true(s.n_control > 14000 && s.n_control < 15500)
  assert_eq(s.n_control, s.n_treatment)
  assert_eq(s.total, s.n_control + s.n_treatment)
  // Relative MDE = +10% should match absolute MDE = +0.01
  let s_rel = @abtest.sample_size_proportion(0.10, 0.10, relative=true)
  assert_eq(s_rel.n_control, s.n_control)
  // Power at the computed sample size should be >= 0.80 and close to 0.80
  let pwr = @abtest.power_proportion(0.10, 0.11, s.n_control, s.n_treatment)
  assert_true(pwr >= 0.80 && pwr < 0.805)
}

///|
test "sample_size_mean and power_mean consistency with unequal allocation" {
  // std=25, mde=5, alpha=0.05, power=0.90, 2:1 treatment:control split
  let s = @abtest.sample_size_mean(25.0, 5.0, power=0.90, ratio=2.0)
  assert_eq(s.n_treatment, s.n_control * 2)
  let pwr = @abtest.power_mean(25.0, 5.0, s.n_control, s.n_treatment)
  assert_true(pwr >= 0.90 && pwr < 0.905)
}
