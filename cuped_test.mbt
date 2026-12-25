///|
test "cuped_t_test substantially reduces standard error when covariate correlates" {
  // Strongly correlated pre-experiment spending X and post-experiment spending Y
  // True treatment lift is +1.5 on every user, masked by high baseline user heterogeneity
  let control_x = [10.0, 20.0, 30.0, 40.0, 50.0, 60.0, 70.0, 80.0]
  let control_y = [10.2, 19.7, 30.5, 39.8, 50.1, 60.4, 69.6, 80.3]
  let treatment_x = [11.0, 19.0, 31.0, 39.0, 51.0, 59.0, 71.0, 79.0]
  let treatment_y = [12.4, 20.8, 32.3, 40.6, 52.7, 60.2, 72.6, 80.5]
  let res = @abtest.cuped_t_test(control_x, control_y, treatment_x, treatment_y)
  // Raw test cannot detect +1.5 amid std ~ 24.5
  assert_true(!res.raw_test.significant)
  // CUPED removes almost all baseline variance (>99%) and cleanly detects +1.5
  assert_true(res.theta > 0.95 && res.theta < 1.05)
  assert_true(res.variance_reduction > 0.99)
  assert_true(
    res.adjusted_test.standard_error < res.raw_test.standard_error * 0.1,
  )
  assert_true(res.adjusted_test.significant)
  assert_close(res.adjusted_test.effect_size, 1.4375, 0.2)
}
