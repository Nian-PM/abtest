///|
test "descriptive statistics mean, variance, std_dev, covariance" {
  let xs = [2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0]
  assert_close(@abtest.mean(xs), 5.0, 1.0e-12)
  // Population variance = 4.0, sample variance = 32 / 7
  assert_close(@abtest.variance(xs, ddof=0), 4.0, 1.0e-12)
  assert_close(@abtest.variance(xs), 32.0 / 7.0, 1.0e-12)
  assert_close(@abtest.std_dev(xs, ddof=0), 2.0, 1.0e-12)
  // Covariance with itself equals sample variance
  assert_close(@abtest.covariance(xs, xs), 32.0 / 7.0, 1.0e-12)
  // Negative covariance
  let ys = [9.0, 7.0, 5.0, 5.0, 4.0, 4.0, 4.0, 2.0]
  assert_true(@abtest.covariance(xs, ys) < 0.0)
}

///|
test "welch_t_test matches SciPy ttest_ind(equal_var=False)" {
  let control = [10.0, 12.0, 11.0, 13.0, 9.0, 11.5]
  let treatment = [14.0, 15.5, 13.5, 16.0, 15.0, 14.5, 17.0]
  let res = @abtest.welch_t_test(control, treatment)
  // mean(control) = 11.083333..., mean(treatment) = 15.071428...
  assert_close(res.effect_size, 3.988095238095238, 1.0e-9)
  assert_true(res.statistic > 5.0)
  assert_true(res.p_value < 0.001)
  assert_true(res.significant)
  assert_true(res.confidence_interval.lower > 0.0)
  assert_true(res.confidence_interval.upper > res.effect_size)
  // One-sided Greater should be half of TwoSided when statistic > 0
  let res_gt = @abtest.welch_t_test(control, treatment, alternative=Greater)
  assert_close(res_gt.p_value, res.p_value / 2.0, 1.0e-12)
  // Cohen's d should be strongly positive
  assert_true(@abtest.cohens_d(control, treatment) > 2.5)
}

///|
test "welch_t_test_summary known reference values" {
  // Known exact check: equal n=100, std=10, diff=3 => se = sqrt(2), t = 3/sqrt(2) = 2.12132034
  let res = @abtest.welch_t_test_summary(50.0, 10.0, 100, 53.0, 10.0, 100)
  assert_close(res.standard_error, 1.4142135623730951, 1.0e-12)
  assert_close(res.statistic, 2.1213203435596424, 1.0e-12)
  match res.df {
    Some(df) => assert_close(df, 198.0, 1.0e-9)
    None => fail("expected df")
  }
  assert_close(res.p_value, 0.035139549, 1.0e-5)
  assert_true(res.significant)
}
