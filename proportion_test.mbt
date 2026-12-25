///|
test "wilson_interval handles extreme proportions cleanly" {
  // 0 successes out of 100 should still give a non-degenerate upper bound > 0
  let ci0 = @abtest.wilson_interval(0, 100)
  assert_close(ci0.lower, 0.0, 1.0e-12)
  assert_true(ci0.upper > 0.03 && ci0.upper < 0.04)
  // 50 out of 100 symmetric around 0.5
  let ci50 = @abtest.wilson_interval(50, 100)
  assert_close(ci50.lower + ci50.upper, 1.0, 1.0e-12)
  assert_close(ci50.lower, 0.4038315, 1.0e-5)
  assert_close(ci50.upper, 0.5961685, 1.0e-5)
}

///|
test "two_proportion_z_test and newcombe_interval on conversion A/B test" {
  // Control: 1000 / 10000 (10.0%), Treatment: 1120 / 10000 (11.2%)
  let res = @abtest.two_proportion_z_test(1000, 10000, 1120, 10000)
  assert_close(res.rate_a, 0.10, 1.0e-12)
  assert_close(res.rate_b, 0.112, 1.0e-12)
  assert_close(res.absolute_diff, 0.012, 1.0e-12)
  match res.relative_lift {
    Some(lift) => assert_close(lift, 0.12, 1.0e-12)
    None => fail("expected relative lift")
  }
  // Pooled p = 0.106, se = sqrt(0.106 * 0.894 * 0.0002) = 0.00435348136...
  assert_close(res.z_statistic, 2.756414697, 1.0e-6)
  assert_close(res.p_value, 0.00584385, 1.0e-5)
  assert_true(res.significant)
  // Newcombe interval should closely agree and exclude 0
  let nci = @abtest.newcombe_interval(1000, 10000, 1120, 10000)
  assert_true(nci.lower > 0.0)
  assert_true(nci.upper > res.absolute_diff)
}
