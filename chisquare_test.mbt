///|
test "check_srm catches broken traffic split and passes balanced split" {
  // Healthy 50/50 traffic split
  let ok = @abtest.check_srm([50120, 49880], [0.5, 0.5])
  assert_true(!ok.significant)
  assert_eq(ok.df, 1)
  // Broken 50/50 traffic split (classic SRM alert)
  let bad = @abtest.check_srm([51000, 49000], [1.0, 1.0])
  // chi2 = (1000^2/50000) * 2 = 40.0 => p ~ 2.5e-10
  assert_close(bad.statistic, 40.0, 1.0e-12)
  assert_true(bad.p_value < 1.0e-9)
  assert_true(bad.significant)
}

///|
test "chi_square_independence on 3x2 multi-variant experiment" {
  // 3 variants x (converted, not converted)
  let table : Array[Array[Double]] = [
    [100.0, 900.0],
    [130.0, 870.0],
    [160.0, 840.0],
  ]
  let res = @abtest.chi_square_independence(table)
  assert_eq(res.df, 2)
  assert_close(res.statistic, 18000.0 / 1131.0, 1.0e-12)
  assert_true(res.p_value < 0.001)
  assert_true(res.significant)
  match res.cramers_v {
    Some(v) => assert_true(v > 0.07 && v < 0.08)
    None => fail("expected Cramer's V")
  }
}
