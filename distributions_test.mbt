///|
fn assert_close(actual : Double, expected : Double, tol : Double) -> Unit raise {
  let diff = (actual - expected).abs()
  if diff > tol {
    fail("expected \{expected} ± \{tol}, got \{actual} (diff=\{diff})")
  }
}

///|
test "ln_gamma and erf reference values" {
  // Gamma(1) = 1 => ln(1) = 0
  assert_close(@abtest.ln_gamma(1.0), 0.0, 1.0e-12)
  // Gamma(5) = 24 => ln(24) = 3.1780538303479458
  assert_close(@abtest.ln_gamma(5.0), 3.1780538303479458, 1.0e-12)
  // Gamma(0.5) = sqrt(pi) => ln(sqrt(pi)) = 0.5723649429247001
  assert_close(@abtest.ln_gamma(0.5), 0.5723649429247001, 1.0e-12)
  assert_close(@abtest.erf(0.0), 0.0, 1.0e-12)
  assert_close(@abtest.erf(1.0), 0.8427007929497149, 1.0e-10)
  assert_close(@abtest.erf(-1.0), -0.8427007929497149, 1.0e-10)
  assert_close(@abtest.erfc(2.0), 0.004677734981047266, 1.0e-10)
}

///|
test "normal CDF and PPF accuracy against standard tables" {
  assert_close(@abtest.normal_cdf(0.0), 0.5, 1.0e-12)
  assert_close(@abtest.normal_cdf(1.959963984540054), 0.975, 1.0e-10)
  assert_close(@abtest.normal_cdf(-1.959963984540054), 0.025, 1.0e-10)
  assert_close(@abtest.normal_ppf(0.5), 0.0, 1.0e-12)
  assert_close(@abtest.normal_ppf(0.975), 1.959963984540054, 1.0e-9)
  assert_close(@abtest.normal_ppf(0.995), 2.5758293035489004, 1.0e-9)
  assert_close(@abtest.normal_ppf(0.001), -3.090232306167813, 1.0e-9)
  // Round-trip check
  for p in [0.0001, 0.01, 0.1, 0.25, 0.75, 0.9, 0.99, 0.9999] {
    let z = @abtest.normal_ppf(p)
    assert_close(@abtest.normal_cdf(z), p, 1.0e-10)
  }
}

///|
test "student t CDF and PPF reference values" {
  // t_{0.975, df=10} = 2.2281388519649385
  assert_close(@abtest.student_t_ppf(0.975, 10.0), 2.2281388519649385, 1.0e-8)
  assert_close(@abtest.student_t_cdf(2.2281388519649385, 10.0), 0.975, 1.0e-8)
  // Non-integer Welch-Satterthwaite df = 17.34
  let q = @abtest.student_t_ppf(0.975, 17.34)
  assert_close(@abtest.student_t_cdf(q, 17.34), 0.975, 1.0e-8)
  // Cauchy (df=1): t_{0.75, 1} = 1.0
  assert_close(@abtest.student_t_cdf(1.0, 1.0), 0.75, 1.0e-10)
  assert_close(@abtest.student_t_ppf(0.75, 1.0), 1.0, 1.0e-8)
}

///|
test "chi-square CDF/SF and beta PPF reference values" {
  // chi2(df=1): P(X >= 3.841458820694124) = 0.05
  assert_close(@abtest.chi_square_sf(3.841458820694124, 1.0), 0.05, 1.0e-8)
  assert_close(@abtest.chi_square_cdf(3.841458820694124, 1.0), 0.95, 1.0e-8)
  // chi2(df=5): P(X >= 11.070497693516351) = 0.05
  assert_close(@abtest.chi_square_sf(11.070497693516351, 5.0), 0.05, 1.0e-8)
  // Beta(2, 5) median and round-trip
  let med = @abtest.beta_ppf(0.5, 2.0, 5.0)
  assert_close(@abtest.beta_cdf(med, 2.0, 5.0), 0.5, 1.0e-9)
}
