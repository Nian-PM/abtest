///|
/// Computes the Wilson score confidence interval for a single binomial proportion.
/// Superior to the Wald interval near 0% or 100% conversion rates and for small samples.
pub fn wilson_interval(
  successes : Int32,
  trials : Int32,
  alpha~ : Double = 0.05,
) -> ConfidenceInterval raise AbTestError {
  validate_alpha(alpha)
  if trials <= 0 {
    raise InvalidInput("trials must be a positive integer")
  }
  if successes < 0 || successes > trials {
    raise InvalidInput("successes must satisfy 0 <= successes <= trials")
  }
  let n = trials.to_double()
  let p = successes.to_double() / n
  let z = normal_ppf(1.0 - alpha / 2.0)
  let z2 = z * z
  let denom = 1.0 + z2 / n
  let center = (p + z2 / (2.0 * n)) / denom
  let half = z * (p * (1.0 - p) / n + z2 / (4.0 * n * n)).sqrt() / denom
  let lower = if center - half < 0.0 { 0.0 } else { center - half }
  let upper = if center + half > 1.0 { 1.0 } else { center + half }
  ConfidenceInterval::{ lower, upper, level: 1.0 - alpha, }
}

///|
/// Computes the Newcombe-Wilson hybrid score confidence interval for the
/// difference between two independent proportions `p_b - p_a`.
pub fn newcombe_interval(
  conversions_a : Int32,
  visitors_a : Int32,
  conversions_b : Int32,
  visitors_b : Int32,
  alpha~ : Double = 0.05,
) -> ConfidenceInterval raise AbTestError {
  let ci_a = wilson_interval(conversions_a, visitors_a, alpha~)
  let ci_b = wilson_interval(conversions_b, visitors_b, alpha~)
  let p_a = conversions_a.to_double() / visitors_a.to_double()
  let p_b = conversions_b.to_double() / visitors_b.to_double()
  let diff = p_b - p_a
  let delta_lo = ((p_b - ci_b.lower) * (p_b - ci_b.lower) +
  (ci_a.upper - p_a) * (ci_a.upper - p_a)).sqrt()
  let delta_hi = ((ci_b.upper - p_b) * (ci_b.upper - p_b) +
  (p_a - ci_a.lower) * (p_a - ci_a.lower)).sqrt()
  let lower = if diff - delta_lo < -1.0 { -1.0 } else { diff - delta_lo }
  let upper = if diff + delta_hi > 1.0 { 1.0 } else { diff + delta_hi }
  ConfidenceInterval::{ lower, upper, level: 1.0 - alpha, }
}

///|
/// Performs a two-proportion z-test comparing variant B against control A.
/// Positive `absolute_diff` and `z_statistic` indicate `rate_b > rate_a`.
/// When `pooled` is true (default), the test statistic uses the pooled standard
/// error under H0 (`p_a = p_b`) while the confidence interval uses the unpooled SE.
pub fn two_proportion_z_test(
  conversions_a : Int32,
  visitors_a : Int32,
  conversions_b : Int32,
  visitors_b : Int32,
  alpha~ : Double = 0.05,
  alternative~ : Alternative = TwoSided,
  pooled~ : Bool = true,
) -> ProportionTestResult raise AbTestError {
  validate_alpha(alpha)
  if visitors_a <= 0 || visitors_b <= 0 {
    raise InvalidInput("visitors_a and visitors_b must be positive")
  }
  if conversions_a < 0 ||
    conversions_a > visitors_a ||
    conversions_b < 0 ||
    conversions_b > visitors_b {
    raise InvalidInput("conversions must lie in [0, visitors]")
  }
  let n_a = visitors_a.to_double()
  let n_b = visitors_b.to_double()
  let p_a = conversions_a.to_double() / n_a
  let p_b = conversions_b.to_double() / n_b
  let diff = p_b - p_a
  let se_unpooled = (p_a * (1.0 - p_a) / n_a + p_b * (1.0 - p_b) / n_b).sqrt()
  let se_test = if pooled {
    let p_pool = (conversions_a + conversions_b).to_double() / (n_a + n_b)
    (p_pool * (1.0 - p_pool) * (1.0 / n_a + 1.0 / n_b)).sqrt()
  } else {
    se_unpooled
  }
  if se_test <= 0.0 {
    raise ZeroVariance("pooled or unpooled standard error is zero")
  }
  let z_stat = diff / se_test
  let cdf = normal_cdf(z_stat)
  let p_value = match alternative {
    TwoSided => {
      let tail = if z_stat >= 0.0 { 1.0 - cdf } else { cdf }
      let p = 2.0 * tail
      if p > 1.0 {
        1.0
      } else {
        p
      }
    }
    Greater => 1.0 - cdf
    Less => cdf
  }
  let z_crit = normal_ppf(1.0 - alpha / 2.0)
  let ci = ConfidenceInterval::{
    lower: diff - z_crit * se_unpooled,
    upper: diff + z_crit * se_unpooled,
    level: 1.0 - alpha,
  }
  let rel_lift : Double? = if p_a > 0.0 { Some(diff / p_a) } else { None }
  ProportionTestResult::{
    rate_a: p_a,
    rate_b: p_b,
    absolute_diff: diff,
    relative_lift: rel_lift,
    z_statistic: z_stat,
    p_value,
    standard_error: se_test,
    confidence_interval: ci,
    significant: p_value < alpha,
    alpha,
    alternative,
  }
}
