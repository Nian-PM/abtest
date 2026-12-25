///|
/// Computes Beta(a, b) PDF stably in log space.
fn beta_pdf(x : Double, a : Double, b : Double) -> Double raise AbTestError {
  if x <= 0.0 || x >= 1.0 {
    return 0.0
  }
  let log_density = (a - 1.0) * @math.ln(x) +
    (b - 1.0) * @math.ln(1.0 - x) -
    ln_beta(a, b)
  @math.exp(log_density)
}

///|
/// Integrates `f` over `[lo, hi]` using composite Simpson's rule with `n` even panels.
fn simpson_integrate(
  lo : Double,
  hi : Double,
  panels : Int32,
  f : (Double) -> Double raise AbTestError,
) -> Double raise AbTestError {
  if hi <= lo {
    return 0.0
  }
  let n = if panels % 2 == 0 { panels } else { panels + 1 }
  let h = (hi - lo) / n.to_double()
  let mut sum = f(lo) + f(hi)
  for i = 1; i < n; i = i + 1 {
    let x = lo + i.to_double() * h
    let coeff = if i % 2 == 0 { 2.0 } else { 4.0 }
    sum = sum + coeff * f(x)
  }
  sum * h / 3.0
}

///|
/// Computes a tight high-probability support interval `[lo, hi]` for Beta(a, b)
/// so numerical integration remains accurate even for sharp large-sample posteriors.
fn beta_integration_bounds(a : Double, b : Double) -> (Double, Double) {
  let mean = a / (a + b)
  let std = (a * b / ((a + b) * (a + b) * (a + b + 1.0))).sqrt()
  let eps = 1.0e-12
  let lo = if mean - 8.0 * std > eps { mean - 8.0 * std } else { eps }
  let hi = if mean + 8.0 * std < 1.0 - eps {
    mean + 8.0 * std
  } else {
    1.0 - eps
  }
  (lo, hi)
}

///|
/// Performs exact deterministic Beta-Binomial Bayesian A/B test comparing variant B
/// against control A using analytical inner Beta integrals and composite Simpson
/// quadrature (zero Monte Carlo noise).
///
/// Defaults to an uninformative Beta(1, 1) prior and 95% equal-tailed credible intervals.
pub fn bayesian_ab_beta(
  conversions_a : Int32,
  visitors_a : Int32,
  conversions_b : Int32,
  visitors_b : Int32,
  prior_alpha~ : Double = 1.0,
  prior_beta~ : Double = 1.0,
  credible_level~ : Double = 0.95,
) -> BayesianAbResult raise AbTestError {
  if !is_finite(prior_alpha) ||
    !is_finite(prior_beta) ||
    prior_alpha <= 0.0 ||
    prior_beta <= 0.0 {
    raise InvalidInput("prior_alpha and prior_beta must be finite and positive")
  }
  if !is_finite(credible_level) ||
    credible_level <= 0.0 ||
    credible_level >= 1.0 {
    raise InvalidInput("credible_level must lie strictly in (0, 1)")
  }
  if visitors_a <= 0 || visitors_b <= 0 {
    raise InvalidInput("visitors_a and visitors_b must be positive")
  }
  if conversions_a < 0 ||
    conversions_a > visitors_a ||
    conversions_b < 0 ||
    conversions_b > visitors_b {
    raise InvalidInput("conversions must lie in [0, visitors]")
  }
  let aa = prior_alpha + conversions_a.to_double()
  let ba = prior_beta + (visitors_a - conversions_a).to_double()
  let ab = prior_alpha + conversions_b.to_double()
  let bb = prior_beta + (visitors_b - conversions_b).to_double()
  let mean_a = aa / (aa + ba)
  let mean_b = ab / (ab + bb)
  let (lo_b, hi_b) = beta_integration_bounds(ab, bb)
  let (lo_a, hi_a) = beta_integration_bounds(aa, ba)
  // P(p_B > p_A) = \int f_B(x) * F_A(x) dx
  let prob_b_beats_a_raw = simpson_integrate(lo_b, hi_b, 400, x => {
    beta_pdf(x, ab, bb) * reg_incomplete_beta(aa, ba, x)
  })
  let prob_b_beats_a = if prob_b_beats_a_raw < 0.0 {
    0.0
  } else if prob_b_beats_a_raw > 1.0 {
    1.0
  } else {
    prob_b_beats_a_raw
  }
  // E[max(p_A - p_B, 0)] = \int f_B(x) * [mean_a * (1 - I_x(aa+1, ba)) - x * (1 - I_x(aa, ba))] dx
  let loss_b_raw = simpson_integrate(lo_b, hi_b, 400, x => {
    let tail_mean = mean_a * (1.0 - reg_incomplete_beta(aa + 1.0, ba, x))
    let tail_prob = 1.0 - reg_incomplete_beta(aa, ba, x)
    let inner = tail_mean - x * tail_prob
    beta_pdf(x, ab, bb) * (if inner > 0.0 { inner } else { 0.0 })
  })
  // E[max(p_B - p_A, 0)] = \int f_A(x) * [mean_b * (1 - I_x(ab+1, bb)) - x * (1 - I_x(ab, bb))] dx
  let loss_a_raw = simpson_integrate(lo_a, hi_a, 400, x => {
    let tail_mean = mean_b * (1.0 - reg_incomplete_beta(ab + 1.0, bb, x))
    let tail_prob = 1.0 - reg_incomplete_beta(ab, bb, x)
    let inner = tail_mean - x * tail_prob
    beta_pdf(x, aa, ba) * (if inner > 0.0 { inner } else { 0.0 })
  })
  let tail = (1.0 - credible_level) / 2.0
  let ci_a = ConfidenceInterval::{
    lower: beta_ppf(tail, aa, ba),
    upper: beta_ppf(1.0 - tail, aa, ba),
    level: credible_level,
  }
  let ci_b = ConfidenceInterval::{
    lower: beta_ppf(tail, ab, bb),
    upper: beta_ppf(1.0 - tail, ab, bb),
    level: credible_level,
  }
  BayesianAbResult::{
    posterior_alpha_a: aa,
    posterior_beta_a: ba,
    posterior_alpha_b: ab,
    posterior_beta_b: bb,
    posterior_mean_a: mean_a,
    posterior_mean_b: mean_b,
    prob_b_beats_a,
    expected_loss_choosing_b: if loss_b_raw < 0.0 {
      0.0
    } else {
      loss_b_raw
    },
    expected_loss_choosing_a: if loss_a_raw < 0.0 {
      0.0
    } else {
      loss_a_raw
    },
    credible_interval_a: ci_a,
    credible_interval_b: ci_b,
  }
}
