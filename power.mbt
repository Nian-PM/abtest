///|
/// Computes required per-group sample sizes for a two-sided two-proportion A/B test.
/// - `baseline_rate`: baseline conversion rate in (0, 1)
/// - `mde`: minimum detectable effect (absolute by default, or relative when `relative = true`)
/// - `ratio`: allocation ratio `n_treatment / n_control` (defaults to 1.0 for 50/50 split)
pub fn sample_size_proportion(
  baseline_rate : Double,
  mde : Double,
  alpha~ : Double = 0.05,
  power~ : Double = 0.8,
  ratio~ : Double = 1.0,
  relative~ : Bool = false,
) -> SampleSizeResult raise AbTestError {
  validate_alpha(alpha)
  validate_power(power)
  if !is_finite(baseline_rate) || baseline_rate <= 0.0 || baseline_rate >= 1.0 {
    raise InvalidInput("baseline_rate must lie strictly in (0, 1)")
  }
  if !is_finite(mde) || mde == 0.0 {
    raise InvalidInput("mde must be finite and non-zero")
  }
  if !is_finite(ratio) || ratio <= 0.0 {
    raise InvalidInput("ratio must be finite and positive")
  }
  let p1 = baseline_rate
  let p2 = if relative { p1 * (1.0 + mde) } else { p1 + mde }
  if p2 <= 0.0 || p2 >= 1.0 {
    raise InvalidInput("implied treatment rate must lie strictly in (0, 1)")
  }
  let delta = (p2 - p1).abs()
  let z_alpha = normal_ppf(1.0 - alpha / 2.0)
  let z_beta = normal_ppf(power)
  let p_bar = (p1 + ratio * p2) / (1.0 + ratio)
  let term1 = z_alpha * (p_bar * (1.0 - p_bar) * (1.0 + 1.0 / ratio)).sqrt()
  let term2 = z_beta * (p1 * (1.0 - p1) + p2 * (1.0 - p2) / ratio).sqrt()
  let num = term1 + term2
  let n1 = @math.ceil(num * num / (delta * delta)).to_int()
  let n2 = @math.ceil(n1.to_double() * ratio).to_int()
  SampleSizeResult::{
    n_control: n1,
    n_treatment: n2,
    total: n1 + n2,
    alpha,
    power,
  }
}

///|
/// Computes statistical power for a two-sided two-proportion z-test given sample sizes.
pub fn power_proportion(
  baseline_rate : Double,
  variant_rate : Double,
  n_control : Int32,
  n_treatment : Int32,
  alpha~ : Double = 0.05,
) -> Double raise AbTestError {
  validate_alpha(alpha)
  if !is_finite(baseline_rate) ||
    !is_finite(variant_rate) ||
    baseline_rate <= 0.0 ||
    baseline_rate >= 1.0 ||
    variant_rate <= 0.0 ||
    variant_rate >= 1.0 {
    raise InvalidInput("rates must lie strictly in (0, 1)")
  }
  if n_control <= 0 || n_treatment <= 0 {
    raise InvalidInput("sample sizes must be positive")
  }
  let n1 = n_control.to_double()
  let n2 = n_treatment.to_double()
  let p1 = baseline_rate
  let p2 = variant_rate
  let p_bar = (n1 * p1 + n2 * p2) / (n1 + n2)
  let se0 = (p_bar * (1.0 - p_bar) * (1.0 / n1 + 1.0 / n2)).sqrt()
  let se1 = (p1 * (1.0 - p1) / n1 + p2 * (1.0 - p2) / n2).sqrt()
  let z_alpha = normal_ppf(1.0 - alpha / 2.0)
  let delta = (p2 - p1).abs()
  let upper = (delta - z_alpha * se0) / se1
  let lower = (-delta - z_alpha * se0) / se1
  normal_cdf(upper) + normal_cdf(lower)
}

///|
/// Computes required per-group sample sizes for a two-sided difference-in-means
/// A/B test using normal approximation.
pub fn sample_size_mean(
  std_dev : Double,
  mde : Double,
  alpha~ : Double = 0.05,
  power~ : Double = 0.8,
  ratio~ : Double = 1.0,
) -> SampleSizeResult raise AbTestError {
  validate_alpha(alpha)
  validate_power(power)
  if !is_finite(std_dev) || std_dev <= 0.0 {
    raise InvalidInput("std_dev must be finite and positive")
  }
  if !is_finite(mde) || mde == 0.0 {
    raise InvalidInput("mde must be finite and non-zero")
  }
  if !is_finite(ratio) || ratio <= 0.0 {
    raise InvalidInput("ratio must be finite and positive")
  }
  let z_alpha = normal_ppf(1.0 - alpha / 2.0)
  let z_beta = normal_ppf(power)
  let z_sum = z_alpha + z_beta
  let n1_f = (1.0 + 1.0 / ratio) *
    (std_dev * z_sum / mde.abs()) *
    (std_dev * z_sum / mde.abs())
  let n1 = @math.ceil(n1_f).to_int()
  let n2 = @math.ceil(n1.to_double() * ratio).to_int()
  SampleSizeResult::{
    n_control: n1,
    n_treatment: n2,
    total: n1 + n2,
    alpha,
    power,
  }
}

///|
/// Computes statistical power for a two-sided difference-in-means test given sample sizes.
pub fn power_mean(
  std_dev : Double,
  diff : Double,
  n_control : Int32,
  n_treatment : Int32,
  alpha~ : Double = 0.05,
) -> Double raise AbTestError {
  validate_alpha(alpha)
  if !is_finite(std_dev) || std_dev <= 0.0 {
    raise InvalidInput("std_dev must be finite and positive")
  }
  if !is_finite(diff) {
    raise InvalidInput("diff must be finite")
  }
  if n_control <= 0 || n_treatment <= 0 {
    raise InvalidInput("sample sizes must be positive")
  }
  let se = std_dev *
    (1.0 / n_control.to_double() + 1.0 / n_treatment.to_double()).sqrt()
  let z_alpha = normal_ppf(1.0 - alpha / 2.0)
  let ncp = diff.abs() / se
  normal_cdf(ncp - z_alpha) + normal_cdf(-ncp - z_alpha)
}
