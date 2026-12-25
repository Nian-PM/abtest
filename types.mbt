///|
/// Errors returned by statistical tests and calculators when inputs violate
/// mathematical or statistical preconditions.
#derive(Eq, Debug)
pub(all) suberror AbTestError {
  InvalidInput(String)
  InsufficientData(String)
  ZeroVariance(String)
  DimensionMismatch(String)
}

///|
/// Direction of the alternative hypothesis.
#derive(Eq, Debug)
pub(all) enum Alternative {
  TwoSided
  Less
  Greater
}

///|
/// Two-sided confidence or credible interval at a given confidence level.
#derive(Eq, Debug)
pub(all) struct ConfidenceInterval {
  lower : Double
  upper : Double
  level : Double
}

///|
/// Unified result structure for frequentist hypothesis tests.
#derive(Debug)
pub(all) struct HypothesisTestResult {
  statistic : Double
  p_value : Double
  df : Double?
  effect_size : Double
  standard_error : Double
  confidence_interval : ConfidenceInterval
  significant : Bool
  alpha : Double
  alternative : Alternative
}

///|
/// Result structure for two-proportion A/B tests.
#derive(Debug)
pub(all) struct ProportionTestResult {
  rate_a : Double
  rate_b : Double
  absolute_diff : Double
  relative_lift : Double?
  z_statistic : Double
  p_value : Double
  standard_error : Double
  confidence_interval : ConfidenceInterval
  significant : Bool
  alpha : Double
  alternative : Alternative
}

///|
/// Result structure for chi-square goodness-of-fit, independence, and SRM tests.
#derive(Debug)
pub(all) struct ChiSquareResult {
  statistic : Double
  p_value : Double
  df : Int32
  cramers_v : Double?
  significant : Bool
  alpha : Double
}

///|
/// Result structure for sample size estimation.
#derive(Eq, Debug)
pub(all) struct SampleSizeResult {
  n_control : Int32
  n_treatment : Int32
  total : Int32
  alpha : Double
  power : Double
}

///|
/// Result structure for CUPED variance reduction adjustment.
#derive(Debug)
pub(all) struct CupedAdjustment {
  theta : Double
  control_adjusted : Array[Double]
  treatment_adjusted : Array[Double]
  variance_reduction : Double
}

///|
/// Result structure for CUPED-adjusted two-sample t-test.
#derive(Debug)
pub(all) struct CupedTestResult {
  theta : Double
  variance_reduction : Double
  raw_test : HypothesisTestResult
  adjusted_test : HypothesisTestResult
}

///|
/// Result structure for multiple hypothesis testing corrections.
#derive(Debug)
pub(all) struct MultipleTestResult {
  adjusted_p_values : Array[Double]
  rejected : Array[Bool]
  alpha : Double
}

///|
/// Result structure for Beta-Binomial Bayesian A/B testing.
#derive(Debug)
pub(all) struct BayesianAbResult {
  posterior_alpha_a : Double
  posterior_beta_a : Double
  posterior_alpha_b : Double
  posterior_beta_b : Double
  posterior_mean_a : Double
  posterior_mean_b : Double
  prob_b_beats_a : Double
  expected_loss_choosing_b : Double
  expected_loss_choosing_a : Double
  credible_interval_a : ConfidenceInterval
  credible_interval_b : ConfidenceInterval
}

///|
/// Validates that significance level `alpha` lies strictly in (0, 1).
fn validate_alpha(alpha : Double) -> Unit raise AbTestError {
  if alpha.is_nan() || alpha <= 0.0 || alpha >= 1.0 {
    raise InvalidInput("alpha must be strictly between 0 and 1")
  }
}

///|
/// Validates that statistical power lies strictly in (0, 1).
fn validate_power(power : Double) -> Unit raise AbTestError {
  if power.is_nan() || power <= 0.0 || power >= 1.0 {
    raise InvalidInput("power must be strictly between 0 and 1")
  }
}

///|
/// Checks whether a floating-point number is finite (not NaN and not Inf).
fn is_finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}
