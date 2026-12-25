///|
/// Computes the optimal CUPED covariate coefficient `theta = Cov(X, Y) / Var(X)`.
pub fn cuped_theta(
  pre_metric : Array[Double],
  post_metric : Array[Double],
) -> Double raise AbTestError {
  if pre_metric.length() != post_metric.length() {
    raise DimensionMismatch("pre_metric and post_metric must have equal length")
  }
  if pre_metric.length() < 2 {
    raise InsufficientData(
      "cuped_theta requires at least 2 paired observations",
    )
  }
  let var_x = variance(pre_metric)
  if var_x <= 0.0 {
    raise ZeroVariance("pre-experiment covariate has zero variance")
  }
  covariance(pre_metric, post_metric) / var_x
}

///|
/// Applies CUPED (Controlled-experiment Using Pre-Experiment Data, Deng et al. 2013)
/// variance reduction using a pooled `theta` estimated from both arms combined
/// so the treatment effect estimator remains unbiased.
pub fn cuped_adjust(
  control_x : Array[Double],
  control_y : Array[Double],
  treatment_x : Array[Double],
  treatment_y : Array[Double],
) -> CupedAdjustment raise AbTestError {
  let n_c = control_x.length()
  let n_t = treatment_x.length()
  if n_c != control_y.length() || n_t != treatment_y.length() {
    raise DimensionMismatch(
      "pre- and post-experiment arrays must match in length within each group",
    )
  }
  if n_c < 2 || n_t < 2 {
    raise InsufficientData("CUPED requires at least 2 observations per group")
  }
  let total = n_c + n_t
  let all_x : Array[Double] = Array::make(total, 0.0)
  let all_y : Array[Double] = Array::make(total, 0.0)
  for i = 0; i < n_c; i = i + 1 {
    all_x[i] = control_x[i]
    all_y[i] = control_y[i]
  }
  for i = 0; i < n_t; i = i + 1 {
    all_x[n_c + i] = treatment_x[i]
    all_y[n_c + i] = treatment_y[i]
  }
  let theta = cuped_theta(all_x, all_y)
  let mean_x = mean(all_x)
  let c_adj : Array[Double] = Array::make(n_c, 0.0)
  let t_adj : Array[Double] = Array::make(n_t, 0.0)
  for i = 0; i < n_c; i = i + 1 {
    c_adj[i] = control_y[i] - theta * (control_x[i] - mean_x)
  }
  for i = 0; i < n_t; i = i + 1 {
    t_adj[i] = treatment_y[i] - theta * (treatment_x[i] - mean_x)
  }
  let raw_var = variance(control_y) / n_c.to_double() +
    variance(treatment_y) / n_t.to_double()
  let adj_var = variance(c_adj) / n_c.to_double() +
    variance(t_adj) / n_t.to_double()
  let vr = if raw_var > 0.0 { 1.0 - adj_var / raw_var } else { 0.0 }
  CupedAdjustment::{
    theta,
    control_adjusted: c_adj,
    treatment_adjusted: t_adj,
    variance_reduction: vr,
  }
}

///|
/// Runs both the raw Welch's t-test and the CUPED-adjusted Welch's t-test,
/// returning side-by-side results along with estimated `theta` and variance reduction.
pub fn cuped_t_test(
  control_x : Array[Double],
  control_y : Array[Double],
  treatment_x : Array[Double],
  treatment_y : Array[Double],
  alpha~ : Double = 0.05,
  alternative~ : Alternative = TwoSided,
) -> CupedTestResult raise AbTestError {
  let raw_test = welch_t_test(control_y, treatment_y, alpha~, alternative~)
  let adj = cuped_adjust(control_x, control_y, treatment_x, treatment_y)
  let adjusted_test = welch_t_test(
    adj.control_adjusted,
    adj.treatment_adjusted,
    alpha~,
    alternative~,
  )
  CupedTestResult::{
    theta: adj.theta,
    variance_reduction: adj.variance_reduction,
    raw_test,
    adjusted_test,
  }
}
