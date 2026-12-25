///|
/// Computes the arithmetic mean of a non-empty array of finite values.
pub fn mean(xs : Array[Double]) -> Double raise AbTestError {
  let n = xs.length()
  if n == 0 {
    raise InsufficientData("mean requires at least 1 observation")
  }
  let mut m = 0.0
  for i = 0; i < n; i = i + 1 {
    let x = xs[i]
    if !is_finite(x) {
      raise InvalidInput("mean received non-finite value")
    }
    m = m + (x - m) / (i + 1).to_double()
  }
  m
}

///|
/// Computes variance using Welford's numerically stable one-pass algorithm.
/// Defaults to unbiased sample variance (`ddof = 1`).
pub fn variance(
  xs : Array[Double],
  ddof~ : Int32 = 1,
) -> Double raise AbTestError {
  let n = xs.length()
  if ddof < 0 {
    raise InvalidInput("ddof must be non-negative")
  }
  if n <= ddof {
    raise InsufficientData("variance requires strictly more samples than ddof")
  }
  let mut m = 0.0
  let mut m2 = 0.0
  for i = 0; i < n; i = i + 1 {
    let x = xs[i]
    if !is_finite(x) {
      raise InvalidInput("variance received non-finite value")
    }
    let delta = x - m
    m = m + delta / (i + 1).to_double()
    let delta2 = x - m
    m2 = m2 + delta * delta2
  }
  m2 / (n - ddof).to_double()
}

///|
/// Computes standard deviation (defaults to unbiased sample std dev, `ddof = 1`).
pub fn std_dev(
  xs : Array[Double],
  ddof~ : Int32 = 1,
) -> Double raise AbTestError {
  variance(xs, ddof~).sqrt()
}

///|
/// Computes covariance between paired observations `xs` and `ys`.
/// Defaults to unbiased sample covariance (`ddof = 1`).
pub fn covariance(
  xs : Array[Double],
  ys : Array[Double],
  ddof~ : Int32 = 1,
) -> Double raise AbTestError {
  let n = xs.length()
  if n != ys.length() {
    raise DimensionMismatch("covariance requires arrays of equal length")
  }
  if ddof < 0 {
    raise InvalidInput("ddof must be non-negative")
  }
  if n <= ddof {
    raise InsufficientData(
      "covariance requires strictly more samples than ddof",
    )
  }
  let mut mx = 0.0
  let mut my = 0.0
  let mut c = 0.0
  for i = 0; i < n; i = i + 1 {
    let x = xs[i]
    let y = ys[i]
    if !is_finite(x) || !is_finite(y) {
      raise InvalidInput("covariance received non-finite value")
    }
    let k = (i + 1).to_double()
    let dx = x - mx
    mx = mx + dx / k
    my = my + (y - my) / k
    c = c + dx * (y - my)
  }
  c / (n - ddof).to_double()
}

///|
/// Computes Cohen's d standardized effect size for `(treatment - control)` using
/// pooled sample standard deviation.
pub fn cohens_d(
  control : Array[Double],
  treatment : Array[Double],
) -> Double raise AbTestError {
  let n1 = control.length()
  let n2 = treatment.length()
  if n1 < 2 || n2 < 2 {
    raise InsufficientData(
      "cohens_d requires at least 2 observations per group",
    )
  }
  let m1 = mean(control)
  let m2 = mean(treatment)
  let v1 = variance(control)
  let v2 = variance(treatment)
  let pooled_var = ((n1 - 1).to_double() * v1 + (n2 - 1).to_double() * v2) /
    (n1 + n2 - 2).to_double()
  if pooled_var <= 0.0 {
    raise ZeroVariance("cohens_d undefined when pooled variance is zero")
  }
  (m2 - m1) / pooled_var.sqrt()
}

///|
/// Performs Welch's unequal-variances two-sample t-test from summary statistics.
/// Effect size is measured as `mean_treatment - mean_control`.
pub fn welch_t_test_summary(
  mean_control : Double,
  std_control : Double,
  n_control : Int32,
  mean_treatment : Double,
  std_treatment : Double,
  n_treatment : Int32,
  alpha~ : Double = 0.05,
  alternative~ : Alternative = TwoSided,
) -> HypothesisTestResult raise AbTestError {
  validate_alpha(alpha)
  if !is_finite(mean_control) ||
    !is_finite(mean_treatment) ||
    !is_finite(std_control) ||
    !is_finite(std_treatment) {
    raise InvalidInput("summary statistics must be finite")
  }
  if std_control < 0.0 || std_treatment < 0.0 {
    raise InvalidInput("standard deviations must be non-negative")
  }
  if n_control < 2 || n_treatment < 2 {
    raise InsufficientData(
      "Welch's t-test requires at least 2 samples per group",
    )
  }
  let n1 = n_control.to_double()
  let n2 = n_treatment.to_double()
  let se1_sq = std_control * std_control / n1
  let se2_sq = std_treatment * std_treatment / n2
  let se_sq = se1_sq + se2_sq
  if se_sq <= 0.0 {
    raise ZeroVariance("combined standard error is zero")
  }
  let se = se_sq.sqrt()
  let diff = mean_treatment - mean_control
  let t_stat = diff / se
  // Welch-Satterthwaite effective degrees of freedom
  let denom = se1_sq * se1_sq / (n1 - 1.0) + se2_sq * se2_sq / (n2 - 1.0)
  let df = se_sq * se_sq / denom
  let cdf = student_t_cdf(t_stat, df)
  let p_value = match alternative {
    TwoSided => {
      let tail = if t_stat >= 0.0 { 1.0 - cdf } else { cdf }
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
  let t_crit = student_t_ppf(1.0 - alpha / 2.0, df)
  let ci = ConfidenceInterval::{
    lower: diff - t_crit * se,
    upper: diff + t_crit * se,
    level: 1.0 - alpha,
  }
  HypothesisTestResult::{
    statistic: t_stat,
    p_value,
    df: Some(df),
    effect_size: diff,
    standard_error: se,
    confidence_interval: ci,
    significant: p_value < alpha,
    alpha,
    alternative,
  }
}

///|
/// Performs Welch's two-sample t-test on raw control and treatment samples.
/// Positive `effect_size` and `statistic` indicate `treatment > control`.
pub fn welch_t_test(
  control : Array[Double],
  treatment : Array[Double],
  alpha~ : Double = 0.05,
  alternative~ : Alternative = TwoSided,
) -> HypothesisTestResult raise AbTestError {
  if control.length() < 2 || treatment.length() < 2 {
    raise InsufficientData(
      "Welch's t-test requires at least 2 samples per group",
    )
  }
  let m1 = mean(control)
  let s1 = std_dev(control)
  let m2 = mean(treatment)
  let s2 = std_dev(treatment)
  welch_t_test_summary(
    m1,
    s1,
    control.length(),
    m2,
    s2,
    treatment.length(),
    alpha~,
    alternative~,
  )
}
