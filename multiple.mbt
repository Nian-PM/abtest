///|
/// Validates an array of raw p-values in [0, 1].
fn validate_p_values(p_values : Array[Double]) -> Unit raise AbTestError {
  if p_values.length() == 0 {
    raise InsufficientData("p_values must not be empty")
  }
  for i = 0; i < p_values.length(); i = i + 1 {
    let p = p_values[i]
    if !is_finite(p) || p < 0.0 || p > 1.0 {
      raise InvalidInput("all p-values must lie in [0, 1]")
    }
  }
}

///|
/// Returns indices sorted in ascending order of `values` using stable insertion sort.
fn argsort_asc(values : Array[Double]) -> Array[Int32] {
  let n = values.length()
  let idx : Array[Int32] = Array::make(n, 0)
  for i = 0; i < n; i = i + 1 {
    idx[i] = i
  }
  for i = 1; i < n; i = i + 1 {
    let key_idx = idx[i]
    let key_val = values[key_idx]
    let mut j = i - 1
    while j >= 0 && values[idx[j]] > key_val {
      idx[j + 1] = idx[j]
      j = j - 1
    }
    idx[j + 1] = key_idx
  }
  idx
}

///|
/// Applies Bonferroni FWER correction: `p_adj[i] = min(1, m * p[i])`.
pub fn bonferroni_adjust(
  p_values : Array[Double],
  alpha~ : Double = 0.05,
) -> MultipleTestResult raise AbTestError {
  validate_alpha(alpha)
  validate_p_values(p_values)
  let m = p_values.length()
  let m_d = m.to_double()
  let adj : Array[Double] = Array::make(m, 0.0)
  let rej : Array[Bool] = Array::make(m, false)
  for i = 0; i < m; i = i + 1 {
    let v = p_values[i] * m_d
    let clipped = if v > 1.0 { 1.0 } else { v }
    adj[i] = clipped
    rej[i] = clipped < alpha
  }
  MultipleTestResult::{ adjusted_p_values: adj, rejected: rej, alpha, }
}

///|
/// Applies Holm-Bonferroni step-down FWER correction (uniformly more powerful
/// than plain Bonferroni while controlling family-wise error rate).
pub fn holm_bonferroni_adjust(
  p_values : Array[Double],
  alpha~ : Double = 0.05,
) -> MultipleTestResult raise AbTestError {
  validate_alpha(alpha)
  validate_p_values(p_values)
  let m = p_values.length()
  let order = argsort_asc(p_values)
  let adj : Array[Double] = Array::make(m, 0.0)
  let rej : Array[Bool] = Array::make(m, false)
  let mut running_max = 0.0
  for rank = 0; rank < m; rank = rank + 1 {
    let orig = order[rank]
    let scaled = (m - rank).to_double() * p_values[orig]
    if scaled > running_max {
      running_max = scaled
    }
    let clipped = if running_max > 1.0 { 1.0 } else { running_max }
    adj[orig] = clipped
    rej[orig] = clipped < alpha
  }
  MultipleTestResult::{ adjusted_p_values: adj, rejected: rej, alpha, }
}

///|
/// Applies Benjamini-Hochberg step-up procedure to control the False Discovery
/// Rate (FDR), returning monotonic adjusted q-values in the original input order.
pub fn benjamini_hochberg_adjust(
  p_values : Array[Double],
  alpha~ : Double = 0.05,
) -> MultipleTestResult raise AbTestError {
  validate_alpha(alpha)
  validate_p_values(p_values)
  let m = p_values.length()
  let m_d = m.to_double()
  let order = argsort_asc(p_values)
  let adj : Array[Double] = Array::make(m, 0.0)
  let rej : Array[Bool] = Array::make(m, false)
  let mut running_min = 1.0
  for k = m - 1; k >= 0; k = k - 1 {
    let orig = order[k]
    let scaled = p_values[orig] * m_d / (k + 1).to_double()
    if scaled < running_min {
      running_min = scaled
    }
    let clipped = if running_min > 1.0 { 1.0 } else { running_min }
    adj[orig] = clipped
    rej[orig] = clipped < alpha
  }
  MultipleTestResult::{ adjusted_p_values: adj, rejected: rej, alpha, }
}
