///|
/// Performs Pearson's chi-square goodness-of-fit test comparing observed counts
/// against expected counts.
pub fn chi_square_gof(
  observed : Array[Double],
  expected : Array[Double],
  alpha~ : Double = 0.05,
) -> ChiSquareResult raise AbTestError {
  validate_alpha(alpha)
  let k = observed.length()
  if k != expected.length() {
    raise DimensionMismatch(
      "observed and expected arrays must have equal length",
    )
  }
  if k < 2 {
    raise InsufficientData(
      "chi-square goodness-of-fit requires at least 2 bins",
    )
  }
  let mut stat = 0.0
  for i = 0; i < k; i = i + 1 {
    let o = observed[i]
    let e = expected[i]
    if !is_finite(o) || !is_finite(e) || o < 0.0 || e <= 0.0 {
      raise InvalidInput("observed must be >= 0 and expected must be > 0")
    }
    let diff = o - e
    stat = stat + diff * diff / e
  }
  let df = k - 1
  let p_value = chi_square_sf(stat, df.to_double())
  ChiSquareResult::{
    statistic: stat,
    p_value,
    df,
    cramers_v: None,
    significant: p_value < alpha,
    alpha,
  }
}

///|
/// Performs Pearson's chi-square test of independence on an R x C contingency
/// table, also computing Cramér's V effect size.
pub fn chi_square_independence(
  table : Array[Array[Double]],
  alpha~ : Double = 0.05,
) -> ChiSquareResult raise AbTestError {
  validate_alpha(alpha)
  let rows = table.length()
  if rows < 2 {
    raise InsufficientData("contingency table requires at least 2 rows")
  }
  let cols = table[0].length()
  if cols < 2 {
    raise InsufficientData("contingency table requires at least 2 columns")
  }
  let row_sums : Array[Double] = Array::make(rows, 0.0)
  let col_sums : Array[Double] = Array::make(cols, 0.0)
  let mut total = 0.0
  for r = 0; r < rows; r = r + 1 {
    if table[r].length() != cols {
      raise DimensionMismatch(
        "all rows in contingency table must have equal length",
      )
    }
    for c = 0; c < cols; c = c + 1 {
      let v = table[r][c]
      if !is_finite(v) || v < 0.0 {
        raise InvalidInput("contingency table entries must be finite and >= 0")
      }
      row_sums[r] = row_sums[r] + v
      col_sums[c] = col_sums[c] + v
      total = total + v
    }
  }
  if total <= 0.0 {
    raise InsufficientData("contingency table total count must be positive")
  }
  let mut stat = 0.0
  for r = 0; r < rows; r = r + 1 {
    if row_sums[r] <= 0.0 {
      raise InvalidInput("contingency table cannot have an all-zero row")
    }
    for c = 0; c < cols; c = c + 1 {
      if col_sums[c] <= 0.0 {
        raise InvalidInput("contingency table cannot have an all-zero column")
      }
      let expected = row_sums[r] * col_sums[c] / total
      let diff = table[r][c] - expected
      stat = stat + diff * diff / expected
    }
  }
  let df = (rows - 1) * (cols - 1)
  let p_value = chi_square_sf(stat, df.to_double())
  let min_dim = if rows - 1 < cols - 1 { rows - 1 } else { cols - 1 }
  let cramers_v = (stat / (total * min_dim.to_double())).sqrt()
  ChiSquareResult::{
    statistic: stat,
    p_value,
    df,
    cramers_v: Some(cramers_v),
    significant: p_value < alpha,
    alpha,
  }
}

///|
/// Detects Sample Ratio Mismatch (SRM) across experiment arms.
/// `expected_ratios` are normalized automatically (e.g., `[0.5, 0.5]` or `[1.0, 1.0, 2.0]`).
/// Defaults to `alpha = 0.001` following standard online experimentation practice.
pub fn check_srm(
  observed_counts : Array[Int32],
  expected_ratios : Array[Double],
  alpha~ : Double = 0.001,
) -> ChiSquareResult raise AbTestError {
  validate_alpha(alpha)
  let k = observed_counts.length()
  if k != expected_ratios.length() {
    raise DimensionMismatch(
      "observed_counts and expected_ratios must have equal length",
    )
  }
  if k < 2 {
    raise InsufficientData("SRM check requires at least 2 experiment variants")
  }
  let mut total_obs = 0.0
  let mut ratio_sum = 0.0
  for i = 0; i < k; i = i + 1 {
    if observed_counts[i] < 0 {
      raise InvalidInput("observed counts must be non-negative")
    }
    if !is_finite(expected_ratios[i]) || expected_ratios[i] <= 0.0 {
      raise InvalidInput("expected ratios must be finite and positive")
    }
    total_obs = total_obs + observed_counts[i].to_double()
    ratio_sum = ratio_sum + expected_ratios[i]
  }
  if total_obs <= 0.0 {
    raise InsufficientData("total observed traffic must be positive")
  }
  let obs_d : Array[Double] = Array::make(k, 0.0)
  let exp_d : Array[Double] = Array::make(k, 0.0)
  for i = 0; i < k; i = i + 1 {
    obs_d[i] = observed_counts[i].to_double()
    exp_d[i] = total_obs * (expected_ratios[i] / ratio_sum)
  }
  chi_square_gof(obs_d, exp_d, alpha~)
}
