///|
let sqrt_2 : Double = 1.4142135623730950488016887242097

///|
let sqrt_2pi : Double = 2.506628274631000502415765284811

///|
/// Computes the natural logarithm of the Gamma function using the Lanczos
/// approximation (g = 7, n = 9), accurate to ~1e-13 for positive inputs.
pub fn ln_gamma(z : Double) -> Double raise AbTestError {
  if !is_finite(z) || z <= 0.0 {
    raise InvalidInput("ln_gamma requires a finite positive argument")
  }
  let coeffs : Array[Double] = [
    0.99999999999980993,
    676.5203681218851,
    -1259.1392167224028,
    771.32342877765313,
    -176.61502916214059,
    12.507343278686905,
    -0.13857109526572012,
    9.9843695780195716e-6,
    1.5056327351493116e-7,
  ]
  if z < 0.5 {
    // Reflection formula: Gamma(z) * Gamma(1 - z) = pi / sin(pi * z)
    let sin_val = @math.sin(@math.PI * z)
    return @math.ln(@math.PI / sin_val) - ln_gamma(1.0 - z)
  }
  let z1 = z - 1.0
  let mut x = coeffs[0]
  for i = 1; i < coeffs.length(); i = i + 1 {
    x = x + coeffs[i] / (z1 + i.to_double())
  }
  let t = z1 + 7.5
  0.5 * @math.ln(2.0 * @math.PI) + (z1 + 0.5) * @math.ln(t) - t + @math.ln(x)
}

///|
/// Computes the natural logarithm of the Beta function: ln(B(a, b)).
pub fn ln_beta(a : Double, b : Double) -> Double raise AbTestError {
  if !is_finite(a) || !is_finite(b) || a <= 0.0 || b <= 0.0 {
    raise InvalidInput("ln_beta requires finite positive parameters a and b")
  }
  ln_gamma(a) + ln_gamma(b) - ln_gamma(a + b)
}

///|
/// Series representation of the regularized lower incomplete gamma function P(a, x).
fn gamma_series(a : Double, x : Double) -> Double raise AbTestError {
  let max_iter = 300
  let eps = 1.0e-14
  let gln = ln_gamma(a)
  let mut ap = a
  let mut term = 1.0 / a
  let mut sum = term
  for _i = 0; _i < max_iter; _i = _i + 1 {
    ap = ap + 1.0
    term = term * x / ap
    sum = sum + term
    if term.abs() < sum.abs() * eps {
      break
    }
  }
  let res = sum * @math.exp(-x + a * @math.ln(x) - gln)
  if res < 0.0 {
    0.0
  } else if res > 1.0 {
    1.0
  } else {
    res
  }
}

///|
/// Continued fraction representation of the regularized upper incomplete gamma function Q(a, x).
fn gamma_cf(a : Double, x : Double) -> Double raise AbTestError {
  let max_iter = 300
  let eps = 1.0e-14
  let fpmin = 1.0e-300
  let gln = ln_gamma(a)
  let mut b = x + 1.0 - a
  let mut c = 1.0 / fpmin
  let mut d = 1.0 / b
  let mut h = d
  for i = 1; i <= max_iter; i = i + 1 {
    let i_d = i.to_double()
    let an = -i_d * (i_d - a)
    b = b + 2.0
    d = an * d + b
    if d.abs() < fpmin {
      d = fpmin
    }
    c = b + an / c
    if c.abs() < fpmin {
      c = fpmin
    }
    d = 1.0 / d
    let del = d * c
    h = h * del
    if (del - 1.0).abs() < eps {
      break
    }
  }
  let res = @math.exp(-x + a * @math.ln(x) - gln) * h
  if res < 0.0 {
    0.0
  } else if res > 1.0 {
    1.0
  } else {
    res
  }
}

///|
/// Regularized lower incomplete gamma function P(a, x).
pub fn reg_gamma_p(a : Double, x : Double) -> Double raise AbTestError {
  if !is_finite(a) || !is_finite(x) || a <= 0.0 || x < 0.0 {
    raise InvalidInput("reg_gamma_p requires a > 0 and x >= 0")
  }
  if x == 0.0 {
    return 0.0
  }
  if x < a + 1.0 {
    gamma_series(a, x)
  } else {
    1.0 - gamma_cf(a, x)
  }
}

///|
/// Regularized upper incomplete gamma function Q(a, x) = 1 - P(a, x).
pub fn reg_gamma_q(a : Double, x : Double) -> Double raise AbTestError {
  if !is_finite(a) || !is_finite(x) || a <= 0.0 || x < 0.0 {
    raise InvalidInput("reg_gamma_q requires a > 0 and x >= 0")
  }
  if x == 0.0 {
    return 1.0
  }
  if x < a + 1.0 {
    1.0 - gamma_series(a, x)
  } else {
    gamma_cf(a, x)
  }
}

///|
/// Error function erf(x) computed via the regularized incomplete gamma function.
pub fn erf(x : Double) -> Double raise AbTestError {
  if !is_finite(x) {
    raise InvalidInput("erf requires a finite argument")
  }
  if x == 0.0 {
    return 0.0
  }
  let ax = x.abs()
  let v = reg_gamma_p(0.5, ax * ax)
  if x < 0.0 {
    -v
  } else {
    v
  }
}

///|
/// Complementary error function erfc(x) = 1 - erf(x), accurate in the upper tail.
pub fn erfc(x : Double) -> Double raise AbTestError {
  if !is_finite(x) {
    raise InvalidInput("erfc requires a finite argument")
  }
  if x == 0.0 {
    return 1.0
  }
  if x > 0.0 {
    reg_gamma_q(0.5, x * x)
  } else {
    1.0 + reg_gamma_p(0.5, x * x)
  }
}

///|
/// Standard normal probability density function phi(x).
pub fn normal_pdf(x : Double) -> Double {
  @math.exp(-0.5 * x * x) / sqrt_2pi
}

///|
/// Standard normal cumulative distribution function Phi(x).
pub fn normal_cdf(x : Double) -> Double raise AbTestError {
  if !is_finite(x) {
    raise InvalidInput("normal_cdf requires a finite argument")
  }
  0.5 * erfc(-x / sqrt_2)
}

///|
/// Inverse standard normal CDF (quantile / percent point function) using
/// Peter Acklam's rational approximation followed by one Halley refinement step.
pub fn normal_ppf(p : Double) -> Double raise AbTestError {
  if !is_finite(p) || p <= 0.0 || p >= 1.0 {
    raise InvalidInput("normal_ppf requires p strictly in (0, 1)")
  }
  let a1 = -3.969683028665376e+01
  let a2 = 2.209460984245205e+02
  let a3 = -2.759285104469687e+02
  let a4 = 1.383577518672690e+02
  let a5 = -3.066479806614716e+01
  let a6 = 2.506628277459239e+00

  let b1 = -5.447609879822406e+01
  let b2 = 1.615858368580409e+02
  let b3 = -1.556989798598866e+02
  let b4 = 6.680131188771972e+01
  let b5 = -1.328068155288572e+01

  let c1 = -7.784894002430293e-03
  let c2 = -3.223964580411365e-01
  let c3 = -2.400758277161838e+00
  let c4 = -2.549732539343734e+00
  let c5 = 4.374664141464968e+00
  let c6 = 2.938163982698783e+00

  let d1 = 7.784695709041462e-03
  let d2 = 3.224671290700398e-01
  let d3 = 2.445134137142996e+00
  let d4 = 3.754408661907416e+00

  let p_low = 0.02425
  let p_high = 1.0 - p_low
  let x = if p < p_low {
    let q = (-2.0 * @math.ln(p)).sqrt()
    (((((c1 * q + c2) * q + c3) * q + c4) * q + c5) * q + c6) /
    ((((d1 * q + d2) * q + d3) * q + d4) * q + 1.0)
  } else if p <= p_high {
    let q = p - 0.5
    let r = q * q
    (((((a1 * r + a2) * r + a3) * r + a4) * r + a5) * r + a6) * q /
    (((((b1 * r + b2) * r + b3) * r + b4) * r + b5) * r + 1.0)
  } else {
    let q = (-2.0 * @math.ln(1.0 - p)).sqrt()
    -(((((c1 * q + c2) * q + c3) * q + c4) * q + c5) * q + c6) /
    ((((d1 * q + d2) * q + d3) * q + d4) * q + 1.0)
  }
  // One Halley refinement step for near full IEEE-754 double precision
  let e = normal_cdf(x) - p
  let u = e / normal_pdf(x)
  x - u / (1.0 + 0.5 * x * u)
}

///|
/// Lentz continued fraction for regularized incomplete beta function.
fn beta_cf(a : Double, b : Double, x : Double) -> Double {
  let max_iter = 300
  let eps = 1.0e-14
  let fpmin = 1.0e-300
  let qab = a + b
  let qap = a + 1.0
  let qam = a - 1.0
  let mut c = 1.0
  let mut d = 1.0 - qab * x / qap
  if d.abs() < fpmin {
    d = fpmin
  }
  d = 1.0 / d
  let mut h = d
  for m = 1; m <= max_iter; m = m + 1 {
    let m_d = m.to_double()
    let m2 = 2.0 * m_d
    // Even step
    let aa_even = m_d * (b - m_d) * x / ((qam + m2) * (a + m2))
    d = 1.0 + aa_even * d
    if d.abs() < fpmin {
      d = fpmin
    }
    c = 1.0 + aa_even / c
    if c.abs() < fpmin {
      c = fpmin
    }
    d = 1.0 / d
    h = h * d * c
    // Odd step
    let aa_odd = -(a + m_d) * (qab + m_d) * x / ((a + m2) * (qap + m2))
    d = 1.0 + aa_odd * d
    if d.abs() < fpmin {
      d = fpmin
    }
    c = 1.0 + aa_odd / c
    if c.abs() < fpmin {
      c = fpmin
    }
    d = 1.0 / d
    let del = d * c
    h = h * del
    if (del - 1.0).abs() < eps {
      break
    }
  }
  h
}

///|
/// Regularized incomplete beta function I_x(a, b) = B(x; a, b) / B(a, b).
pub fn reg_incomplete_beta(
  a : Double,
  b : Double,
  x : Double,
) -> Double raise AbTestError {
  if !is_finite(a) || !is_finite(b) || !is_finite(x) || a <= 0.0 || b <= 0.0 {
    raise InvalidInput("reg_incomplete_beta requires finite a > 0 and b > 0")
  }
  if x < 0.0 || x > 1.0 {
    raise InvalidInput("reg_incomplete_beta requires x in [0, 1]")
  }
  if x == 0.0 {
    return 0.0
  }
  if x == 1.0 {
    return 1.0
  }
  let bt = @math.exp(
    ln_gamma(a + b) -
    ln_gamma(a) -
    ln_gamma(b) +
    a * @math.ln(x) +
    b * @math.ln(1.0 - x),
  )
  let res = if x < (a + 1.0) / (a + b + 2.0) {
    bt * beta_cf(a, b, x) / a
  } else {
    1.0 - bt * beta_cf(b, a, 1.0 - x) / b
  }
  if res < 0.0 {
    0.0
  } else if res > 1.0 {
    1.0
  } else {
    res
  }
}

///|
/// Cumulative distribution function of Beta(a, b).
pub fn beta_cdf(
  x : Double,
  a : Double,
  b : Double,
) -> Double raise AbTestError {
  reg_incomplete_beta(a, b, x)
}

///|
/// Inverse CDF (quantile function) of Beta(a, b) via bracketed bisection.
pub fn beta_ppf(
  p : Double,
  a : Double,
  b : Double,
) -> Double raise AbTestError {
  if !is_finite(p) || p <= 0.0 || p >= 1.0 {
    raise InvalidInput("beta_ppf requires p strictly in (0, 1)")
  }
  if !is_finite(a) || !is_finite(b) || a <= 0.0 || b <= 0.0 {
    raise InvalidInput("beta_ppf requires finite a > 0 and b > 0")
  }
  let mut lo = 0.0
  let mut hi = 1.0
  for _i = 0; _i < 100; _i = _i + 1 {
    let mid = 0.5 * (lo + hi)
    let cdf = reg_incomplete_beta(a, b, mid)
    if (cdf - p).abs() < 1.0e-12 || hi - lo < 1.0e-13 {
      return mid
    }
    if cdf < p {
      lo = mid
    } else {
      hi = mid
    }
  }
  0.5 * (lo + hi)
}

///|
/// Student's t cumulative distribution function for arbitrary real df > 0.
pub fn student_t_cdf(t : Double, df : Double) -> Double raise AbTestError {
  if !is_finite(t) || !is_finite(df) || df <= 0.0 {
    raise InvalidInput("student_t_cdf requires finite t and df > 0")
  }
  if t == 0.0 {
    return 0.5
  }
  let x = df / (df + t * t)
  let ib = reg_incomplete_beta(0.5 * df, 0.5, x)
  if t > 0.0 {
    1.0 - 0.5 * ib
  } else {
    0.5 * ib
  }
}

///|
/// Student's t quantile function (inverse CDF) for arbitrary real df > 0.
pub fn student_t_ppf(p : Double, df : Double) -> Double raise AbTestError {
  if !is_finite(p) || p <= 0.0 || p >= 1.0 {
    raise InvalidInput("student_t_ppf requires p strictly in (0, 1)")
  }
  if !is_finite(df) || df <= 0.0 {
    raise InvalidInput("student_t_ppf requires finite df > 0")
  }
  if p == 0.5 {
    return 0.0
  }
  // Use symmetry around 0.5
  if p < 0.5 {
    return -student_t_ppf(1.0 - p, df)
  }
  // Find upper bracket exponentially
  let mut lo = 0.0
  let mut hi = 1.0
  while student_t_cdf(hi, df) < p {
    lo = hi
    hi = hi * 2.0
    if hi > 1.0e12 {
      break
    }
  }
  for _i = 0; _i < 120; _i = _i + 1 {
    let mid = 0.5 * (lo + hi)
    let c = student_t_cdf(mid, df)
    if (c - p).abs() < 1.0e-12 || hi - lo < 1.0e-12 {
      return mid
    }
    if c < p {
      lo = mid
    } else {
      hi = mid
    }
  }
  0.5 * (lo + hi)
}

///|
/// Chi-square cumulative distribution function P(X <= x) for df > 0.
pub fn chi_square_cdf(x : Double, df : Double) -> Double raise AbTestError {
  if !is_finite(x) || !is_finite(df) || df <= 0.0 || x < 0.0 {
    raise InvalidInput("chi_square_cdf requires x >= 0 and df > 0")
  }
  reg_gamma_p(0.5 * df, 0.5 * x)
}

///|
/// Chi-square survival function P(X >= x) = 1 - CDF(x), accurate in the right tail.
pub fn chi_square_sf(x : Double, df : Double) -> Double raise AbTestError {
  if !is_finite(x) || !is_finite(df) || df <= 0.0 || x < 0.0 {
    raise InvalidInput("chi_square_sf requires x >= 0 and df > 0")
  }
  reg_gamma_q(0.5 * df, 0.5 * x)
}
