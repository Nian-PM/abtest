# abtest

Zero-dependency A/B testing and statistical hypothesis testing library for [MoonBit](https://www.moonbitlang.com/).

`nian_pm/abtest` provides production-grade frequentist and Bayesian experimentation primitives—from Sample Ratio Mismatch (SRM) diagnostics and conversion rate z-tests to Welch's t-test, CUPED variance reduction, multiple-testing corrections, sample size planning, and deterministic Beta-Binomial Bayesian evaluation—built purely in MoonBit with no external dependencies beyond `moonbitlang/core/math`.

## Features

| Module | Functions | Use Cases |
| --- | --- | --- |
| **Distributions** | `ln_gamma`, `ln_beta`, `erf`, `erfc`, `normal_pdf/cdf/ppf`, `reg_gamma_p/q`, `reg_incomplete_beta`, `beta_cdf/ppf`, `student_t_cdf/ppf`, `chi_square_cdf/sf` | Special functions & exact quantiles for arbitrary real `df > 0` |
| **Continuous Metrics** | `mean`, `variance`, `std_dev`, `covariance`, `cohens_d`, `welch_t_test`, `welch_t_test_summary` | Revenue, latency, watch-time, order-value comparisons |
| **Conversion Metrics** | `wilson_interval`, `newcombe_interval`, `two_proportion_z_test` | CTR, signup rate, checkout conversion rate & lift intervals |
| **Chi-Square & SRM** | `chi_square_gof`, `chi_square_independence`, `check_srm` | Traffic split health checks (SRM) & multi-variant contingency tables |
| **Experiment Planning** | `sample_size_proportion`, `power_proportion`, `sample_size_mean`, `power_mean` | Pre-experiment traffic sizing (equal & unequal splits, relative/absolute MDE) |
| **Variance Reduction** | `cuped_theta`, `cuped_adjust`, `cuped_t_test` | CUPED pre-experiment covariate adjustment (Deng et al., WSDM 2013) |
| **Multiple Testing** | `bonferroni_adjust`, `holm_bonferroni_adjust`, `benjamini_hochberg_adjust` | FWER & FDR control across multiple variants or guardrail metrics |
| **Bayesian A/B** | `bayesian_ab_beta` | Deterministic Beta-Binomial `P(B > A)`, expected loss, and credible intervals |

## Installation

Add `nian_pm/abtest` to your MoonBit project:

```bash
moon add nian_pm/abtest
```

Then import it in your package's `moon.pkg`:

```
import {
  "nian_pm/abtest" @abtest,
}
```

## Quick Start

```moonbit
// 1. Check traffic split health (SRM)
let srm = @abtest.check_srm([10042, 9958], [0.5, 0.5])

// 2. Compare conversion rates (1004/10042 vs 1115/9958)
let conv = @abtest.two_proportion_z_test(1004, 10042, 1115, 9958)
let ci = @abtest.newcombe_interval(1004, 10042, 1115, 9958)

// 3. Evaluate continuous revenue metrics with CUPED variance reduction
let cuped = @abtest.cuped_t_test(control_pre, control_post, treatment_pre, treatment_post)

// 4. Control False Discovery Rate across multiple metrics
let fdr = @abtest.benjamini_hochberg_adjust([conv.p_value, cuped.adjusted_test.p_value, 0.032, 0.41])

// 5. Compute deterministic Bayesian win probability and expected loss
let bayes = @abtest.bayesian_ab_beta(1004, 10042, 1115, 9958)

// 6. Plan required sample size for a +5% relative lift from 11.2% baseline (80% power)
let plan = @abtest.sample_size_proportion(0.112, 0.05, relative=true)
```

## Run Example & Tests

Clone the repository and reproduce all checks locally:

```bash
git clone https://github.com/Nian-PM/abtest.git
cd abtest
moon check
moon build
moon test
moon run cmd/main
```

`moon run cmd/main` executes an end-to-end experiment report covering SRM verification, conversion z-test + Newcombe CI, raw vs. CUPED Welch t-test, BH-FDR correction, Bayesian expected loss, and follow-up sample size planning.

## Design & Numerical Accuracy

- **Zero external dependencies**: Pure MoonBit implementation using only `moonbitlang/core/math`, targeting `wasm`, `js`, and `native` seamlessly.
- **Numerically stable**: Welford's one-pass variance/covariance, Lanczos `ln_gamma`, Acklam's rational `normal_ppf` with Halley refinement, Modified Lentz continued fractions for incomplete Beta/Gamma, and deterministic quadrature for Bayesian integrals (no Monte Carlo sampling noise).
- **Verified against reference values**: Unit tests validate quantiles, p-values, confidence intervals, CUPED variance reduction, R `p.adjust` outputs, and exact Bayesian expected-loss identities.

## License

MIT License — see [LICENSE](LICENSE).
