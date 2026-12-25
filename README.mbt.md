# abtest

Zero-dependency A/B testing and statistical hypothesis testing library for MoonBit (`nian_pm/abtest`).

## Usage Example

```moonbit nocheck
///|
test "quick start workflow" {
  // 1. SRM traffic split health check
  let srm = @abtest.check_srm([10042, 9958], [0.5, 0.5])
  assert_true(!srm.significant)

  // 2. Conversion rate z-test
  let conv = @abtest.two_proportion_z_test(1004, 10042, 1115, 9958)
  assert_true(conv.significant)
  assert_true(conv.absolute_diff > 0.01)

  // 3. Deterministic Bayesian A/B evaluation
  let bayes = @abtest.bayesian_ab_beta(1004, 10042, 1115, 9958)
  assert_true(bayes.prob_b_beats_a > 0.99)

  // 4. Sample size planning
  let plan = @abtest.sample_size_proportion(0.10, 0.01)
  assert_true(plan.n_control > 14000)
}
```

See [README.md](README.md) for full API documentation and run `moon run cmd/main` for an end-to-end experiment analysis report.
