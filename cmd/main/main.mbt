///|
/// End-to-end runnable A/B experiment analysis demo showcasing:
/// 1. Sample Ratio Mismatch (SRM) health check
/// 2. Conversion rate two-proportion z-test + Newcombe CI
/// 3. Continuous revenue metric Welch t-test + CUPED variance reduction
/// 4. Multiple metric Benjamini-Hochberg FDR correction
/// 5. Deterministic Beta-Binomial Bayesian win probability & expected loss
/// 6. Next-round experiment sample size planning
fn main {
  try {
    println("=== MoonBit abtest: End-to-End A/B Experiment Report ===")

    // 1. SRM health check (expected 50/50 split)
    let srm = @abtest.check_srm([10042, 9958], [0.5, 0.5])
    println(
      "\n[1] SRM Check: chi2=\{srm.statistic}, p=\{srm.p_value}, alert=\{srm.significant}",
    )

    // 2. Conversion rate z-test + Newcombe-Wilson CI
    let conv = @abtest.two_proportion_z_test(1004, 10042, 1115, 9958)
    let nci = @abtest.newcombe_interval(1004, 10042, 1115, 9958)
    println(
      "\n[2] Conversion Rate: A=\{conv.rate_a}, B=\{conv.rate_b}, diff=\{conv.absolute_diff}",
    )
    println(
      "    z=\{conv.z_statistic}, p=\{conv.p_value}, significant=\{conv.significant}",
    )
    println("    95% Newcombe CI: [\{nci.lower}, \{nci.upper}]")

    // 3. Revenue per user: Raw Welch t-test vs CUPED-adjusted t-test
    let pre_c = [12.0, 24.0, 35.0, 48.0, 62.0, 75.0, 88.0, 101.0]
    let post_c = [12.5, 23.6, 35.4, 47.9, 62.3, 74.8, 88.5, 100.7]
    let pre_t = [13.0, 23.0, 36.0, 47.0, 63.0, 74.0, 89.0, 100.0]
    let post_t = [15.1, 24.8, 38.2, 49.0, 65.1, 75.9, 91.2, 102.1]
    let cuped = @abtest.cuped_t_test(pre_c, post_c, pre_t, post_t)
    println(
      "\n[3] Revenue per User (CUPED): theta=\{cuped.theta}, var_reduction=\{cuped.variance_reduction}",
    )
    println(
      "    Raw Welch:   p=\{cuped.raw_test.p_value}, SE=\{cuped.raw_test.standard_error}, sig=\{cuped.raw_test.significant}",
    )
    println(
      "    CUPED Welch: p=\{cuped.adjusted_test.p_value}, SE=\{cuped.adjusted_test.standard_error}, sig=\{cuped.adjusted_test.significant}",
    )

    // 4. Multiple metric FDR control across 4 guardrail/secondary metrics
    let metric_names = ["Conversion", "Revenue(CUPED)", "CTR", "BounceRate"]
    let metric_ps = [conv.p_value, cuped.adjusted_test.p_value, 0.032, 0.41]
    let fdr = @abtest.benjamini_hochberg_adjust(metric_ps)
    println("\n[4] BH-FDR Correction (alpha=0.05):")
    for i = 0; i < metric_names.length(); i = i + 1 {
      println(
        "    \{metric_names[i]}: raw_p=\{metric_ps[i]}, q=\{fdr.adjusted_p_values[i]}, rejected=\{fdr.rejected[i]}",
      )
    }

    // 5. Bayesian Beta-Binomial evaluation
    let bayes = @abtest.bayesian_ab_beta(1004, 10042, 1115, 9958)
    println(
      "\n[5] Bayesian A/B: P(B > A)=\{bayes.prob_b_beats_a}, loss(B)=\{bayes.expected_loss_choosing_b}, loss(A)=\{bayes.expected_loss_choosing_a}",
    )

    // 6. Sample size planning for follow-up test (+5% relative lift from 11.2% baseline)
    let plan = @abtest.sample_size_proportion(0.112, 0.05, relative=true)
    println(
      "\n[6] Next-Round Plan (+5% rel lift, 80% power): n_control=\{plan.n_control}, n_treatment=\{plan.n_treatment}, total=\{plan.total}",
    )
  } catch {
    @abtest.InvalidInput(msg) => println("InvalidInput: \{msg}")
    @abtest.InsufficientData(msg) => println("InsufficientData: \{msg}")
    @abtest.ZeroVariance(msg) => println("ZeroVariance: \{msg}")
    @abtest.DimensionMismatch(msg) => println("DimensionMismatch: \{msg}")
  }
}
