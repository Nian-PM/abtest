///|
test "Bonferroni, Holm, and Benjamini-Hochberg match R p.adjust" {
  // Unsorted p-values to verify order preservation
  let ps = [0.045, 0.001, 0.024, 0.25, 0.015]
  // Bonferroni: * 5 capped at 1.0
  let bonf = @abtest.bonferroni_adjust(ps)
  assert_close(bonf.adjusted_p_values[0], 0.225, 1.0e-12)
  assert_close(bonf.adjusted_p_values[1], 0.005, 1.0e-12)
  assert_close(bonf.adjusted_p_values[3], 1.0, 1.0e-12)
  assert_eq(bonf.rejected, [false, true, false, false, false])
  // Holm-Bonferroni: sorted [0.001, 0.015, 0.024, 0.045, 0.25]
  // multipliers [5, 4, 3, 2, 1] -> [0.005, 0.06, 0.072, 0.09, 0.25]
  let holm = @abtest.holm_bonferroni_adjust(ps)
  assert_close(holm.adjusted_p_values[1], 0.005, 1.0e-12)
  assert_close(holm.adjusted_p_values[4], 0.06, 1.0e-12)
  assert_close(holm.adjusted_p_values[2], 0.072, 1.0e-12)
  assert_close(holm.adjusted_p_values[0], 0.09, 1.0e-12)
  assert_close(holm.adjusted_p_values[3], 0.25, 1.0e-12)
  assert_eq(holm.rejected, [false, true, false, false, false])
  // Benjamini-Hochberg: sorted [0.001, 0.015, 0.024, 0.045, 0.25]
  // q-values: [0.005, 0.0375, 0.04, 0.05625, 0.25]
  let bh = @abtest.benjamini_hochberg_adjust(ps)
  assert_close(bh.adjusted_p_values[1], 0.005, 1.0e-12)
  assert_close(bh.adjusted_p_values[4], 0.0375, 1.0e-12)
  assert_close(bh.adjusted_p_values[2], 0.04, 1.0e-12)
  assert_close(bh.adjusted_p_values[0], 0.05625, 1.0e-12)
  assert_close(bh.adjusted_p_values[3], 0.25, 1.0e-12)
  assert_eq(bh.rejected, [false, true, true, false, true])
}
