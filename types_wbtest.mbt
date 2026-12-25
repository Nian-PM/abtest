///|
test "validate_alpha and validate_power bounds" {
  validate_alpha(0.05)
  validate_power(0.8)
  assert_true(is_finite(1.5))
  assert_true(!is_finite(0.0 / 0.0))
  assert_true(!is_finite(1.0 / 0.0))
  let bad_alpha = try {
    validate_alpha(0.0)
    false
  } catch {
    InvalidInput(_) => true
    _ => false
  }
  assert_true(bad_alpha)
  let bad_power = try {
    validate_power(1.0)
    false
  } catch {
    InvalidInput(_) => true
    _ => false
  }
  assert_true(bad_power)
}
