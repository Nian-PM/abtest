///|
test "confidence interval and error equality" {
  let ci = @abtest.ConfidenceInterval::{
    lower: 0.01,
    upper: 0.05,
    level: 0.95,
  }
  assert_eq(ci.lower, 0.01)
  assert_eq(ci.upper, 0.05)
  assert_eq(ci.level, 0.95)
  assert_eq(@abtest.Alternative::TwoSided, @abtest.Alternative::TwoSided)
  assert_true(@abtest.Alternative::Less != @abtest.Alternative::Greater)
}
