//! Error norms.

/// The relative L2 difference ‖a − b‖₂ / ‖b‖₂ of `a` from `b`, over the pairs of the
/// two slices (the shorter one's length); ‖a − b‖₂ itself where ‖b‖₂ = 0.
///
/// Both sums run in one pass in slice order, of (aᵢ − bᵢ)² and bᵢ², and the quotient is
/// taken before the square root: the value of the tests' copies it replaced.
///
/// ```
/// use tetraleaf_test_support::relative_l2;
///
/// assert_eq!(relative_l2(&[3.0, 4.0], &[0.0, 4.0]), 3.0 / 4.0);
/// assert_eq!(relative_l2(&[3.0, 4.0], &[0.0, 0.0]), 5.0);
/// ```
pub fn relative_l2(a: &[f64], b: &[f64]) -> f64 {
    let (mut d2, mut b2) = (0.0f64, 0.0f64);
    for (&x, &y) in a.iter().zip(b) {
        d2 += (x - y).powi(2);
        b2 += y * y;
    }
    if b2 > 0.0 {
        (d2 / b2).sqrt()
    } else {
        d2.sqrt()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_the_definition() {
        // Error measure: exact equality, on values whose sums are exact.
        assert_eq!(
            relative_l2(&[1.0, 2.0, 2.0], &[1.0, 0.0, 0.0]),
            8.0f64.sqrt()
        );
        assert_eq!(relative_l2(&[1.0, 2.0], &[1.0, 2.0]), 0.0);
        assert_eq!(relative_l2(&[], &[]), 0.0);
        assert_eq!(relative_l2(&[0.0, 3.0], &[0.0, 0.0]), 3.0);
    }
}
