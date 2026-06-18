// util.rs

use crate::poly::parameters::Q;

/*
 * Barrett reduction x mod Q
 * reduced with centered representative congruent [-(q-1)/2, (q-1)/2]
 */
#[inline]
pub fn barrett_reduce_q(x: i16) -> i16 {
    // round(2^26 / Q)
    const V: i32 = 20159;
    const SHIFT: u8 = 26;
    let t = (V * (x as i32) + (1 << (SHIFT - 1))) >> SHIFT;
    let r = (x as i32).wrapping_sub(t.wrapping_mul(Q as i32));
    r as i16
}

/*
 * modmul with Barrett reduction x * y mod Q
 * reduced with centered representative congruent [-(q-1)/2, (q-1)/2]
 *
 * note: x, y must be reduced (i.e. |x| < q, |y| < q)
 * Typical valid inputs are:
 *  - canonical represetntatives: 0 <= x, y < Q
 *  - centered representatives: -(Q-1)/2 <= x,y <= (Q-1)/2
 */
#[inline]
pub fn barrett_mul_q(x: i16, y: i16) -> i16 {
    // t = round(a * V / 2^35) ≈ round(a / Q)
    // where a = x * y.
    //
    // For |x|, |y| < Q, we have |a| <= (Q-1)^2.
    // The reciprocal approximation error is small enough that
    // t equals round(a / Q), so r = a - t*Q is already centered.
    // Therefore no final correction is needed.
    // max div error: E = max(x * y) * e = 8.1e-05
    const V: i64 = 10321339;
    const SHIFT: u8 = 35;
    let a = (x as i64).wrapping_mul(y as i64);
    let t = (V * (a as i64) + (1 << (SHIFT - 1))) >> SHIFT;
    let r = a.wrapping_sub(t.wrapping_mul(Q as i64));
    r as i16
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mod_q_centered(x: i32) -> i16 {
        let q = Q as i32;
        let mut r = x % q;
        if r < 0 {
            r += q;
        }
        assert!(0 <= r && r < q, "x: {}, r: {}", x, r);

        if r > (q >> 1) {
            (r - q) as i16
        } else {
            r as i16
        }
    }

    #[test]
    fn test_barrett_reduce_q_all_i16_inputs() {
        for x in i16::MIN..=i16::MAX {
            let r = barrett_reduce_q(x);
            let test = mod_q_centered(x as i32);

            assert_eq!(r, test, "x = {}, r = {}, expected = {}", x, r, test);
        }
    }

    #[test]
    fn test_barrett_mul_q_basic() {
        assert_eq!(barrett_mul_q(0, 0), 0);
        assert_eq!(barrett_mul_q(1, 1), 1);
        assert_eq!(barrett_mul_q(-1, 1), -1);
        assert_eq!(barrett_mul_q(-1, -1), 1);

        assert_eq!(barrett_mul_q(Q - 1, 1), -1);
        assert_eq!(barrett_mul_q(Q - 1, Q - 1), 1);
    }

    #[test]
    fn test_barrett_mul_q_all_canonical_inputs() {
        for a in 0..Q {
            for b in 0..Q {
                let r = barrett_mul_q(a, b);
                let test = mod_q_centered((a as i32) * (b as i32));

                assert_eq!(r, test, "a = {}, b = {}, r = {}", a, b, r);
            }
        }
    }

    #[test]
    fn test_barrett_mul_q_centered_inputs() {
        for a in -1664..=1664 {
            for b in -1664..=1664 {
                let r = barrett_mul_q(a, b);
                let test = mod_q_centered((a as i32) * (b as i32));

                assert_eq!(r, test, "a = {}, b = {}, r = {}", a, b, r);
            }
        }
    }
}
