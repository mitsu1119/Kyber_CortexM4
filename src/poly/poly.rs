// poly.rs

use crate::poly::parameters::N;
use crate::poly::util::{barrett_mul_q, barrett_reduce_q};
use core::marker::PhantomData;
use core::ops::{Add, AddAssign, Sub, SubAssign};

pub enum Normal {}
pub enum Ntt {}
pub type Coeffs = [i16; N];

pub struct Poly<Domain> {
    coeffs: Coeffs,
    _domain: PhantomData<Domain>,
}

impl<Domain> Poly<Domain> {
    // for NTT
    const ZETAS: [i16; 128] = [
        1, -1600, -749, -40, -687, 630, -1432, 848, 1062, -1410, 193, 797, -543, -69, 569, -1583,
        296, -882, 1339, 1476, -283, 56, -1089, 1333, 1426, -1235, 535, -447, -936, -450, -1355,
        821, 289, 331, -76, -1573, 1197, -1025, -1052, -1274, 650, -1352, -816, 632, -464, 33,
        1320, -1414, -1010, 1435, 807, 452, 1438, -461, 1534, -927, -682, -712, 1481, 648, -855,
        -219, 1227, 910, 17, -568, 583, -680, 1637, 723, -1041, 1100, 1409, -667, -48, 233, 756,
        -1173, -314, -279, -1626, 1651, -540, -1540, -1482, 952, 1461, -642, 939, -1021, -892,
        -941, 733, -992, 268, 641, 1584, -1031, -1292, -109, 375, -780, -1239, 1645, 1063, 319,
        -556, 757, -1230, 561, -863, -735, -525, 1092, 403, 1026, 1143, -1179, -554, 886, -1607,
        1212, -1455, 1029, -1219, -394, 885, -1175,
    ];

    pub const fn zero() -> Self {
        Self {
            coeffs: [0; N],
            _domain: PhantomData,
        }
    }

    /// This does not reduce coefficients modulo q.
    pub const fn from_coeffs(coeffs: Coeffs) -> Self {
        Self {
            coeffs,
            _domain: PhantomData,
        }
    }
    #[inline]
    pub const fn coeffs(&self) -> &Coeffs {
        &self.coeffs
    }

    /* Utils */
    #[inline]
    fn reduce(&mut self) {
        for i in 0..N {
            self.coeffs[i] = barrett_reduce_q(self.coeffs[i]);
        }
    }

    /* Operators */
    // lazy addition (not normalize mod q)
    #[inline]
    fn _add(&mut self, rhs: &Self) {
        for i in 0..N {
            self.coeffs[i] = self.coeffs[i].wrapping_add(rhs.coeffs[i]);
        }
    }

    // lazy subtraction (not normalize mod q)
    #[inline]
    fn _sub(&mut self, rhs: &Self) {
        for i in 0..N {
            self.coeffs[i] = self.coeffs[i].wrapping_sub(rhs.coeffs[i]);
        }
    }
}

impl<Domain> AddAssign<&Poly<Domain>> for Poly<Domain> {
    fn add_assign(&mut self, rhs: &Self) {
        self._add(rhs);
    }
}

impl<Domain> Add<&Poly<Domain>> for Poly<Domain> {
    type Output = Poly<Domain>;
    fn add(self, rhs: &Self) -> Self::Output {
        let mut res = self;
        res += rhs;
        res
    }
}

impl<Domain> SubAssign<&Poly<Domain>> for Poly<Domain> {
    fn sub_assign(&mut self, rhs: &Self) {
        self._sub(rhs);
    }
}

impl<Domain> Sub<&Poly<Domain>> for Poly<Domain> {
    type Output = Poly<Domain>;
    fn sub(self, rhs: &Self) -> Self::Output {
        let mut res = self;
        res -= rhs;
        res
    }
}

impl<Normal> Poly<Normal> {
    // in-place NTT in Rq
    fn ntt_coeffs(r: &mut Coeffs) {
        let mut k = 1;
        let mut len = 128;
        while len >= 2 {
            let mut start = 0;
            while start < N {
                let zeta = Self::ZETAS[k];
                k += 1;
                for j in start..(start + len) {
                    let u = r[j];
                    let t = barrett_mul_q(zeta, r[j + len]);
                    r[j] = barrett_reduce_q(u.wrapping_add(t));
                    r[j + len] = barrett_reduce_q(u.wrapping_sub(t));
                }
                start += 2 * len;
            }
            len >>= 1;
        }
    }

    /*
     * order are
     *  - input: standard order
     *  - output: bit-reversed order
     */
    pub fn ntt(self) -> Poly<Ntt> {
        let mut coeffs = self.coeffs;
        Self::ntt_coeffs(&mut coeffs);
        Poly::<Ntt>::from_coeffs(coeffs)
    }
}

impl<Ntt> Poly<Ntt> {
    // 128^{-1} mod Q
    const INV_NTT_SCALE: i16 = -26;

    // in-place inverse ntt
    fn ntt_inv_coeffs(r: &mut Coeffs) {
        let mut k = 127;
        let mut len = 2;
        while len <= 128 {
            let mut start = 0;
            while start < N {
                let zeta = Self::ZETAS[k];
                k -= 1;
                for j in start..(start + len) {
                    let t = r[j];
                    r[j] = barrett_reduce_q(t.wrapping_add(r[j + len]));
                    let diff = r[j + len].wrapping_sub(t);
                    r[j + len] = barrett_mul_q(zeta, diff);
                }
                start += 2 * len;
            }
            len <<= 1;
        }

        for i in 0..N {
            r[i] = barrett_mul_q(r[i], Self::INV_NTT_SCALE);
        }
    }

    /*
     * order are
     *  - input: bit-reversed order
     *  - output: standard order
     */
    pub fn ntt_inv(self) -> Poly<Normal> {
        let mut coeffs = self.coeffs;
        Self::ntt_inv_coeffs(&mut coeffs);
        Poly::<Normal>::from_coeffs(coeffs)
    }
}

#[cfg(test)]
mod tests {
    use crate::poly::util::mod_q_centered;

    use super::*;

    #[test]
    fn test_ntt_inv_ntt_zero() {
        let p = Poly::<Normal>::zero();
        let q = p.ntt().ntt_inv();
        for &c in q.coeffs() {
            assert_eq!(c, 0);
        }
    }
}
