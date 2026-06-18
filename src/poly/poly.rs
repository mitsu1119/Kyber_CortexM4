// poly.rs

use crate::poly::parameters::N;
use crate::poly::util::barrett_reduce_q;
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
