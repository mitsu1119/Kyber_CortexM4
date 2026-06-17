// poly.rs

pub enum Normal {}
pub enum Ntt {}
pub const N: usize = 256;
pub const Q: i16 = 3329;

pub struct Poly<Domain> {
    coeffs: [i16; N],
    _domain: core::marker::PhantomData<Domain>,
}
