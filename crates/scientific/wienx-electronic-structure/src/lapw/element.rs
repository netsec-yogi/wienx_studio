//! The number type of the matrices: real when the crystal has inversion symmetry (`lapw1`), complex otherwise
//! (`lapw1c`). The original keeps both versions in one source with marked lines; here they are one generic code.

use num_complex::Complex64;
use std::fmt::Debug;
use std::ops::{Add, AddAssign, Mul};

/// A matrix element of the Hamiltonian or the overlap.
pub trait Element:
    Copy
    + Debug
    + Default
    + PartialEq
    + Send
    + Sync
    + Add<Output = Self>
    + AddAssign
    + Mul<f64, Output = Self>
    + Mul<Output = Self>
    + 'static
{
    /// True for the complex version.
    const COMPLEX: bool;
    /// `cos(x)` in the real version, `exp(i x)` in the complex one.
    fn phase(x: f64) -> Self;
    /// The number with these parts; the real version keeps the real part only.
    fn parts(re: f64, im: f64) -> Self;
    /// Complex conjugate.
    fn conj(self) -> Self;
    /// Real part.
    fn re(self) -> f64;
    /// Imaginary part, zero in the real version.
    fn im(self) -> f64;
}

impl Element for f64 {
    const COMPLEX: bool = false;
    fn phase(x: f64) -> Self {
        x.cos()
    }
    fn parts(re: f64, _im: f64) -> Self {
        re
    }
    fn conj(self) -> Self {
        self
    }
    fn re(self) -> f64 {
        self
    }
    fn im(self) -> f64 {
        0.0
    }
}

impl Element for Complex64 {
    const COMPLEX: bool = true;
    fn phase(x: f64) -> Self {
        Complex64::new(x.cos(), x.sin())
    }
    fn parts(re: f64, im: f64) -> Self {
        Complex64::new(re, im)
    }
    fn conj(self) -> Self {
        Complex64::conj(&self)
    }
    fn re(self) -> f64 {
        self.re
    }
    fn im(self) -> f64 {
        self.im
    }
}
