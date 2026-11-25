//! Face interpolation schemes for advection
//! (modflow6/src/Model/TransportModel/InterpolationScheme).

pub mod central_difference_scheme;
pub mod tvd_scheme;
pub mod upstream_scheme;
pub mod utvd_scheme;

use crate::utilities::constants::DZERO;

/// Weights of the two cells and the right-hand side of a face value
/// (CoefficientsType).
#[derive(Clone, Copy)]
pub struct Coefficients {
    pub c_n: f64,
    pub c_m: f64,
    pub rhs: f64,
}

impl Coefficients {
    pub fn zero() -> Self {
        Coefficients {
            c_n: DZERO,
            c_m: DZERO,
            rhs: DZERO,
        }
    }
}

/// Advection schemes (AdvSchemeEnum.f90).
pub const ADV_SCHEME_UPSTREAM: i32 = 0;
pub const ADV_SCHEME_CENTRAL: i32 = 1;
pub const ADV_SCHEME_TVD: i32 = 2;
pub const ADV_SCHEME_UTVD: i32 = 3;
