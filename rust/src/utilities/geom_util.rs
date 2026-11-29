//! Geometry utilities (GeomUtil.f90); only point_in_polygon, the affine
//! transforms, clamp_bary, and skew are ported.

pub mod ffi;

use crate::utilities::constants::{DHALF, DONE, DTWO, DZERO};

/// Whether `x` lies between `a` and `b`, inclusive (between).
fn between(x: f64, a: f64, b: f64) -> bool {
    (x >= a && x <= b) || (x <= a && x >= b)
}

/// Whether (x, y) is in the polygon `poly`, counting points on or within
/// `tol` of an edge (point_in_polygon).
pub fn point_in_polygon(x: f64, y: f64, poly: &[[f64; 2]], tol: f64) -> bool {
    let mut inside = false;
    let [mut xa, mut ya] = poly[poly.len() - 1];
    for &[xb, yb] in poly {
        if (x == xa && y == ya) || (x == xb && y == yb) {
            // on a vertex
            return true;
        } else if ya == yb && (y - ya).abs() * (xb - xa).abs() <= tol && between(x, xa, xb) {
            // on (or within tol of) a horizontal edge
            return true;
        } else if between(y, ya, yb) {
            if (y == ya && yb >= ya) || (y == yb && ya >= yb) {
                xa = xb;
                ya = yb;
                continue;
            }
            let c = (xa - x) * (yb - y) - (xb - x) * (ya - y);
            if c.abs() <= tol {
                // on (or within tol of) an edge
                return true;
            } else if (ya < yb) == (c > DZERO) {
                // the ray crosses the edge
                inside = !inside;
            }
        }
        xa = xb;
        ya = yb;
    }
    inside
}

/// Clamp barycentric coordinates (alpha, beta) to the triangle, at least
/// `pad` inside each edge; returns (alpha, beta, gamma) (clamp_bary).
pub fn clamp_bary(alpha: f64, beta: f64, pad: f64) -> (f64, f64, f64) {
    let (mut alpha, mut beta) = (alpha, beta);
    let mut gamma = DONE - alpha - beta;
    let lolimit = pad;
    let hilimit = DONE - DTWO * pad;

    // alpha too low: move parallel to the alpha axis
    if alpha < lolimit {
        alpha = lolimit;
        gamma = DONE - alpha - beta;
        if beta < lolimit {
            beta = lolimit;
            gamma = hilimit;
        } else if beta > hilimit {
            beta = hilimit;
            gamma = lolimit;
        }
    }
    // beta too low: move parallel to the beta axis
    if beta < lolimit {
        beta = lolimit;
        gamma = DONE - alpha - beta;
        if alpha < lolimit {
            alpha = lolimit;
            gamma = hilimit;
        } else if alpha > hilimit {
            alpha = hilimit;
            gamma = lolimit;
        }
    }
    // gamma too low: move parallel to the gamma axis
    if gamma < lolimit {
        let delta = DHALF * (lolimit - gamma);
        gamma = pad;
        alpha -= delta;
        beta -= delta;
        if beta < lolimit {
            beta = lolimit;
            alpha = DONE - beta - gamma;
        } else if beta > hilimit {
            beta = hilimit;
            alpha = DONE - beta - gamma;
        }
    }
    (alpha, beta, gamma)
}

/// Multiply `v` by the upper triangular matrix with entries `s` (top left,
/// top right, bottom right), or by its inverse with `invert` (skew).
pub fn skew(v: [f64; 2], s: [f64; 3], invert: bool) -> [f64; 2] {
    let [sxx, sxy, syy] = s;
    if !invert {
        [sxx * v[0] + sxy * v[1], syy * v[1]]
    } else {
        let res1 = v[1] / syy;
        [(v[0] - sxy * res1) / sxx, res1]
    }
}

/// A translation and rotation, each applied only if given.
pub struct Affine {
    pub xorigin: f64,
    pub yorigin: f64,
    pub zorigin: f64,
    pub sinrot: f64,
    pub cosrot: f64,
    pub translate: bool,
    pub rotate: bool,
}

impl Affine {
    /// The transform with the given origin and rotation; an omitted origin
    /// coordinate is 0, and an omitted sine or cosine is the non-negative
    /// one matching the other (defaults).
    pub fn new(origin: [Option<f64>; 3], sinrot: Option<f64>, cosrot: Option<f64>) -> Affine {
        let mut a = Affine {
            xorigin: origin[0].unwrap_or(DZERO),
            yorigin: origin[1].unwrap_or(DZERO),
            zorigin: origin[2].unwrap_or(DZERO),
            sinrot: DZERO,
            cosrot: DONE,
            translate: origin.iter().any(|o| o.is_some()),
            rotate: sinrot.is_some() || cosrot.is_some(),
        };
        match (sinrot, cosrot) {
            (Some(s), Some(c)) => {
                a.sinrot = s;
                a.cosrot = c;
            }
            (Some(s), None) => {
                a.sinrot = s;
                a.cosrot = (DONE - s * s).sqrt();
            }
            (None, Some(c)) => {
                a.cosrot = c;
                a.sinrot = (DONE - c * c).sqrt();
            }
            (None, None) => {}
        }
        a
    }
}

/// Coordinates `p` in the frame of `a` (translated, then rotated), or with
/// `invert` back out of it (transform). Without a translation the forward
/// transform gives the origin, and the inverse leaves `p` as it is, as in
/// the Fortran, where the output is not set.
pub fn transform(p: [f64; 3], a: &Affine, invert: bool) -> [f64; 3] {
    let [xin, yin, zin] = p;
    if !invert {
        let mut out = if a.translate {
            [xin - a.xorigin, yin - a.yorigin, zin - a.zorigin]
        } else {
            [a.xorigin, a.yorigin, a.zorigin]
        };
        if a.rotate {
            let [x, y, _] = out;
            out[0] = x * a.cosrot + y * a.sinrot;
            out[1] = -x * a.sinrot + y * a.cosrot;
        }
        out
    } else {
        let (x, y) = if a.rotate {
            (
                xin * a.cosrot - yin * a.sinrot,
                xin * a.sinrot + yin * a.cosrot,
            )
        } else {
            (xin, yin)
        };
        if a.translate {
            [x + a.xorigin, y + a.yorigin, zin + a.zorigin]
        } else {
            p
        }
    }
}

/// Compose `a` onto the cumulative transform `t` (origin x, y, z, then the
/// sine and cosine of its rotation), or with `invert` remove it (compose).
pub fn compose(t: &mut [f64; 5], a: &Affine, invert: bool) {
    let [x0, y0, z0, s0, c0] = *t;
    let (xa, ya, za, sa, ca) = (a.xorigin, a.yorigin, a.zorigin, a.sinrot, a.cosrot);
    // A = (a, phi), T = (t, alpha); forward: alpha' = alpha + phi,
    // t' = t + R(alpha) a; inverse: alpha = alpha' - phi,
    // t = t' - R(alpha' - phi) a
    if !invert {
        if a.rotate {
            t[3] = ca * s0 + sa * c0;
            t[4] = ca * c0 - sa * s0;
        }
        if a.translate {
            t[0] = x0 + (c0 * xa - s0 * ya);
            t[1] = y0 + (s0 * xa + c0 * ya);
            t[2] = z0 + za;
        }
    } else {
        if a.rotate {
            t[3] = ca * s0 - sa * c0;
            t[4] = ca * c0 + sa * s0;
        }
        if a.translate {
            let (s, c) = (t[3], t[4]);
            t[0] = x0 - (c * xa - s * ya);
            t[1] = y0 - (s * xa + c * ya);
            t[2] = z0 - za;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clamp_moves_outside_points_onto_the_padded_triangle() {
        assert_eq!(clamp_bary(0.2, 0.3, 0.0), (0.2, 0.3, 0.5));
        assert_eq!(clamp_bary(-0.1, 0.5, 0.0), (0.0, 0.5, 0.5));
        assert_eq!(clamp_bary(-0.1, -0.1, 0.1), (0.1, 0.1, 0.8));
        let (a, b, g) = clamp_bary(0.75, 0.75, 0.0);
        assert_eq!((a, b, g), (0.5, 0.5, 0.0));
    }

    #[test]
    fn transform_round_trip() {
        let a = Affine::new([Some(1.0), Some(2.0), Some(3.0)], Some(1.0), Some(0.0));
        let p = [4.0, 6.0, 5.0];
        let q = transform(p, &a, false);
        assert_eq!(q, [4.0, -3.0, 2.0]);
        assert_eq!(transform(q, &a, true), p);
        // the cumulative transform maps local coordinates back out
        let mut t = [0.0, 0.0, 0.0, 0.0, 1.0];
        compose(&mut t, &a, false);
        assert_eq!(t, [1.0, 2.0, 3.0, 1.0, 0.0]);
        compose(&mut t, &a, true);
        assert_eq!(t, [0.0, 0.0, 0.0, 0.0, 1.0]);
        let b = Affine::new([None; 3], Some(0.0), None);
        assert_eq!((b.cosrot, b.translate, b.rotate), (1.0, false, true));
    }

    #[test]
    fn skew_inverts() {
        let s = [2.0, -1.0, 4.0];
        assert_eq!(skew(skew([1.0, 3.0], s, false), s, true), [1.0, 3.0]);
    }
}
