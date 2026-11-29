//! Geometry utilities (GeomUtil.f90); only point_in_polygon, clamp_bary,
//! and skew are ported.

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
    fn skew_inverts() {
        let s = [2.0, -1.0, 4.0];
        assert_eq!(skew(skew([1.0, 3.0], s, false), s, true), [1.0, 3.0]);
    }
}
