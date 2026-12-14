//! Lateral travel across a triangular subcell (TernarySolveUtils.f90).
//!
//! The triangle is moved, rotated and skewed into the canonical right
//! triangle with corners (0, 0), (1, 0) and (0, 1), where the velocity,
//! interpolated linearly from the corners, gives an analytic path in the
//! barycentric coordinates alpha and beta. The exit time on each face is
//! found by solving for the beta at which the path meets the face.

use crate::utilities::constants::{DONE, DSAME, DTEN, DZERO};
use crate::utilities::geom_util::skew;
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::math_util::{is_close, zero_br, zero_ch};

/// Barycentric coordinates this close are treated as equal; narrower than
/// the nudge that moves a particle off a subcell face (DSAMEBARY).
pub const DSAMEBARY: f64 = DTEN * DSAME;

/// Analytic path of a particle in a canonical triangle (the module data of
/// TernarySolveUtils).
#[derive(Default)]
pub struct Ternary {
    /// rotation and skew from the triangle to the canonical one
    pub rxx: f64,
    pub rxy: f64,
    pub ryx: f64,
    pub ryy: f64,
    pub sxx: f64,
    pub sxy: f64,
    pub syy: f64,
    /// canonical velocities at the corners
    cv0: [f64; 2],
    cv1: [f64; 2],
    cv2: [f64; 2],
    /// velocity matrix W
    waa: f64,
    wab: f64,
    wbb: f64,
    /// analytic solution coefficients and case
    ca1: f64,
    ca2: f64,
    ca3: f64,
    cb1: f64,
    cb2: f64,
    icase: i32,
}

/// Lateral exit: travel time and face (1-based, 0 if none).
pub struct TriExit {
    pub texit: f64,
    pub itrifaceexit: i32,
}

/// Rotate `v` by the matrix with rows (rxx, rxy) and (ryx, ryy).
fn rotate(rxx: f64, rxy: f64, ryx: f64, ryy: f64, v: [f64; 2]) -> [f64; 2] {
    [rxx * v[0] + rxy * v[1], ryx * v[0] + ryy * v[1]]
}

impl Ternary {
    /// Transform the triangle (corners 0, 1, 2), its corner velocities, and
    /// the point (xi, yi) to the canonical configuration; returns the
    /// canonical (alpha, beta) of the point (canonical).
    #[allow(clippy::too_many_arguments)]
    pub fn canonical(
        &mut self,
        xy: [[f64; 2]; 3],
        v: [[f64; 2]; 3],
        xi: f64,
        yi: f64,
    ) -> (f64, f64) {
        let [x0, y0] = xy[0];
        let x1diff = xy[1][0] - x0;
        let y1diff = xy[1][1] - y0;
        let x2diff = xy[2][0] - x0;
        let y2diff = xy[2][1] - y0;
        let baselen = (x1diff * x1diff + y1diff * y1diff).sqrt();
        let oobaselen = DONE / baselen;
        let cosomega = x1diff * oobaselen;
        let sinomega = y1diff * oobaselen;
        self.rxx = cosomega;
        self.rxy = sinomega;
        self.ryx = -sinomega;
        self.ryy = cosomega;
        let alp1 = baselen;
        let (rxx, rxy, ryx, ryy) = (self.rxx, self.rxy, self.ryx, self.ryy);

        let [alp2, bet2] = rotate(rxx, rxy, ryx, ryy, [x2diff, y2diff]);
        let cv0 = rotate(rxx, rxy, ryx, ryy, v[0]);
        let cv1 = rotate(rxx, rxy, ryx, ryy, v[1]);
        let cv2 = rotate(rxx, rxy, ryx, ryy, v[2]);
        let [alpi, beti] = rotate(rxx, rxy, ryx, ryy, [xi - x0, yi - y0]);

        self.sxx = DONE / alp1;
        self.syy = DONE / bet2;
        self.sxy = -alp2 * self.sxx * self.syy;
        let s = [self.sxx, self.sxy, self.syy];
        self.cv0 = skew(cv0, s, false);
        self.cv1 = skew(cv1, s, false);
        self.cv2 = skew(cv2, s, false);
        let [alpi, beti] = skew([alpi, beti], s, false);
        (alpi, beti)
    }

    /// Elements of the velocity matrix W (get_w).
    fn get_w(&mut self) {
        self.waa = self.cv1[0] - self.cv0[0];
        self.wab = self.cv2[0] - self.cv0[0];
        self.wbb = self.cv2[1] - self.cv0[1];
    }

    /// Coefficients of the analytic solution from (alpi, beti)
    /// (solve_coefs).
    fn solve_coefs(&mut self, alpi: f64, beti: f64) {
        let zerotol = 1.0e-10;
        let (waa, wab, wbb, cv0) = (self.waa, self.wab, self.wbb, self.cv0);
        if wbb.abs() > zerotol {
            let wratv = guarded_div(wab, wbb, true) * cv0[1];
            let acoef = cv0[0] - wratv;
            let bcoef = wratv + wab * beti;
            let vfact = guarded_div(cv0[1], wbb, true);
            self.cb1 = -vfact;
            self.cb2 = vfact + beti;
            if waa.abs() > zerotol {
                let afact = guarded_div(acoef, waa, true);
                if (wbb - waa).abs() > zerotol {
                    let bfact = guarded_div(bcoef, wbb - waa, true);
                    self.ca1 = -afact;
                    self.ca2 = alpi + afact - bfact;
                    self.ca3 = bfact;
                    self.icase = 1;
                } else {
                    self.ca1 = -afact;
                    self.ca2 = alpi + afact;
                    self.ca3 = bcoef;
                    self.icase = -1;
                }
            } else {
                let bfact = guarded_div(bcoef, wbb, true);
                self.ca1 = alpi - bfact;
                self.ca2 = acoef;
                self.ca3 = bfact;
                self.icase = 2;
            }
        } else {
            self.cb1 = beti;
            self.cb2 = cv0[1];
            if waa.abs() > zerotol {
                let oowaa = guarded_div(1.0, waa, true);
                let vfact = (wab * oowaa) * cv0[1];
                self.ca1 = -oowaa * (cv0[0] + wab * beti + vfact);
                self.ca2 = -vfact;
                self.ca3 = alpi - self.ca1;
                self.icase = 3;
            } else {
                self.ca1 = alpi;
                self.ca2 = cv0[0] + wab * beti;
                self.ca3 = 5.0e-1 * wab * cv0[1];
                self.icase = 4;
            }
        }
    }

    /// (alpha, beta) at time t (step_analytical).
    pub fn step_analytical(&self, t: f64) -> (f64, f64) {
        let (waa, wbb) = (self.waa, self.wbb);
        let (ca1, ca2, ca3, cb1, cb2) = (self.ca1, self.ca2, self.ca3, self.cb1, self.cb2);
        match self.icase {
            1 => (
                ca1 + ca2 * (waa * t).exp() + ca3 * (wbb * t).exp(),
                cb1 + cb2 * (wbb * t).exp(),
            ),
            -1 => (
                ca1 + (ca2 + ca3 * t) * (waa * t).exp(),
                cb1 + cb2 * (wbb * t).exp(),
            ),
            2 => (
                ca1 + ca2 * t + ca3 * (wbb * t).exp(),
                cb1 + cb2 * (wbb * t).exp(),
            ),
            3 => (ca1 + ca2 * t + ca3 * (waa * t).exp(), cb1 + cb2 * t),
            _ => (ca1 + (ca2 + ca3 * t) * t, cb1 + cb2 * t),
        }
    }

    /// Time and alpha at which the path reaches `bet` (get_t_alpt).
    fn get_t_alpt(&self, bet: f64) -> (f64, f64) {
        let zerotol = 1.0e-10;
        let mut term = (bet - self.cb1) / self.cb2;
        let waatlim = 50.0;
        let ewaatlim: f64 = 5.0e+21;
        let (waa, wbb) = (self.waa, self.wbb);
        let (ca1, ca2, ca3) = (self.ca1, self.ca2, self.ca3);
        match self.icase {
            1 => {
                term = term.max(zerotol);
                let t = guarded_div(term.ln(), wbb, true);
                let waat = waa * t;
                if waat > waatlim {
                    (t, ewaatlim.copysign(ca2))
                } else {
                    (t, ca1 + ca2 * waat.exp() + ca3 * term)
                }
            }
            -1 => {
                term = term.max(zerotol);
                let t = guarded_div(term.ln(), wbb, true);
                let waat = waa * t;
                let coef = ca2 + ca3 * t;
                if waat > waatlim {
                    (t, ewaatlim.copysign(coef))
                } else {
                    (t, ca1 + coef * waat.exp())
                }
            }
            2 => {
                term = term.max(zerotol);
                let t = guarded_div(term.ln(), wbb, true);
                (t, ca1 + ca2 * t + ca3 * term)
            }
            3 => {
                let t = term;
                let waat = waa * t;
                if waat > waatlim {
                    (t, ewaatlim.copysign(ca3))
                } else {
                    (t, ca1 + ca2 * t + ca3 * waat.exp())
                }
            }
            _ => {
                let t = term;
                (t, ca1 + (ca2 + ca3 * t) * t)
            }
        }
    }

    /// Range of beta along a face with outflow, from the normal velocities
    /// at its ends (get_bet_outflow_bary).
    fn get_bet_outflow_bary(vn1: f64, vn2: f64) -> (f64, f64) {
        let vndiff = vn2 - vn1;
        if vn1 < DZERO {
            // outflow at the vn1 corner
            if vn2 <= DZERO {
                (DZERO, DONE)
            } else {
                (DZERO, guarded_div(-vn1, vndiff, true))
            }
        } else {
            // outflow at the vn2 corner
            if vn1 <= DZERO {
                (DZERO, DONE)
            } else {
                (guarded_div(-vn1, vndiff, true), DONE)
            }
        }
    }

    /// Limits on beta along the path and its trend (-1, 0, or 1); returns
    /// (low, high, trend) (get_bet_soln_limits).
    fn get_bet_soln_limits(&self, beti: f64) -> (f64, f64, i32) {
        let (cv0, wbb) = (self.cv0, self.wbb);
        if self.icase > 2 {
            if cv0[1] > DZERO {
                (beti, f64::MAX, 1)
            } else if cv0[1] < DZERO {
                (-f64::MAX, beti, -1)
            } else {
                (beti, beti, 0)
            }
        } else if wbb > DZERO {
            let betlim = guarded_div(-cv0[1], wbb, true);
            if beti > betlim {
                (beti, f64::MAX, 1)
            } else if beti < betlim {
                (-f64::MAX, beti, -1)
            } else {
                (beti, beti, 0)
            }
        } else if wbb < DZERO {
            let betlim = guarded_div(-cv0[1], wbb, true);
            if beti > betlim {
                (betlim, beti, -1)
            } else if beti < betlim {
                (beti, betlim, 1)
            } else {
                (beti, beti, 0)
            }
        } else {
            unreachable!("wbb is nonzero for cases 1, -1 and 2")
        }
    }

    /// Value on face 1 (gamma = 0) or face 2 (alpha = 0) of the path at
    /// beta (fbary1, fbary2).
    fn fbary(&self, itriface: i32, bet: f64) -> f64 {
        let (_, alpt) = self.get_t_alpt(bet);
        if itriface == 1 {
            DONE - alpt - bet
        } else {
            alpt
        }
    }

    /// Exit time on canonical face `itriface` (0: beta = 0, 1: gamma = 0,
    /// 2: alpha = 0), f64::MAX if none (find_exit_bary).
    fn find_exit_bary(
        &self,
        isolv: i32,
        itriface: i32,
        itrifaceenter: i32,
        alpi: f64,
        beti: f64,
        tol: f64,
    ) -> f64 {
        let zerotol = 1.0e-10;
        let huge = f64::MAX;
        let (cv0, cv1, cv2) = (self.cv0, self.cv1, self.cv2);
        let (waa, wab, wbb) = (self.waa, self.wab, self.wbb);
        let texit;

        if itriface == 0 {
            if itrifaceenter == 0 {
                // entrance face; the normal velocity is uniform along it
                texit = huge;
            } else if cv0[1] >= DZERO {
                // inflow or no flow
                texit = huge;
            } else {
                // the beta velocity keeps its sign along the path
                let vbeti = cv0[1] + wbb * beti;
                if vbeti >= DZERO {
                    texit = huge;
                } else {
                    // alpt within the edge, allowing roundoff at corners
                    let (t, alpt) = self.get_t_alpt(DZERO);
                    if (-DSAMEBARY..=DONE + DSAMEBARY).contains(&alpt) {
                        texit = t;
                    } else {
                        texit = huge;
                    }
                }
            }
        } else {
            // normal velocities at the ends of the face
            let (v1n, v2n) = if itriface == 1 {
                (-cv1[0] - cv1[1], -cv2[0] - cv2[1])
            } else {
                (cv0[0], cv2[0])
            };
            if v1n >= DZERO && v2n >= DZERO {
                // no outflow anywhere on the face
                texit = huge;
            } else {
                let (betoutlo, betouthi) = Self::get_bet_outflow_bary(v1n, v2n);
                let (betsollo, betsolhi, ibettrend) = self.get_bet_soln_limits(beti);
                if ibettrend == 0 {
                    // constant beta: an exit if it lies in the outflow range
                    if beti > betouthi || beti < betoutlo {
                        texit = huge;
                    } else {
                        // the alpha velocity keeps its sign along the path
                        let v0alpstar = cv0[0] + wab * beti;
                        let valpi = v0alpstar + waa * alpi;
                        if (itriface == 1 && valpi <= DZERO) || (itriface == 2 && valpi >= DZERO) {
                            texit = huge;
                        } else {
                            let alpexit = if itriface == 1 { DONE - beti } else { DZERO };
                            if waa.abs() > zerotol {
                                let alplim = guarded_div(-v0alpstar, waa, true);
                                texit = guarded_div(
                                    guarded_div(alpexit - alplim, alpi - alplim, true).ln(),
                                    waa,
                                    true,
                                );
                            } else {
                                texit = guarded_div(alpexit - alpi, v0alpstar, true);
                            }
                        }
                    }
                } else {
                    // varying beta: combine the outflow and path limits
                    let bethi = betouthi.min(betsolhi);
                    let betlo = betoutlo.max(betsollo);
                    if betlo > bethi {
                        texit = huge;
                    } else {
                        let (_, alphi) = self.get_t_alpt(bethi);
                        let (_, alplo) = self.get_t_alpt(betlo);
                        let (fax, fbx) = if itriface == 1 {
                            (DONE - betlo - alplo, DONE - bethi - alphi)
                        } else {
                            (alplo, alphi)
                        };
                        if fax * fbx > DZERO {
                            // root not bracketed
                            texit = huge;
                        } else {
                            let f = |bet: f64| self.fbary(itriface, bet);
                            let betexit = match isolv {
                                1 => zero_br(betlo, bethi, &f, tol),
                                2 => zero_ch(betlo, bethi, &f, tol),
                                _ => panic!("Invalid isolv, expected one of: 1, 2"),
                            };
                            texit = self.get_t_alpt(betexit).0;
                        }
                    }
                }
            }
        }

        if texit != huge && texit < DZERO {
            panic!("texit is negative (unexpected)");
        }
        texit
    }

    /// Travel time to the first face the path reaches from (alpi, beti),
    /// entering through face `itrifaceenter` (0-based, 999 if none)
    /// (traverse_triangle).
    pub fn traverse_triangle(
        &mut self,
        isolv: i32,
        tol: f64,
        itrifaceenter: i32,
        alpi: f64,
        beti: f64,
    ) -> TriExit {
        self.get_w();
        self.solve_coefs(alpi, beti);
        let texit0 = self.find_exit_bary(isolv, 0, itrifaceenter, alpi, beti, tol);
        let texit1 = self.find_exit_bary(isolv, 1, itrifaceenter, alpi, beti, tol);
        let texit2 = self.find_exit_bary(isolv, 2, itrifaceenter, alpi, beti, tol);
        let mut texit = texit0.min(texit1).min(texit2);

        // the exit face is 1-based; exit times within roundoff are tied,
        // as at a corner, and ties go to the lowest-numbered face
        let mut itrifaceexit;
        if is_close(texit0, texit, DSAME, DZERO) {
            texit = texit0;
            itrifaceexit = 1;
        } else if is_close(texit1, texit, DSAME, DZERO) {
            texit = texit1;
            itrifaceexit = 2;
        } else {
            texit = texit2;
            itrifaceexit = 3;
        }
        if texit == f64::MAX {
            itrifaceexit = 0;
            if let Some((t, iface)) = self.exit_at_vertex(beti) {
                texit = t;
                itrifaceexit = iface;
            }
        }
        TriExit {
            texit,
            itrifaceexit,
        }
    }

    /// Exit time and face (1-based) through a vertex when no face finds an
    /// exit; none if the path approaches a stagnation point
    /// (exit_at_vertex).
    fn exit_at_vertex(&self, beti: f64) -> Option<(f64, i32)> {
        // Roundoff has put the crossing just past a vertex. Beta is
        // monotone along the path, so if it reaches 0 the particle exits
        // through face 0 (beta = 0), and if it reaches 1 at vertex 2.
        let (betsollo, betsolhi, ibettrend) = self.get_bet_soln_limits(beti);
        if ibettrend < 0 && betsollo < DZERO {
            let (t, _) = self.get_t_alpt(DZERO);
            if t <= DZERO {
                return None;
            }
            Some((t, 1))
        } else if ibettrend > 0 && betsolhi > DONE {
            let (t, _) = self.get_t_alpt(DONE);
            if t <= DZERO {
                return None;
            }
            Some((t, 2))
        } else {
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn uniform_flow_leaves_through_the_hypotenuse() {
        // right triangle (0,0), (2,0), (0,2) with uniform velocity (1, 0)
        let mut tern = Ternary::default();
        let xy = [[0.0, 0.0], [2.0, 0.0], [0.0, 2.0]];
        let v = [[1.0, 0.0]; 3];
        let (alpi, beti) = tern.canonical(xy, v, 0.0, 1.0);
        assert_eq!((alpi, beti), (0.0, 0.5));
        let exit = tern.traverse_triangle(1, 1.0e-10, 999, alpi, beti);
        assert_eq!(exit.itrifaceexit, 2);
        assert_eq!(exit.texit, 1.0);
        assert_eq!(tern.step_analytical(exit.texit), (0.5, 0.5));
    }

    #[test]
    fn stagnant_triangle_has_no_exit() {
        let mut tern = Ternary::default();
        let xy = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
        let (alpi, beti) = tern.canonical(xy, [[0.0, 0.0]; 3], 0.25, 0.25);
        let exit = tern.traverse_triangle(1, 1.0e-10, 999, alpi, beti);
        assert_eq!((exit.itrifaceexit, exit.texit), (0, f64::MAX));
    }
}
