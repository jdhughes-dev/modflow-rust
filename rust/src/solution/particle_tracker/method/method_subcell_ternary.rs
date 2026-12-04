//! Ternary method in a triangular subcell (MethodSubcellTernary.f90).
//!
//! The lateral velocity is interpolated linearly from the corners of the
//! triangle and the vertical velocity linearly from the bottom to the top,
//! so the lateral path is analytic in barycentric coordinates
//! (`ternary_solve_utils.rs`) and the vertical one as in Pollock's method.
//! The particle leaves through the face it reaches first, unless the time
//! step ends or the particle stops first; the positions at the user
//! tracking times on the way are reported too.

pub mod ffi;

use super::exit_solution::{
    LinearExit, NO_EXIT_NO_OUTFLOW, NO_EXIT_STATIONARY, OK_EXIT, OK_EXIT_CONSTANT,
};
use super::method_subcell_pollock::{
    EVENT_EXIT, EVENT_TERMINATE, EVENT_TIMESTEP, EVENT_USERTIME, Event,
};
use super::ternary_solve_utils::{Ternary, TriExit};
use crate::utilities::constants::{DEP3, DONE, DSAME, DZERO};
use crate::utilities::geom_util::{clamp_bary, skew};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::math_util::is_close;

/// Corners, corner velocities, and vertical extent and velocities of a
/// triangular subcell (SubcellTriType).
#[repr(C)]
pub struct SubcellTri {
    pub x0: f64,
    pub y0: f64,
    pub x1: f64,
    pub y1: f64,
    pub x2: f64,
    pub y2: f64,
    pub v0x: f64,
    pub v0y: f64,
    pub v1x: f64,
    pub v1y: f64,
    pub v2x: f64,
    pub v2y: f64,
    pub ztop: f64,
    pub zbot: f64,
    pub dz: f64,
    pub vztop: f64,
    pub vzbot: f64,
}

/// Particle state at the start of a track.
#[repr(C)]
pub struct TriParticle {
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub ttrack: f64,
    /// last user tracking time reported
    pub tusertime: f64,
    /// exit solution tolerance
    pub extol: f64,
    /// subcell face the particle entered through, 0 if none
    pub iboundary: i32,
    /// lateral solution method: 1 (or 0) Brent, 2 Chandrupatla
    pub iexmeth: i32,
}

/// Vertical travel time, given the velocities at the bottom and top, the
/// thickness, and the position as a fraction of it; returns the exit and
/// the face (-1 bottom, -2 top, 0 none) (calculate_dt).
pub fn calculate_dt(v1: f64, v2: f64, dx: f64, xl: f64) -> (LinearExit, i32) {
    let mut e = LinearExit {
        status: -1,
        iboundary: 0,
        dt: 1.0e+20,
        v: DZERO,
        dvdx: DZERO,
    };
    let mut itopbotexit = -1;
    let v2a = v2.abs();
    let v1a = v1.abs();
    let dv = v2 - v1;
    let dva = dv.abs();

    // uniform zero velocity
    let tol = 1.0e-15;
    if v2a < tol && v1a < tol {
        e.status = NO_EXIT_STATIONARY;
        return (e, 0);
    }

    // uniform nonzero velocity
    let mut vv = v1a;
    if v2a > vv {
        vv = v2a;
    }
    let vvv = dva / vv;
    if vvv < 1.0e-4 {
        let zro = tol;
        let zrom = -zro;
        e.v = v1;
        let x = xl * dx;
        if v1 > zro {
            e.dt = guarded_div(dx - x, v1, v1 > zro);
            itopbotexit = -2;
        }
        if v1 < zrom {
            e.dt = guarded_div(-x, v1, v1 < zrom);
            itopbotexit = -1;
        }
        if e.dt < DZERO {
            e.dt = DZERO;
        }
        e.status = OK_EXIT_CONSTANT;
        return (e, itopbotexit);
    }

    // linear variation; the velocity at the particle, exactly the face
    // velocity on a face
    e.dvdx = dv / dx;
    e.v = if xl <= DZERO {
        v1
    } else if xl >= DONE {
        v2
    } else {
        (DONE - xl) * v1 + xl * v2
    };

    // flow into the subcell from both sides
    if v1 >= DZERO && v2 <= DZERO {
        e.status = NO_EXIT_NO_OUTFLOW;
        return (e, 0);
    }

    // a particle exactly on a flow divide is moved slightly off it
    if v1 <= DZERO && v2 >= DZERO && e.v.abs() <= DZERO {
        e.v = 1.0e-20;
        if v2 <= DZERO {
            e.v = -e.v;
        }
    }

    // the side of a divide the particle is on
    let vr1 = v1 / e.v;
    let vr2 = v2 / e.v;
    let mut vr = vr1;
    itopbotexit = -1;
    if vr <= DZERO {
        vr = vr2;
        itopbotexit = -2;
    }

    // the same direction throughout, no divide
    let v1v2 = v1 * v2;
    if v1v2 > DZERO {
        if e.v > DZERO {
            vr = vr2;
            itopbotexit = -2;
        }
        if e.v < DZERO {
            vr = vr1;
            itopbotexit = -1;
        }
    }

    // a particle on the face it moves towards exits immediately
    if (xl <= DZERO && e.v < DZERO) || (xl >= DONE && e.v > DZERO) {
        e.dt = DZERO;
    } else {
        // max(dt, 0), as in the Fortran
        let dt = vr.abs().ln() / e.dvdx;
        e.dt = if dt > DZERO { dt } else { DZERO };
    }
    e.status = OK_EXIT;
    (e, itopbotexit)
}

/// Exit solutions of a track across the subcell.
struct Exits {
    /// vertical exit; iboundary 4 bottom, 5 top
    z: LinearExit,
    itopbotexit: i32,
    /// lateral exit; itrifaceexit is the face, 1 to 3
    lateral: TriExit,
    /// path in the canonical triangle
    tern: Ternary,
    /// starting elevation, clamped to the subcell
    z0: f64,
}

impl SubcellTri {
    /// Exit solutions in the vertical and lateral directions (find_exits).
    fn find_exits(&self, p: &TriParticle, isolv: i32) -> Exits {
        let mut tern = Ternary::default();
        let xy = [[self.x0, self.y0], [self.x1, self.y1], [self.x2, self.y2]];
        let v = [
            [self.v0x, self.v0y],
            [self.v1x, self.v1y],
            [self.v2x, self.v2y],
        ];
        let (alpi, beti) = tern.canonical(xy, v, p.x, p.y);

        // nudge the particle just inside the canonical triangle
        let (alpi, beti, _) = clamp_bary(alpi, beti, DSAME * DEP3);

        // vertical solution from z clamped to the subcell
        let zirel = ((p.z - self.zbot) / self.dz).clamp(DZERO, DONE);
        let z0 = self.zbot + zirel * self.dz;
        let (mut z, itopbotexit) = calculate_dt(self.vzbot, self.vztop, self.dz, zirel);

        // lateral solution
        let mut itrifaceenter = p.iboundary - 1;
        if itrifaceenter == -1 {
            itrifaceenter = 999;
        }
        let lateral = tern.traverse_triangle(isolv, p.extol, itrifaceenter, alpi, beti);

        if itopbotexit != 0 {
            z.iboundary = if itopbotexit == -1 { 4 } else { 5 };
        }
        Exits {
            z,
            itopbotexit,
            lateral,
            tern,
            z0,
        }
    }

    /// Position after `dt`, exactly on `exitface` if it is nonzero
    /// (calculate_xyz_position).
    fn position(&self, e: &Exits, dt: f64, exitface: i32) -> [f64; 3] {
        let (mut alp, mut bet) = e.tern.step_analytical(dt);
        if exitface == 1 {
            bet = DZERO;
        } else if exitface == 2 {
            alp = DONE - bet;
        } else if exitface == 3 {
            alp = DZERO;
        }

        let z = if exitface == 4 {
            self.zbot
        } else if exitface == 5 {
            self.ztop
        } else if e.z.status == NO_EXIT_STATIONARY {
            e.z0
        } else if e.z.status == OK_EXIT_CONSTANT {
            e.z0 + e.z.v * dt
        } else {
            let az = e.z.dvdx;
            self.zbot + guarded_div(e.z.v * (az * dt).exp() - self.vzbot, az, true)
        };

        // back from the canonical triangle
        let t = &e.tern;
        let loc = skew([alp, bet], [t.sxx, t.sxy, t.syy], true);
        let x = t.rxx * loc[0] + t.ryx * loc[1] + self.x0;
        let y = t.rxy * loc[0] + t.ryy * loc[1] + self.y0;
        [x, y, z]
    }

    /// Track a particle until it leaves the subcell or `tmax`, passing the
    /// user tracking `times` (in increasing order); the events are written
    /// to `events` in the order they occur and their number returned
    /// (track_subcell).
    pub fn track(&self, p: &TriParticle, tmax: f64, times: &[f64], events: &mut [Event]) -> usize {
        let isolv = if p.iexmeth == 0 { 1 } else { p.iexmeth };
        let t0 = p.ttrack;
        let mut n = 0;
        let e = self.find_exits(p, isolv);
        let terminate = Event {
            kind: EVENT_TERMINATE,
            face: 0,
            x: p.x,
            y: p.y,
            z: p.z,
            t: t0,
        };

        // no exit face
        if e.itopbotexit == 0 && e.lateral.itrifaceexit == 0 {
            events[n] = terminate;
            return n + 1;
        }

        // earliest exit; times within roundoff of each other are tied, and
        // ties go to the lateral face, as z comes last in the Pollock
        // method (pick_exit)
        let lateral_face = e.lateral.itrifaceexit;
        let top_or_bottom_first =
            e.z.dt < e.lateral.texit && !is_close(e.z.dt, e.lateral.texit, DSAME, DZERO);
        let (mut exit_face, dtexit) = if e.itopbotexit == 0 {
            (lateral_face, e.lateral.texit)
        } else if e.lateral.itrifaceexit == 0 || top_or_bottom_first {
            (e.z.iboundary, e.z.dt)
        } else {
            (lateral_face, e.lateral.texit)
        };
        if dtexit < DZERO {
            events[n] = terminate;
            return n + 1;
        }
        let mut texit = t0 + dtexit;

        // snap an exit within tolerance of the step end
        if t0 != tmax && is_close(texit, tmax, DSAME, DZERO) {
            texit = tmax;
        }

        // positions at the user tracking times before the exit
        let mut tusertime = p.tusertime;
        let mut snap = !is_close(texit, t0, DSAME, DZERO);
        for &t in times {
            if t <= tusertime || t < t0 {
                continue;
            }
            // snap the exit to the first tracking time after it, if within
            // tolerance and the subcell isn't crossed within tolerance
            if t > texit {
                if snap && t <= tmax && is_close(t, texit, DSAME, DZERO) {
                    texit = t;
                }
                snap = false;
            }
            if t > texit || t > tmax {
                break;
            }
            let [x, y, z] = self.position(&e, (t - t0).min(dtexit), 0);
            tusertime = t;
            events[n] = Event {
                kind: EVENT_USERTIME,
                face: 0,
                x,
                y,
                z,
                t,
            };
            n += 1;
        }

        // the time step ends first, or the particle leaves
        let (kind, t, dt) = if texit > tmax {
            exit_face = 0;
            (EVENT_TIMESTEP, tmax, tmax - t0)
        } else {
            (EVENT_EXIT, texit, dtexit)
        };
        let [x, y, z] = self.position(&e, dt, exit_face);
        events[n] = Event {
            kind,
            face: exit_face,
            x,
            y,
            z,
            t,
        };
        n + 1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn subcell(vx: f64, vz: f64) -> SubcellTri {
        SubcellTri {
            x0: 0.0,
            y0: 0.0,
            x1: 2.0,
            y1: 0.0,
            x2: 0.0,
            y2: 2.0,
            v0x: vx,
            v0y: 0.0,
            v1x: vx,
            v1y: 0.0,
            v2x: vx,
            v2y: 0.0,
            ztop: 1.0,
            zbot: 0.0,
            dz: 1.0,
            vztop: vz,
            vzbot: vz,
        }
    }

    fn particle(x: f64, y: f64) -> TriParticle {
        TriParticle {
            x,
            y,
            z: 0.5,
            ttrack: 0.0,
            tusertime: -f64::MAX,
            extol: 1.0e-10,
            iboundary: 0,
            iexmeth: 0,
        }
    }

    #[test]
    fn vertical_exit_time_is_logarithmic() {
        let (e, face) = calculate_dt(1.0, 2.0, 2.0, 0.0);
        assert_eq!((e.status, face, e.v, e.dvdx), (OK_EXIT, -2, 1.0, 0.5));
        assert_eq!(e.dt, 2.0f64.ln() / 0.5);
    }

    #[test]
    fn particle_passes_a_user_time_and_exits_the_hypotenuse() {
        let s = subcell(1.0, 0.0);
        let mut events = [Event::default(); 2];
        let n = s.track(&particle(0.5, 1.0), 10.0, &[0.25], &mut events);
        assert_eq!(n, 2);
        assert_eq!(
            (events[0].kind, events[0].x, events[0].y),
            (EVENT_USERTIME, 0.75, 1.0)
        );
        assert_eq!(
            (events[1].kind, events[1].face, events[1].t),
            (EVENT_EXIT, 2, 0.5)
        );
        assert_eq!((events[1].x, events[1].y, events[1].z), (1.0, 1.0, 0.5));
    }

    #[test]
    fn rising_particle_exits_the_top() {
        let s = subcell(0.0, 0.25);
        let mut events = [Event::default(); 1];
        assert_eq!(s.track(&particle(0.5, 0.5), 10.0, &[], &mut events), 1);
        assert_eq!(
            (events[0].kind, events[0].face, events[0].t),
            (EVENT_EXIT, 5, 2.0)
        );
        assert_eq!(events[0].z, 1.0);
    }

    #[test]
    fn stagnant_subcell_terminates() {
        let s = subcell(0.0, 0.0);
        let mut events = [Event::default(); 1];
        assert_eq!(s.track(&particle(0.5, 0.5), 10.0, &[], &mut events), 1);
        assert_eq!(events[0].kind, EVENT_TERMINATE);
    }
}
