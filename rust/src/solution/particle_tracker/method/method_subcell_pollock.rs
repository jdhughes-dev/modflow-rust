//! Pollock's method in a rectangular subcell (MethodSubcellPollock.f90).
//!
//! The velocity varies linearly between opposite faces, so the travel
//! time to each face and the position at any time are analytic (Pollock's
//! method, adapted from MODPATH 7). The particle leaves through the face it
//! reaches first, unless the time step ends or the particle stops first;
//! the positions at the user tracking times on the way are reported too.
//! Positions are in subcell coordinates, from 0 to the subcell size.

pub mod ffi;

use super::exit_solution::{
    LinearExit, NO_EXIT_NO_OUTFLOW, NO_EXIT_STATIONARY, OK_EXIT, OK_EXIT_CONSTANT,
};
use crate::utilities::constants::{DONE, DSAME, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::math_util::is_close;

/// Size and face velocities of a rectangular subcell (SubcellRectType).
#[repr(C)]
pub struct SubcellRect {
    pub dx: f64,
    pub dy: f64,
    pub dz: f64,
    pub vx1: f64,
    pub vx2: f64,
    pub vy1: f64,
    pub vy2: f64,
    pub vz1: f64,
    pub vz2: f64,
}

/// the particle passed a user tracking time
pub const EVENT_USERTIME: i32 = 1;
/// the time step ended before the particle left the subcell
pub const EVENT_TIMESTEP: i32 = 2;
/// the particle left the subcell through face `face`
pub const EVENT_EXIT: i32 = 3;
/// the subcell has no exit
pub const EVENT_TERMINATE: i32 = 4;

/// Particle position and time at an event.
#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct Event {
    pub kind: i32,
    pub face: i32,
    pub x: f64,
    pub y: f64,
    pub z: f64,
    pub t: f64,
}

/// Travel time to exit in one direction, given the velocities at the low
/// and high faces, the size, and the position as a fraction of the size;
/// returns (status, velocity, velocity gradient, travel time)
/// (calculate_dt).
pub fn calculate_dt(v1: f64, v2: f64, dx: f64, xl: f64) -> (i32, f64, f64, f64) {
    let mut dt = 1.0e+20;
    let v2a = v2.abs();
    let v1a = v1.abs();
    let dv = v2 - v1;
    let dva = dv.abs();

    // uniform zero velocity
    let tol = 1.0e-15;
    if v2a < tol && v1a < tol {
        return (NO_EXIT_STATIONARY, DZERO, DZERO, dt);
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
        let x = xl * dx;
        if v1 > zro {
            dt = guarded_div(dx - x, v1, v1 > zro);
        }
        if v1 < zrom {
            dt = guarded_div(-x, v1, v1 < zrom);
        }
        if dt < DZERO {
            dt = DZERO;
        }
        return (OK_EXIT_CONSTANT, v1, DZERO, dt);
    }

    // linear variation; the velocity at the particle, exactly the face
    // velocity on a face
    let dvdx = dv / dx;
    let mut v = if xl <= DZERO {
        v1
    } else if xl >= DONE {
        v2
    } else {
        (DONE - xl) * v1 + xl * v2
    };

    // flow into the subcell from both sides
    if v1 >= DZERO && v2 <= DZERO {
        return (NO_EXIT_NO_OUTFLOW, v, dvdx, dt);
    }

    // a particle exactly on a flow divide is moved slightly off it
    if v1 <= DZERO && v2 >= DZERO && v.abs() <= DZERO {
        v = 1.0e-20;
        if v2 <= DZERO {
            v = -v;
        }
    }

    // the side of a divide the particle is on
    let vr1 = v1 / v;
    let vr2 = v2 / v;
    let mut vr = vr1;
    if vr <= DZERO {
        vr = vr2;
    }

    // the same direction throughout, no divide
    let v1v2 = v1 * v2;
    if v1v2 > DZERO {
        if v > DZERO {
            vr = vr2;
        }
        if v < DZERO {
            vr = vr1;
        }
    }

    // (nearly) stationary
    if vr.abs() < 1.0e-10 {
        return (NO_EXIT_STATIONARY, DZERO, DZERO, dt);
    }

    // a particle on the face it moves towards exits immediately
    if (xl <= DZERO && v < DZERO) || (xl >= DONE && v > DZERO) {
        dt = DZERO;
    } else {
        // max(dt, 0), as in the Fortran
        dt = vr.ln() / dvdx;
        dt = if dt > DZERO { dt } else { DZERO };
    }
    (OK_EXIT, v, dvdx, dt)
}

/// Position, as a fraction of the size, after a time `dt` from `x`; with
/// `velocity_profile` the velocity is the constant `v1` (new_x).
pub fn new_x(v: f64, dvdx: f64, v1: f64, dt: f64, x: f64, dx: f64, velocity_profile: bool) -> f64 {
    let mut newx = x;
    if velocity_profile {
        newx += v1 * dt / dx;
    } else if v != DZERO {
        newx += guarded_div(v * ((dvdx * dt).exp() - DONE), dvdx, v != DZERO) / dx;
    }
    newx.clamp(DZERO, DONE)
}

/// Exit in one direction (find_exit).
fn find_exit(v1: f64, v2: f64, dx: f64, xl: f64) -> LinearExit {
    let (status, v, dvdx, dt) = calculate_dt(v1, v2, dx, xl);
    LinearExit {
        status,
        iboundary: 0,
        dt,
        v,
        dvdx,
    }
}

/// Exits in the x, y, and z directions from (x0, y0, z0), as fractions of
/// the size, with the face each leaves through: 1 to 6 for -x, +x, -y, +y,
/// -z, +z (find_exits).
fn find_exits(s: &SubcellRect, x0: f64, y0: f64, z0: f64) -> [LinearExit; 3] {
    let mut exits = [
        find_exit(s.vx1, s.vx2, s.dx, x0),
        find_exit(s.vy1, s.vy2, s.dy, y0),
        find_exit(s.vz1, s.vz2, s.dz, z0),
    ];
    for (i, e) in exits.iter_mut().enumerate() {
        let low = 2 * i as i32 + 1;
        if e.v < DZERO {
            e.iboundary = low;
        } else if e.v > DZERO {
            e.iboundary = low + 1;
        }
    }
    exits
}

/// Direction (1 to 3) of the exit with the shortest travel time, 0 if
/// there is none (pick_exit).
///
/// Travel times within roundoff of each other (is_close) are tied, and
/// ties go to the first direction: x, then y, then z. A particle aimed
/// exactly at a corner or edge reaches its faces at the same time, but the
/// times come from different velocity components and can differ in the
/// last bits, which would let roundoff decide the neighbor it enters.
fn pick_exit(exits: &[LinearExit; 3]) -> usize {
    let mut exit_soln = 0;
    let mut dtmin = 1.0e+30;
    for (i, e) in exits.iter().enumerate() {
        let shorter = e.dt < dtmin && !is_close(e.dt, dtmin, DSAME, DZERO);
        if e.status < 2 && (i == 0 || shorter) {
            exit_soln = i + 1;
            dtmin = e.dt;
        }
    }
    exit_soln
}

impl SubcellRect {
    /// Position in direction `i` (0 to 2), as a fraction of the size, a
    /// time `dt` after the particle was at `x0`.
    fn coordinate(&self, e: &[LinearExit; 3], i: usize, dt: f64, x0: f64) -> f64 {
        let (v1, size) = match i {
            0 => (self.vx1, self.dx),
            1 => (self.vy1, self.dy),
            _ => (self.vz1, self.dz),
        };
        new_x(
            e[i].v,
            e[i].dvdx,
            v1,
            dt,
            x0,
            size,
            e[i].status == OK_EXIT_CONSTANT,
        )
    }

    /// Position, as fractions of the size, a time `dt` after the particle
    /// was at (x0, y0, z0).
    fn position(&self, e: &[LinearExit; 3], dt: f64, x0: f64, y0: f64, z0: f64) -> [f64; 3] {
        [
            self.coordinate(e, 0, dt, x0),
            self.coordinate(e, 1, dt, y0),
            self.coordinate(e, 2, dt, z0),
        ]
    }

    /// Track a particle at (x, y, z) and time `ttrack` until it leaves the
    /// subcell or `tmax`, passing the user tracking `times` (in increasing
    /// order) after `tusertime`, the last one reported; the events are written to `events` in the order they occur
    /// and their number returned (track_subcell).
    #[allow(clippy::too_many_arguments)]
    pub fn track(
        &self,
        x: f64,
        y: f64,
        z: f64,
        ttrack: f64,
        tusertime: f64,
        tmax: f64,
        times: &[f64],
        events: &mut [Event],
    ) -> usize {
        let t0 = ttrack;
        let mut tusertime = tusertime;
        let mut ttrack = ttrack;
        let mut n = 0;
        let (x0, y0, z0) = (x / self.dx, y / self.dy, z / self.dz);
        let exits = find_exits(self, x0, y0, z0);
        let exit_soln = pick_exit(&exits);
        let (exit_face, dtexit) = if exit_soln == 0 {
            (0, 1.0e+30)
        } else {
            (exits[exit_soln - 1].iboundary, exits[exit_soln - 1].dt)
        };
        let mut texit = ttrack + dtexit;

        // snap an exit within tolerance of the step end
        if t0 != tmax && is_close(texit, tmax, DSAME, DZERO) {
            texit = tmax;
        }

        // no exit in any direction
        if exits.iter().all(|e| e.status >= NO_EXIT_STATIONARY) {
            events[n] = Event {
                kind: EVENT_TERMINATE,
                face: 0,
                x,
                y,
                z,
                t: ttrack,
            };
            return n + 1;
        }

        // positions at the user tracking times before the exit
        let mut snap = !is_close(texit, t0, DSAME, DZERO);
        for &t in times {
            if t <= tusertime || t < ttrack {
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
            let [xn, yn, zn] = self.position(&exits, (t - t0).min(dtexit), x0, y0, z0);
            ttrack = t;
            tusertime = t;
            events[n] = Event {
                kind: EVENT_USERTIME,
                face: 0,
                x: xn * self.dx,
                y: yn * self.dy,
                z: zn * self.dz,
                t: ttrack,
            };
            n += 1;
        }

        // the time step ends first
        if texit > tmax {
            let [xn, yn, zn] = self.position(&exits, tmax - t0, x0, y0, z0);
            events[n] = Event {
                kind: EVENT_TIMESTEP,
                face: 0,
                x: xn * self.dx,
                y: yn * self.dy,
                z: zn * self.dz,
                t: tmax,
            };
            return n + 1;
        }

        // the particle leaves through exit_face, on that face
        let at_face = if exit_face % 2 == 0 { DONE } else { DZERO };
        let (xn, yn, zn) = match exit_face {
            1 | 2 => (
                at_face,
                self.coordinate(&exits, 1, dtexit, y0),
                self.coordinate(&exits, 2, dtexit, z0),
            ),
            3 | 4 => (
                self.coordinate(&exits, 0, dtexit, x0),
                at_face,
                self.coordinate(&exits, 2, dtexit, z0),
            ),
            5 | 6 => (
                self.coordinate(&exits, 0, dtexit, x0),
                self.coordinate(&exits, 1, dtexit, y0),
                at_face,
            ),
            _ => panic!("programmer error, invalid exit face {exit_face}"),
        };
        events[n] = Event {
            kind: EVENT_EXIT,
            face: exit_face,
            x: xn * self.dx,
            y: yn * self.dy,
            z: zn * self.dz,
            t: texit,
        };
        n + 1
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn subcell(vx1: f64, vx2: f64) -> SubcellRect {
        SubcellRect {
            dx: 2.0,
            dy: 1.0,
            dz: 1.0,
            vx1,
            vx2,
            vy1: 0.0,
            vy2: 0.0,
            vz1: 0.0,
            vz2: 0.0,
        }
    }

    #[test]
    fn constant_velocity_exit_time() {
        let (status, v, dvdx, dt) = calculate_dt(0.5, 0.5, 2.0, 0.25);
        assert_eq!((status, v, dvdx, dt), (OK_EXIT_CONSTANT, 0.5, 0.0, 3.0));
    }

    #[test]
    fn linear_velocity_exit_time_is_logarithmic() {
        // v doubles across the subcell; from the low face, t = ln(2) / dvdx
        let (status, v, dvdx, dt) = calculate_dt(1.0, 2.0, 2.0, 0.0);
        assert_eq!((status, v, dvdx), (OK_EXIT, 1.0, 0.5));
        assert_eq!(dt, 2.0f64.ln() / 0.5);
    }

    #[test]
    fn converging_flow_has_no_outflow() {
        assert_eq!(calculate_dt(1.0, -1.0, 1.0, 0.5).0, NO_EXIT_NO_OUTFLOW);
    }

    #[test]
    fn particle_passes_a_user_time_and_exits_the_high_x_face() {
        let s = subcell(0.5, 0.5);
        let mut events = [Event::default(); 3];
        let n = s.track(
            0.0,
            0.5,
            0.5,
            0.0,
            -f64::MAX,
            10.0,
            &[2.0, 5.0],
            &mut events,
        );
        assert_eq!(n, 2);
        assert_eq!(
            (events[0].kind, events[0].x, events[0].t),
            (EVENT_USERTIME, 1.0, 2.0)
        );
        assert_eq!((events[1].kind, events[1].face), (EVENT_EXIT, 2));
        assert_eq!((events[1].x, events[1].y, events[1].t), (2.0, 0.5, 4.0));
    }

    #[test]
    fn time_step_ends_before_the_exit() {
        let s = subcell(0.5, 0.5);
        let mut events = [Event::default(); 1];
        assert_eq!(
            s.track(0.0, 0.5, 0.5, 0.0, -f64::MAX, 1.0, &[], &mut events),
            1
        );
        assert_eq!(
            (events[0].kind, events[0].x, events[0].t),
            (EVENT_TIMESTEP, 0.5, 1.0)
        );
    }

    #[test]
    fn stagnant_subcell_terminates() {
        let s = subcell(0.0, 0.0);
        let mut events = [Event::default(); 1];
        assert_eq!(
            s.track(1.0, 0.5, 0.5, 3.0, -f64::MAX, 10.0, &[], &mut events),
            1
        );
        assert_eq!((events[0].kind, events[0].t), (EVENT_TERMINATE, 3.0));
    }
}
