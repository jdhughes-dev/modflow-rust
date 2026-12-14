//! Ternary method in a polygonal cell (MethodCellTernary.f90).
//!
//! The cell is divided into triangles, each with one side on a cell face
//! and the cell centroid as its third corner. The velocity at each corner
//! is found so that the flow across each face matches the face flow, the
//! divergence is uniform, and the curl of the head gradient around the
//! cell is zero; the subcell method interpolates it linearly between the
//! corners of each triangle.

pub mod ffi;

use super::ternary_solve_utils::DSAMEBARY;
use crate::utilities::constants::{DHALF, DONE, DSIX, DTWO, DZERO};

/// A polygonal cell (CellDefnType).
pub struct PolyCell<'a> {
    /// vertices (x, y), clockwise, closed: the last repeats the first
    pub polyvert: &'a [[f64; 2]],
    pub top: f64,
    pub bot: f64,
    pub porosity: f64,
    pub retfactor: f64,
    /// flow into the cell across each face, then the bottom and top at
    /// npolyverts + 1 and npolyverts + 2 (0-based)
    pub faceflow: &'a [f64],
}

/// Vertices in cell coordinates and the velocities of a ternary cell.
#[derive(Default)]
pub struct TernaryCell {
    /// cell origin: the corner of its bounding box nearest the model origin
    pub xorigin: f64,
    pub yorigin: f64,
    /// vertices, and the vertices that follow them clockwise
    pub xvert: Vec<f64>,
    pub yvert: Vec<f64>,
    pub xvertnext: Vec<f64>,
    pub yvertnext: Vec<f64>,
    /// velocities at the two cell corners of each subcell
    pub vv0x: Vec<f64>,
    pub vv0y: Vec<f64>,
    pub vv1x: Vec<f64>,
    pub vv1y: Vec<f64>,
    /// centroid and its velocity
    pub xctr: f64,
    pub yctr: f64,
    pub vctrx: f64,
    pub vctry: f64,
    pub ztop: f64,
    pub zbot: f64,
    pub dz: f64,
    pub vztop: f64,
    pub vzbot: f64,
    /// normal velocity out of each face
    vne: Vec<f64>,
}

/// Geometry of the subcells used to find the corner velocities.
struct Geometry {
    le: Vec<f64>,
    li: Vec<f64>,
    lm: Vec<f64>,
    areasub: Vec<f64>,
    areacell: f64,
    divcell: f64,
    unintx: Vec<f64>,
    uninty: Vec<f64>,
    unextx: Vec<f64>,
    unexty: Vec<f64>,
    unintxnext: Vec<f64>,
    unintynext: Vec<f64>,
    kappax: Vec<f64>,
    kappay: Vec<f64>,
}

/// Velocities at the midpoints of the interior edges of each subcell.
#[derive(Default)]
struct Midpoints {
    vm0x: Vec<f64>,
    vm0y: Vec<f64>,
    vm1x: Vec<f64>,
    vm1y: Vec<f64>,
}

/// Signed area of a polygon, positive if clockwise (area).
pub fn area(xv: &[f64], yv: &[f64]) -> f64 {
    let n = xv.len();
    let mut s = DZERO;
    for i in 0..n {
        let j = (i + 1) % n;
        s += xv[i] * yv[j] - xv[j] * yv[i];
    }
    -DHALF * s
}

/// The value of `v` with the smallest magnitude, the first if tied.
fn nearest_zero(v: impl Iterator<Item = f64>) -> f64 {
    let mut best = f64::NAN;
    let mut amin = f64::INFINITY;
    for x in v {
        if x.abs() < amin {
            amin = x.abs();
            best = x;
        }
    }
    best
}

impl TernaryCell {
    /// Vertices in cell coordinates and the corner, centroid, top, and
    /// bottom velocities of `cell` (apply_mct, vertvelo).
    pub fn new(cell: &PolyCell) -> TernaryCell {
        let n = cell.polyvert.len() - 1;
        let mut c = TernaryCell {
            xorigin: nearest_zero(cell.polyvert.iter().map(|p| p[0])),
            yorigin: nearest_zero(cell.polyvert.iter().map(|p| p[1])),
            ..Default::default()
        };
        for p in &cell.polyvert[..n] {
            c.xvert.push(p[0] - c.xorigin);
            c.yvert.push(p[1] - c.yorigin);
        }
        c.ztop = cell.top;
        c.zbot = cell.bot;
        c.dz = c.ztop - c.zbot;
        for i in 0..n {
            c.xvertnext.push(c.xvert[(i + 1) % n]);
            c.yvertnext.push(c.yvert[(i + 1) % n]);
        }
        c.vertvelo(cell);
        c
    }

    /// Corner, centroid, top, and bottom velocities (vertvelo).
    fn vertvelo(&mut self, cell: &PolyCell) {
        let n = self.xvert.len();
        let (xv, yv) = (&self.xvert, &self.yvert);
        let (xn, yn) = (&self.xvertnext, &self.yvertnext);
        let next = |i: usize| (i + 1) % n;

        // exterior edge (outward) unit normals and lengths
        let mut le = vec![DZERO; n];
        let mut unextx = vec![DZERO; n];
        let mut unexty = vec![DZERO; n];
        for i in 0..n {
            let wk1 = xn[i] - xv[i];
            let wk2 = yn[i] - yv[i];
            le[i] = (wk1 * wk1 + wk2 * wk2).sqrt();
            unextx[i] = -wk2 / le[i];
            unexty[i] = wk1 / le[i];
        }

        // centroid
        let areacell = area(xv, yv);
        let sixa = areacell * DSIX;
        let (mut sx, mut sy) = (DZERO, DZERO);
        for i in 0..n {
            let wk1 = -(xv[i] * yn[i] - xn[i] * yv[i]);
            sx += (xv[i] + xn[i]) * wk1;
            sy += (yv[i] + yn[i]) * wk1;
        }
        self.xctr = sx / sixa;
        self.yctr = sy / sixa;
        let (xctr, yctr) = (self.xctr, self.yctr);

        // subcell areas
        let mut areasub = vec![DZERO; n];
        for i in 0..n {
            areasub[i] = area(&[xv[i], xn[i], xctr], &[yv[i], yn[i], yctr]);
        }

        // outward normal velocities across the faces, and divergence
        let term = DONE / (cell.porosity * cell.retfactor * self.dz);
        self.vne = vec![DZERO; n];
        for i in 0..n {
            self.vne[i] = -cell.faceflow[i] * term / le[i];
        }
        let mut s = DZERO;
        for i in 0..n {
            s += le[i] * self.vne[i];
        }
        let divcell = s / areacell;

        // interior edge (clockwise) unit normals and lengths
        let mut li = vec![DZERO; n];
        let mut unintx = vec![DZERO; n];
        let mut uninty = vec![DZERO; n];
        for i in 0..n {
            let wk1 = xv[i] - xctr;
            let wk2 = yv[i] - yctr;
            li[i] = (wk1 * wk1 + wk2 * wk2).sqrt();
            unintx[i] = wk2 / li[i];
            uninty[i] = -wk1 / li[i];
        }
        let mut unintxnext = vec![DZERO; n];
        let mut unintynext = vec![DZERO; n];
        for i in 0..n {
            unintxnext[i] = unintx[next(i)];
            unintynext[i] = uninty[next(i)];
        }

        // unit vectors (clockwise) between the interior edge midpoints, and
        // their lengths; with isotropic K = 1, kappa is the unit vector
        let mut xmid = vec![DZERO; n];
        let mut ymid = vec![DZERO; n];
        for i in 0..n {
            xmid[i] = 5.0e-1 * (xv[i] + xctr);
            ymid[i] = 5.0e-1 * (yv[i] + yctr);
        }
        let mut lm = vec![DZERO; n];
        let mut umx = vec![DZERO; n];
        let mut umy = vec![DZERO; n];
        for i in 0..n {
            let wk1 = xmid[next(i)] - xmid[i];
            let wk2 = ymid[next(i)] - ymid[i];
            lm[i] = (wk1 * wk1 + wk2 * wk2).sqrt();
            umx[i] = wk1 / lm[i];
            umy[i] = wk2 / lm[i];
        }
        let g = Geometry {
            le,
            li,
            lm,
            areasub,
            areacell,
            divcell,
            unintx,
            uninty,
            unextx,
            unexty,
            unintxnext,
            unintynext,
            kappax: umx.clone(),
            kappay: umy.clone(),
        };

        // the head-cycle sum is linear in vm0i[0]; find its zero
        let perturb = 1.0e-2;
        let mut m = Midpoints::default();
        let vm0i0 = 0.0;
        let hcsum0 = self.calc_thru_hcsum(vm0i0, &g, &mut m);
        let vm0ival = vm0i0 + perturb;
        let hcsum = self.calc_thru_hcsum(vm0ival, &g, &mut m);
        let jac = (hcsum - hcsum0) / perturb;
        let vm0ival = vm0i0 - hcsum0 / jac;
        self.calc_thru_hcsum(vm0ival, &g, &mut m);

        // project to the corners; vv1 is at the vertex clockwise of vv0
        self.vv0x = vec![DZERO; n];
        self.vv0y = vec![DZERO; n];
        self.vv1x = vec![DZERO; n];
        self.vv1y = vec![DZERO; n];
        for i in 0..n {
            self.vv0x[i] = 2.0 * m.vm0x[i] - self.vctrx;
            self.vv0y[i] = 2.0 * m.vm0y[i] - self.vctry;
            self.vv1x[i] = 2.0 * m.vm1x[i] - self.vctrx;
            self.vv1y[i] = 2.0 * m.vm1y[i] - self.vctry;
        }

        // top and bottom velocities
        let term = DONE / (cell.retfactor * cell.porosity * areacell);
        self.vzbot = cell.faceflow[n + 1] * term;
        self.vztop = -cell.faceflow[n + 2] * term;
    }

    /// Midpoint and centroid velocities from the first interior normal
    /// velocity `vm0ival`; returns the head-cycle sum, proportional to the
    /// curl of the head gradient (calc_thru_hcsum).
    fn calc_thru_hcsum(&mut self, vm0ival: f64, g: &Geometry, m: &mut Midpoints) -> f64 {
        let n = self.xvert.len();
        let vne = &self.vne;

        // interior normal velocities from the divergence, subcell by subcell
        let mut vm0i = vec![DZERO; n];
        vm0i[0] = vm0ival;
        for i in 1..n {
            let ip = i - 1;
            vm0i[i] =
                (g.li[ip] * vm0i[ip] - g.le[ip] * vne[ip] + g.areasub[ip] * g.divcell) / g.li[i];
        }
        let mut vm1i = vec![DZERO; n];
        for i in 0..n {
            vm1i[i] = vm0i[(i + 1) % n];
        }

        // centroid velocity from a 2x2 system
        let mut bi0x = vec![DZERO; n];
        let mut be0x = vec![DZERO; n];
        let mut bi0y = vec![DZERO; n];
        let mut be0y = vec![DZERO; n];
        let mut bi1x = vec![DZERO; n];
        let mut be1x = vec![DZERO; n];
        let mut bi1y = vec![DZERO; n];
        let mut be1y = vec![DZERO; n];
        let mut be01x = vec![DZERO; n];
        let mut be01y = vec![DZERO; n];
        let mut wt = vec![DZERO; n];
        for i in 0..n {
            let (ix, iy, ex, ey) = (g.unintx[i], g.uninty[i], g.unextx[i], g.unexty[i]);
            let uprod = ix * ex + iy * ey;
            let det = DONE - uprod * uprod;
            bi0x[i] = (ix - ex * uprod) / det;
            be0x[i] = (ex - ix * uprod) / det;
            bi0y[i] = (iy - ey * uprod) / det;
            be0y[i] = (ey - iy * uprod) / det;
            let (ix, iy) = (g.unintxnext[i], g.unintynext[i]);
            let uprod = ix * ex + iy * ey;
            let det = DONE - uprod * uprod;
            bi1x[i] = (ix - ex * uprod) / det;
            be1x[i] = (ex - ix * uprod) / det;
            bi1y[i] = (iy - ey * uprod) / det;
            be1y[i] = (ey - iy * uprod) / det;
            be01x[i] = 5.0e-1 * (be0x[i] + be1x[i]);
            be01y[i] = 5.0e-1 * (be0y[i] + be1y[i]);
            wt[i] = g.areasub[i] / g.areacell;
        }
        let (mut sxx, mut sxy, mut syx, mut syy, mut rx, mut ry) =
            (DZERO, DZERO, DZERO, DZERO, DZERO, DZERO);
        for i in 0..n {
            sxx += wt[i] * be01x[i] * g.unextx[i];
            sxy += wt[i] * be01x[i] * g.unexty[i];
            syx += wt[i] * be01y[i] * g.unextx[i];
            syy += wt[i] * be01y[i] * g.unexty[i];
        }
        for i in 0..n {
            rx += wt[i] * (bi0x[i] * vm0i[i] + bi1x[i] * vm1i[i] + be01x[i] * vne[i]);
        }
        for i in 0..n {
            ry += wt[i] * (bi0y[i] * vm0i[i] + bi1y[i] * vm1i[i] + be01y[i] * vne[i]);
        }
        let emxx = DTWO - sxx;
        let emxy = -sxy;
        let emyx = -syx;
        let emyy = DTWO - syy;
        let emdet = emxx * emyy - emxy * emyx;
        self.vctrx = (emyy * rx - emxy * ry) / emdet;
        self.vctry = (emxx * ry - emyx * rx) / emdet;

        // exterior normal velocities, uniform along each face, and the
        // midpoint velocities in (x, y)
        m.vm0x = vec![DZERO; n];
        m.vm0y = vec![DZERO; n];
        m.vm1x = vec![DZERO; n];
        m.vm1y = vec![DZERO; n];
        for i in 0..n {
            let vm0e = 5.0e-1 * (vne[i] + g.unextx[i] * self.vctrx + g.unexty[i] * self.vctry);
            m.vm0x[i] = bi0x[i] * vm0i[i] + be0x[i] * vm0e;
            m.vm0y[i] = bi0y[i] * vm0i[i] + be0y[i] * vm0e;
            m.vm1x[i] = bi1x[i] * vm1i[i] + be1x[i] * vm0e;
            m.vm1y[i] = bi1y[i] * vm1i[i] + be1y[i] * vm0e;
        }

        let mut hcsum = DZERO;
        for i in 0..n {
            hcsum += g.lm[i]
                * (g.kappax[i] * (m.vm0x[i] + m.vm1x[i]) + g.kappay[i] * (m.vm0y[i] + m.vm1y[i]));
        }
        hcsum
    }

    /// The subcell (1-based) a particle at (xi, yi), in cell coordinates,
    /// starts in, or 0 if none (load_subcell).
    pub fn find_subcell(&self, xi: f64, yi: f64) -> i32 {
        let verts = [
            &self.xvert[..],
            &self.yvert,
            &self.xvertnext,
            &self.yvertnext,
        ];
        initial_subcell(
            verts,
            [self.xctr, self.yctr],
            [self.vctrx, self.vctry],
            xi,
            yi,
        )
    }
}

/// The subcell (1-based) a particle at (xi, yi) starts in, 0 if none
/// (load_subcell). At the centroid `ctr`, where all subcells meet, it is
/// the subcell the centroid velocity `vctr` points into; if the flow is
/// stagnant there, the choice is arbitrary. `verts` holds x, y, next x,
/// and next y.
pub fn initial_subcell(verts: [&[f64]; 4], ctr: [f64; 2], vctr: [f64; 2], xi: f64, yi: f64) -> i32 {
    let (mut isc, betai) = find_subcell(verts, ctr, xi, yi);
    if isc > 0 && betai >= DONE - DSAMEBARY {
        let vmag = vctr[0].hypot(vctr[1]);
        if vmag > DZERO {
            let dist = (verts[0][0] - ctr[0]).hypot(verts[1][0] - ctr[1]);
            (isc, _) = find_subcell(
                verts,
                ctr,
                ctr[0] + dist * vctr[0] / vmag,
                ctr[1] + dist * vctr[1] / vmag,
            );
        }
    }
    isc
}

/// The triangle (1-based) closest to holding the point (xi, yi), of those
/// with corners at each vertex, the next one, and the centroid `ctr`, and
/// the point's beta in it; 0 if none (find_subcell). The closest is the
/// one with the largest min(alpha, gamma). A point within DSAMEBARY of the
/// side between two triangles, from the centroid to a vertex, goes to the
/// triangle on the left looking from the centroid toward the vertex: with
/// the vertices clockwise, the one whose gamma is zero on that side.
/// `verts` holds x, y, next x, and next y.
pub fn find_subcell(verts: [&[f64]; 4], ctr: [f64; 2], xi: f64, yi: f64) -> (i32, f64) {
    let [xvert, yvert, xvertnext, yvertnext] = verts;
    let mut isc = 0;
    let mut betai = DZERO;
    let mut dmax = -f64::MAX;
    let mut ongammax = false;
    let [x2, y2] = ctr;
    for iv0 in 0..xvert.len() {
        let (x0, y0) = (xvert[iv0], yvert[iv0]);
        let (x1, y1) = (xvertnext[iv0], yvertnext[iv0]);
        let x1rel = x1 - x0;
        let y1rel = y1 - y0;
        let x2rel = x2 - x0;
        let y2rel = y2 - y0;
        let di2 = xi * y2rel - yi * x2rel;
        let d02 = x0 * y2rel - y0 * x2rel;
        let d12 = x1rel * y2rel - y1rel * x2rel;
        let di1 = xi * y1rel - yi * x1rel;
        let d01 = x0 * y1rel - y0 * x1rel;
        let alpha = (di2 - d02) / d12;
        let beta = -(di1 - d01) / d12;
        let gamma = DONE - alpha - beta;
        // the point is in the cell, so beta needs no check
        let dmin = if gamma < alpha { gamma } else { alpha };
        let ongam = gamma <= alpha;
        if dmin > dmax + DSAMEBARY || (dmin >= dmax - DSAMEBARY && ongam && !ongammax) {
            dmax = dmin;
            ongammax = ongam;
            isc = iv0 as i32 + 1;
            betai = beta;
        }
    }
    (isc, betai)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// unit square, clockwise from (0, 1), with uniform flow in +x
    fn square(q: f64) -> TernaryCell {
        let polyvert = [[0.0, 1.0], [1.0, 1.0], [1.0, 0.0], [0.0, 0.0], [0.0, 1.0]];
        // faces: top (y = 1), right, bottom (y = 0), left; then bottom, top
        let faceflow = [0.0, -q, 0.0, q, 0.0, 0.0, 0.0];
        TernaryCell::new(&PolyCell {
            polyvert: &polyvert,
            top: 1.0,
            bot: 0.0,
            porosity: 0.5,
            retfactor: 1.0,
            faceflow: &faceflow,
        })
    }

    #[test]
    fn clockwise_polygon_has_positive_area() {
        assert_eq!(area(&[0.0, 1.0, 1.0, 0.0], &[1.0, 1.0, 0.0, 0.0]), 1.0);
    }

    #[test]
    fn uniform_flow_gives_uniform_corner_velocities() {
        let c = square(0.5);
        assert_eq!((c.xctr, c.yctr), (0.5, 0.5));
        assert!((c.vctrx - 1.0).abs() < 1.0e-12 && c.vctry.abs() < 1.0e-12);
        for i in 0..4 {
            assert!((c.vv0x[i] - 1.0).abs() < 1.0e-12 && c.vv0y[i].abs() < 1.0e-12);
            assert!((c.vv1x[i] - 1.0).abs() < 1.0e-12 && c.vv1y[i].abs() < 1.0e-12);
        }
    }

    #[test]
    fn subcells_are_found_around_the_centroid() {
        let c = square(0.5);
        // subcell 1 lies along the top face, 2 the right, 3 the bottom
        assert_eq!(c.find_subcell(0.5, 0.9), 1);
        assert_eq!(c.find_subcell(0.9, 0.5), 2);
        assert_eq!(c.find_subcell(0.5, 0.1), 3);
        assert_eq!(c.find_subcell(0.1, 0.5), 4);
    }

    #[test]
    fn points_on_internal_faces_and_the_centroid_pick_one_subcell() {
        let c = square(0.5);
        // on the side from the centroid to vertex 2 (1, 1), between
        // subcells 1 and 2: the one on the left looking toward the vertex
        assert_eq!(c.find_subcell(0.75, 0.75), 1);
        assert_eq!(c.find_subcell(0.25, 0.25), 3);
        // at the centroid, the subcell the flow (+x) points into
        assert_eq!(c.find_subcell(0.5, 0.5), 2);
    }
}
