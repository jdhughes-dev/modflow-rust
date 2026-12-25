//! Multi-aquifer well (gwf-maw.f90).

pub mod ffi;

use crate::utilities::constants::DSAME;
use crate::utilities::constants::{
    DEIGHT, DEM4, DEM6, DEP20, DHALF, DNODATA, DONE, DP9, DPI, DPIO180, DQUARTER, DTWO, DTWOPI,
    DZERO,
};
use crate::utilities::h_geo_util::{pseudo_skin, slant_skin};
use crate::utilities::math_util::is_close;
use crate::utilities::smoothing_functions::{
    s_q_saturation, s_q_saturation_derivative, s_quadratic_saturation,
    s_quadratic_saturation_derivative, s_quadratic0sp, s_quadratic0sp_derivative,
};
use std::hint::black_box;

/// Conductance equations of a well (CONDEQN).
pub const CONDEQN_SPECIFIED: i32 = 0;
pub const CONDEQN_THIEM: i32 = 1;
pub const CONDEQN_SKIN: i32 = 2;
pub const CONDEQN_CUMULATIVE: i32 = 3;
pub const CONDEQN_MEAN: i32 = 4;

/// Error flags of a saturated conductance.
pub const SATCOND_TCONTRAST: i32 = 1;
pub const SATCOND_NEGATIVE: i32 = 2;
/// a negative conductance from a slant skin larger than the other losses
pub const SATCOND_NEGATIVE_SLANT: i32 = 4;

/// The GWF cells the wells connect to. Arrays are indexed by reduced node.
pub struct MawGwf<'a> {
    pub ndim: i32,
    pub ik22: i32,
    pub xnew: &'a [f64],
    pub ibound: &'a [i32],
    pub icelltype: &'a [i32],
    pub k11: &'a [f64],
    pub k22: &'a [f64],
    pub k33: &'a [f64],
    pub sat: &'a [f64],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub area: &'a [f64],
}

/// The wells (indexed by well) and their connections (indexed by
/// connection position). Node numbers and matrix positions are 1-based.
pub struct Maw<'a> {
    pub nmawwells: usize,
    pub nbound: usize,
    pub ncolbnd: usize,
    pub inewton: i32,
    pub ieffradopt: i32,
    pub inonvert: i32,
    pub correct_flow: bool,
    pub ivsc: i32,
    pub idense: i32,
    pub iflowingwells: i32,
    pub imawiss: i32,
    pub imover: i32,
    /// 1 for the partial penetration correction of THIEM connections
    pub ipartpen: i32,
    /// slant skin of non-vertical connections (PARTIAL_PENETRATION with
    /// NON_VERTICAL_WELLS)
    pub islantskin: i32,
    pub satomega: f64,
    pub theta: f64,
    pub kappa: f64,
    pub delt: f64,
    pub ishutoffcnt: &'a mut i32,
    // wells
    pub ngwfnodes: &'a [i32],
    pub iaconn: &'a [i32],
    pub ieqn: &'a [i32],
    pub iboundpak: &'a [i32],
    pub idxlocnode: &'a [i32],
    pub radius: &'a [f64],
    pub area: &'a [f64],
    pub bot: &'a [f64],
    pub rate: &'a [f64],
    pub well_head: &'a [f64],
    pub shutofflevel: &'a [f64],
    pub shutoffmin: &'a [f64],
    pub shutoffmax: &'a [f64],
    pub reduction_length: &'a [f64],
    pub pumpelev: &'a [f64],
    pub fwcond: &'a [f64],
    pub fwelev: &'a [f64],
    pub fwrlen: &'a [f64],
    pub xoldsto: &'a [f64],
    pub viscratios: &'a [f64],
    pub nurweight: &'a [f64],
    pub xnewpak: &'a mut [f64],
    pub xsto: &'a mut [f64],
    pub shutoffweight: &'a mut [f64],
    pub shutoffdq: &'a mut [f64],
    pub shutoffqold: &'a mut [f64],
    pub ishutoff: &'a mut [i32],
    pub ifwdischarge: &'a mut [i32],
    pub ratesim: &'a mut [f64],
    pub qsim0: &'a mut [f64],
    pub fwcondsim: &'a mut [f64],
    pub qout: &'a mut [f64],
    pub qsto: &'a mut [f64],
    pub qfw: &'a mut [f64],
    pub qconst: &'a mut [f64],
    // connections
    pub gwfnodes: &'a [i32],
    pub topscrn: &'a [f64],
    pub botscrn: &'a [f64],
    pub hk: &'a [f64],
    pub sradius: &'a [f64],
    pub angle: &'a [f64],
    pub connlen: &'a [f64],
    pub iboundconn: &'a [i32],
    pub idxdglo: &'a [i32],
    pub idxoffdglo: &'a [i32],
    pub idxsymdglo: &'a [i32],
    pub idxsymoffdglo: &'a [i32],
    pub denseterms: &'a [f64],
    pub simvals: &'a [f64],
    pub satcond: &'a mut [f64],
    pub simcond: &'a mut [f64],
    pub qleak: &'a mut [f64],
    pub bound: &'a mut [f64],
    pub hcof: &'a mut [f64],
    pub rhs: &'a mut [f64],
    pub gwf: MawGwf<'a>,
}

/// Matrix additions (and settings) in the order the Fortran makes them.
pub struct MatrixOps<'a> {
    pub ipos: &'a mut [i32],
    pub value: &'a mut [f64],
    pub set: &'a mut [i32],
    pub n: usize,
}

impl MatrixOps<'_> {
    fn push(&mut self, ipos: i32, value: f64, set: i32) {
        self.ipos[self.n] = ipos;
        self.value[self.n] = value;
        self.set[self.n] = set;
        self.n += 1;
    }

    fn add(&mut self, ipos: i32, value: f64) {
        self.push(ipos, value, 0);
    }

    fn set(&mut self, ipos: i32, value: f64) {
        self.push(ipos, value, 1);
    }
}

/// Matrix terms of one well connection (maw_calculate_conn_terms).
pub struct ConnTerms {
    pub icflow: bool,
    pub cmaw: f64,
    pub cterm: f64,
    pub term: f64,
    pub flow: f64,
    pub term2: f64,
}

/// The cosine of the tilt angle at or below which a connection is treated
/// as (near) horizontal, about 89.99994 degrees from vertical.
const COSHORIZONTAL: f64 = DEM6;

/// In-cell screen length of a connection tilted `omega` radians from
/// vertical (maw_screen_length).
pub fn screen_length(dz: f64, radius: f64, omega: f64) -> f64 {
    (dz - DTWO * radius * omega.sin()) / omega.cos()
}

/// In-cell screen length of a connection (maw_connection_length): the
/// specified connection length `connlen` if it is positive; otherwise the
/// length from the vertical screen extent `dz` and the tilt angle `angle`
/// (degrees from vertical), or zero for a (near) horizontal connection.
pub fn connection_length(dz: f64, radius: f64, angle: f64, connlen: f64) -> f64 {
    let omega = angle * DPIO180;
    if connlen > DZERO {
        connlen
    } else if omega.cos() > COSHORIZONTAL {
        screen_length(dz, radius, omega)
    } else {
        DZERO
    }
}

/// Partial penetration loss of a screen from `botw` to `topw` in a confined
/// cell from `bot` to `top` (maw_partial_penetration_term): the pseudo-skin
/// of Yildiz and Cinar (1997) divided by 2 pi Kh b (`t2pi`), with the
/// geometric mean horizontal conductivity `kh` and the vertical
/// conductivity `kz`; zero when the screen fills the cell.
#[allow(clippy::too_many_arguments)]
pub fn partial_penetration_term(
    top: f64,
    bot: f64,
    topw: f64,
    botw: f64,
    radius: f64,
    kh: f64,
    kz: f64,
    t2pi: f64,
) -> f64 {
    if topw < top || botw > bot {
        let thick = top - bot;
        let hwd = (thick / radius) * (kh / kz).sqrt();
        let hbd = [(botw - bot) / thick];
        let hpd = [(topw - botw) / thick];
        let (sp, _) = pseudo_skin(hwd, &hbd, &hpd, &[DZERO]);
        sp / t2pi
    } else {
        DZERO
    }
}

/// Length of a slanted connection along the well, dz / cos(theta)
/// (maw_slant_length): the specified connection length `connlen` when
/// positive, otherwise from the tilt angle `angle` (degrees); zero for a
/// vertical connection.
pub fn slant_length(dz: f64, angle: f64, connlen: f64) -> f64 {
    if connlen > DZERO {
        connlen
    } else if angle > DZERO {
        dz / (angle * DPIO180).cos()
    } else {
        DZERO
    }
}

/// Thickness and length of the run of slanted connections that includes
/// connection `icon` (0-based) (maw_slant_run): consecutive slanted
/// connections (`lslant` positive) whose screens from `botw` to `topw`
/// meet, listed downward or upward.
pub fn slant_run(icon: usize, topw: &[f64], botw: &[f64], lslant: &[f64]) -> (f64, f64) {
    let meet = |a: usize, b: usize| {
        is_close(botw[a], topw[b], DSAME, DZERO) || is_close(topw[a], botw[b], DSAME, DZERO)
    };
    let mut kfirst = icon;
    while kfirst > 0 {
        if lslant[kfirst - 1] <= DZERO || !meet(kfirst - 1, kfirst) {
            break;
        }
        kfirst -= 1;
    }
    let mut klast = icon;
    while klast + 1 < lslant.len() {
        if lslant[klast + 1] <= DZERO || !meet(klast, klast + 1) {
            break;
        }
        klast += 1;
    }
    let mut hrun = DZERO;
    let mut lrun = DZERO;
    for k in kfirst..=klast {
        hrun += topw[k] - botw[k];
        lrun += lslant[k];
    }
    (hrun, lrun)
}

/// Slant skin loss of a connection in a run of slanted connections of
/// thickness `hrun` and length `lrun` (maw_slant_skin_term): the
/// pseudo-skin of Besson (1990) divided by 2 pi Kh b (`t2pi`).
pub fn slant_skin_term(hrun: f64, lrun: f64, radius: f64, kh: f64, kz: f64, t2pi: f64) -> f64 {
    slant_skin(hrun, lrun, radius, kh, kz) / t2pi
}

/// Effective radius of a cell for the Thiem equation
/// (maw_effective_radius): Peaceman's anisotropic form for a square cell of
/// the same area, or sqrt(area / (8 pi)).
pub fn effective_radius(k11: f64, k22: f64, thick: f64, area: f64, peaceman: bool) -> f64 {
    if peaceman {
        let txx = k11 * thick;
        let tyy = k22 * thick;
        let dx = area.sqrt();
        let dy = dx;
        let yx4 = (tyy / txx).powf(DQUARTER);
        let xy4 = (txx / tyy).powf(DQUARTER);
        let a = yx4 * dx;
        let b = xy4 * dy;
        // the exponent is hidden so the compiler keeps the libm pow the
        // Fortran calls instead of substituting sqrt
        0.28 * (a * a + b * b).powf(black_box(DHALF)) / (yx4 + xy4)
    } else {
        (area / (DEIGHT * DPI)).sqrt()
    }
}

/// Thiem loss coefficient, ln(re / rw) / (2 pi T) (maw_thiem_term).
pub fn thiem_term(eradius: f64, radius: f64, t2pi: f64) -> f64 {
    (eradius / radius).ln() / t2pi
}

/// Ratio of the aquifer transmissivity to the skin transmissivity
/// (maw_transmissivity_contrast).
pub fn transmissivity_contrast(sqrtk11k22: f64, thick: f64, hks: f64, thickw: f64) -> f64 {
    (sqrtk11k22 * thick) / (hks * thickw)
}

/// Skin loss coefficient, (Tcontrast - 1) ln(rs / rw) / (2 pi T)
/// (maw_skin_term).
pub fn skin_term(tcontrast: f64, sradius: f64, radius: f64, t2pi: f64) -> f64 {
    let skin = (tcontrast - DONE) * (sradius / radius).ln();
    skin / t2pi
}

/// Conductance of the filter pack for the MEAN equation
/// (maw_mean_conductance).
pub fn mean_conductance(hks: f64, radius: f64, sradius: f64, thickw: f64) -> f64 {
    let ravg = DHALF * (radius + sradius);
    let slen = sradius - radius;
    let pavg = DTWOPI * ravg;
    hks * pavg * thickw / slen
}

/// Damping weight of a well head (maw_damp_weight): cut when the change
/// reverses and is not shrinking, otherwise grown back toward one.
pub fn damp_weight(
    dxprop: f64,
    dxold: f64,
    weight: f64,
    damptheta: f64,
    damptol: f64,
    weightmin: f64,
    recover: f64,
) -> f64 {
    if dxprop * dxold < DZERO && dxprop.abs() > damptol * dxold.abs() {
        (damptheta * weight).max(weightmin)
    } else {
        (weight + recover).min(DONE)
    }
}

/// Newton under-relaxation of the well heads (maw_nur). `x`, `xtemp`, and
/// `dx` hold the well heads; returns whether a head was changed.
#[allow(clippy::too_many_arguments)]
pub fn nur(
    iboundpak: &[i32],
    bot: &[f64],
    nurdxold: &mut [f64],
    nurweight: &mut [f64],
    x: &mut [f64],
    xtemp: &[f64],
    dx: &mut [f64],
    dxmax: &mut f64,
    locmax: &mut i32,
) -> bool {
    // weight cut when the head oscillates, smallest ratio of the head
    // changes that is damped, smallest weight, and growth per iteration
    let damptheta = 0.7;
    let damptol = DHALF;
    let weightmin = 1.0e-2;
    let recover = 0.2;
    let mut changed = false;
    for n in 0..iboundpak.len() {
        if iboundpak[n] < 1 {
            continue;
        }
        let botw = bot[n];
        let dxprop = x[n] - xtemp[n];
        let weight = damp_weight(
            dxprop,
            nurdxold[n],
            nurweight[n],
            damptheta,
            damptol,
            weightmin,
            recover,
        );
        nurweight[n] = weight;
        if weight < DONE {
            changed = true;
            let xx = xtemp[n] + weight * dxprop;
            let dxx = x[n] - xx;
            if dxx.abs() > dxmax.abs() {
                *locmax = n as i32 + 1;
                *dxmax = dxx;
            }
            x[n] = xx;
            dx[n] = weight * dxprop;
        }
        // bottom limit
        if x[n] < botw {
            changed = true;
            let xx = xtemp[n] * (DONE - DP9) + botw * DP9;
            let dxx = x[n] - xx;
            if dxx.abs() > dxmax.abs() {
                *locmax = n as i32 + 1;
                *dxmax = dxx;
            }
            x[n] = xx;
            dx[n] = DZERO;
        }
        nurdxold[n] = x[n] - xtemp[n];
    }
    changed
}

impl Maw<'_> {
    /// Connection position (0-based) of connection `j` of well `n`.
    pub fn jpos(&self, n: usize, j: usize) -> usize {
        self.iaconn[n] as usize - 1 + j
    }

    /// GWF cell (0-based) of connection `j` of well `n`.
    pub fn gwfnode(&self, n: usize, j: usize) -> usize {
        self.gwfnodes[self.jpos(n, j)] as usize - 1
    }

    fn nconn(&self, n: usize) -> usize {
        self.ngwfnodes[n] as usize
    }

    /// Viscosity ratio `k` (0 or 1) of well `n`, one without VSC.
    fn viscratio(&self, k: usize, n: usize) -> f64 {
        if self.viscratios.is_empty() {
            DONE
        } else {
            self.viscratios[2 * n + k]
        }
    }

    /// Horizontal and vertical conductivity of the connection to cell
    /// `node` (maw_connection_conductivity).
    fn connection_conductivity(&self, node: usize) -> (f64, f64, f64) {
        let g = &self.gwf;
        let k22 = if g.ik22 == 0 {
            g.k11[node]
        } else {
            g.k22[node]
        };
        let kz = g.k33.get(node).copied().unwrap_or(DZERO);
        (g.k11[node], k22, kz)
    }

    /// Saturated conductance of connection `j` of well `i` to cell `node`
    /// (maw_calculate_satcond). Returns the conductance before the length
    /// correction, the transmissivity contrast, and the error flags.
    pub fn calculate_satcond(&mut self, i: usize, j: usize, node: usize) -> (f64, f64, i32) {
        let g = &self.gwf;
        let mut ierr = 0;
        let mut lc1 = DZERO;
        let mut lc2 = DZERO;
        let mut tcontrast = DZERO;
        let jpos = self.jpos(i, j);
        let (k11, k22, kz) = self.connection_conductivity(node);
        let sqrtk11k22 = (k11 * k22).sqrt();
        let gwftop = g.top[node];
        let gwfbot = g.bot[node];
        let mut tthka = gwftop - gwfbot;
        let gwfsat = g.sat[node];
        let topw = self.topscrn[jpos];
        let botw = self.botscrn[jpos];
        let mut tthkw = topw - botw;
        // scale screen thickness by the saturation (NPF THICKSTRT)
        if gwftop == topw && gwfbot == botw && g.icelltype[node] == 0 {
            tthkw *= gwfsat;
            tthka *= gwfsat;
        }
        let t2pi = DTWOPI * tthka * sqrtk11k22;
        let eradius = effective_radius(
            k11,
            k22,
            tthka,
            g.area[node],
            g.ndim == 3 && self.ieffradopt != 0,
        );
        let ieqn = self.ieqn[i];
        if ieqn == CONDEQN_THIEM || ieqn == CONDEQN_CUMULATIVE {
            lc1 = thiem_term(eradius, self.radius[i], t2pi);
        }
        let thiem_or_cumulative = ieqn == CONDEQN_THIEM || ieqn == CONDEQN_CUMULATIVE;
        // partial penetration loss of a partly screened THIEM or
        // CUMULATIVE connection
        let mut lc3 = DZERO;
        if self.ipartpen != 0 && thiem_or_cumulative {
            lc3 = partial_penetration_term(
                gwftop,
                gwfbot,
                topw,
                botw,
                self.radius[i],
                sqrtk11k22,
                kz,
                t2pi,
            );
        }
        // slant skin of a non-vertical THIEM or CUMULATIVE connection, from
        // its run of slanted connections, which replaces the scaling by the
        // in-cell screen length
        let dzw = topw - botw;
        let mut lw = dzw;
        if self.inonvert != 0 && dzw > DZERO {
            lw = connection_length(dzw, self.radius[i], self.angle[jpos], self.connlen[jpos]);
        }
        let slant = self.islantskin != 0
            && dzw > DZERO
            && (self.angle[jpos] > DZERO || self.connlen[jpos] > DZERO)
            && thiem_or_cumulative;
        let mut lc4 = DZERO;
        if slant {
            let nc = self.ngwfnodes[i] as usize;
            let mut topws = vec![DZERO; nc];
            let mut botws = vec![DZERO; nc];
            let mut lslant = vec![DZERO; nc];
            for jj in 0..nc {
                let jjpos = self.jpos(i, jj);
                topws[jj] = self.topscrn[jjpos];
                botws[jj] = self.botscrn[jjpos];
                lslant[jj] = slant_length(
                    topws[jj] - botws[jj],
                    self.angle[jjpos],
                    self.connlen[jjpos],
                );
            }
            let (hrun, lrun) = slant_run(j, &topws, &botws, &lslant);
            lc4 = slant_skin_term(hrun, lrun, self.radius[i], sqrtk11k22, kz, t2pi);
        }
        if ieqn == CONDEQN_SKIN || ieqn == CONDEQN_CUMULATIVE {
            let hks = self.hk[jpos];
            if tthkw * hks > DZERO
                && self.ipartpen != 0
                && ieqn == CONDEQN_CUMULATIVE
                && (topw < gwftop || botw > gwfbot)
            {
                // skin over the screen of a partly screened connection,
                // (K / Ks - 1) ln(rs / rw) / (2 pi K bw)
                tcontrast = transmissivity_contrast(sqrtk11k22, tthkw, hks, tthkw);
                lc2 = skin_term(
                    tcontrast,
                    self.sradius[jpos],
                    self.radius[i],
                    DTWOPI * tthkw * sqrtk11k22,
                );
            } else if tthkw * hks > DZERO {
                tcontrast = transmissivity_contrast(sqrtk11k22, tthka, hks, tthkw);
                // the cumulative equation allows this (MNW2 compatibility)
                if tcontrast <= 1.0 && ieqn == CONDEQN_SKIN {
                    ierr |= SATCOND_TCONTRAST;
                } else {
                    lc2 = skin_term(tcontrast, self.sradius[jpos], self.radius[i], t2pi);
                }
            }
            // the skin acts over the in-cell screen length of a slanted
            // connection
            if slant {
                lc2 = lc2 * dzw / lw;
            }
        }
        let c = if ieqn == CONDEQN_MEAN {
            mean_conductance(self.hk[jpos], self.radius[i], self.sradius[jpos], tthkw)
        } else if lc1 + lc2 + lc3 + lc4 != DZERO {
            DONE / (lc1 + lc2 + lc3 + lc4)
        } else {
            -DNODATA
        };
        if c < DZERO && ierr & SATCOND_TCONTRAST == 0 && lc4 < DZERO {
            ierr |= SATCOND_NEGATIVE_SLANT;
        } else if c < DZERO && ierr & SATCOND_TCONTRAST == 0 {
            ierr |= SATCOND_NEGATIVE;
        }
        // scale the conductance of a slanted connection without the slant
        // skin by the ratio of the in-cell screen length to the vertical
        // screen extent (one for a vertical connection)
        let mut csat = c;
        if !slant && dzw > DZERO {
            csat *= lw / dzw;
        }
        self.satcond[jpos] = csat;
        (c, tcontrast, ierr)
    }

    /// Saturation of connection `j` of well `n` to cell `node`
    /// (maw_calculate_saturation), at `hwell` if given.
    pub fn calculate_saturation(&self, n: usize, j: usize, node: usize, hwell: Option<f64>) -> f64 {
        if self.gwf.icelltype[node] == 0 {
            return DONE;
        }
        let mut hwell = hwell.unwrap_or(self.xnewpak[n]);
        let jpos = self.jpos(n, j);
        let topw = self.topscrn[jpos];
        let botw = self.botscrn[jpos];
        let mut h_temp;
        if self.inewton != 1 {
            h_temp = self.gwf.xnew[node];
            if h_temp < botw {
                h_temp = botw;
            }
            if hwell < botw {
                hwell = botw;
            }
            h_temp = DHALF * (h_temp + hwell);
        } else {
            h_temp = self.gwf.xnew[node];
            if hwell > h_temp {
                h_temp = hwell;
            }
            if h_temp < botw {
                h_temp = botw;
            }
        }
        s_quadratic_saturation(topw, botw, h_temp, Some(self.satomega))
    }

    /// Matrix terms of connection `j` of well `n`; `flow` picks the
    /// viscosity ratio, and `newton` asks for the Newton terms
    /// (maw_calculate_conn_terms).
    pub fn conn_terms(&self, n: usize, j: usize, flow: f64, newton: bool) -> ConnTerms {
        let mut cterm = DZERO;
        let mut vscratio = DONE;
        let mut icflow = false;
        let jpos = self.jpos(n, j);
        let igwfnode = self.gwfnode(n, j);
        let hgwf = self.gwf.xnew[igwfnode];
        let hmaw = self.xnewpak[n];
        let tmaw = self.topscrn[jpos];
        let bmaw = self.botscrn[jpos];
        if self.ivsc == 1 {
            // flow out of the well is negative
            vscratio = if flow < 0.0 {
                self.viscratio(0, n)
            } else {
                self.viscratio(1, n)
            };
        }
        let sat = self.calculate_saturation(n, j, igwfnode, None);
        let cmaw = self.satcond[jpos] * vscratio * sat;
        let mut term;
        let mut term2 = DZERO;
        let mut drterm = DZERO;
        if newton {
            term = DZERO;
            let mut hups = hmaw;
            if hgwf > hups {
                hups = hgwf;
            }
            // the saturation of a confined cell does not change with head
            if self.gwf.icelltype[igwfnode] != 0 {
                drterm = s_quadratic_saturation_derivative(tmaw, bmaw, hups, Some(self.satomega));
            }
        } else {
            term = cmaw;
        }
        if self.correct_flow {
            let en = bmaw.max(self.gwf.bot[igwfnode]);
            let mut correct = false;
            if hmaw < en {
                correct = true;
            }
            if hgwf < en && self.gwf.icelltype[igwfnode] != 0 {
                correct = true;
            }
            if correct {
                icflow = true;
                let hdowns = hmaw.min(hgwf);
                let hbar = s_quadratic0sp(hdowns, en, Some(self.satomega));
                if hgwf > hmaw {
                    cterm = cmaw * (hmaw - hbar);
                } else {
                    cterm = cmaw * (hbar - hgwf);
                }
            }
            if newton {
                if hmaw > hgwf {
                    // maw is upstream
                    let hbar = s_quadratic0sp(hgwf, en, Some(self.satomega));
                    term = drterm * self.satcond[jpos] * vscratio * (hbar - hmaw);
                    let dhbarterm = s_quadratic0sp_derivative(hgwf, en, Some(self.satomega));
                    term2 = cmaw * (dhbarterm - DONE);
                } else {
                    // gwf is upstream
                    let hbar = s_quadratic0sp(hmaw, en, Some(self.satomega));
                    term = -drterm * self.satcond[jpos] * vscratio * (hgwf - hbar);
                    let dhbarterm = s_quadratic0sp_derivative(hmaw, en, Some(self.satomega));
                    term2 = cmaw * (DONE - dhbarterm);
                }
            }
        } else if newton {
            term = drterm * self.satcond[jpos] * vscratio * (hgwf - hmaw);
        }
        let mut flow = DZERO;
        if !newton {
            flow = term * (hgwf - hmaw) + cterm;
        }
        if self.idense != 0 && !newton {
            self.density_exchange(jpos, hmaw, hgwf, cmaw, bmaw, &mut flow, &mut cterm);
        }
        ConnTerms {
            icflow,
            cmaw,
            cterm,
            term,
            flow,
            term2,
        }
    }

    /// Density terms of a connection (maw_calculate_density_exchange).
    #[allow(clippy::too_many_arguments)]
    fn density_exchange(
        &self,
        iconn: usize,
        hmaw: f64,
        hgwf: f64,
        cond: f64,
        bmaw: f64,
        flow: &mut f64,
        rhsterm: &mut f64,
    ) {
        let rdensemaw = self.denseterms[3 * iconn];
        let rdensegwf = self.denseterms[3 * iconn + 1];
        if rdensegwf == DZERO {
            return;
        }
        if hmaw > bmaw && hgwf > bmaw {
            let rdenseavg = DHALF * (rdensemaw + rdensegwf);
            let t = cond * (rdenseavg - DONE) * (hgwf - hmaw);
            *rhsterm += t;
            *flow += t;
            let havg = DHALF * (hgwf + hmaw);
            let elevavg = self.denseterms[3 * iconn + 2];
            let t = cond * (havg - elevavg) * (rdensegwf - rdensemaw);
            *rhsterm += t;
            *flow += t;
        } else if hmaw > bmaw {
            let t = (rdensemaw - DONE) * *rhsterm;
            *rhsterm += t;
        } else if hgwf > bmaw {
            let t = (rdensegwf - DONE) * *rhsterm;
            *rhsterm += t;
        }
    }

    /// Damp a shut-off rate toward its last value (maw_calculate_wellq).
    fn shutoff_damp(&mut self, n: usize, mut q: f64) -> f64 {
        if *self.ishutoffcnt == 1 {
            self.shutoffweight[n] = DONE;
            self.shutoffdq[n] = DZERO;
            self.shutoffqold[n] = q;
        }
        let dq = q - self.shutoffqold[n];
        let mut weight = if self.shutoffdq[n] * dq < DZERO {
            // oscillating
            self.theta * self.shutoffweight[n]
        } else {
            self.shutoffweight[n] + self.kappa
        };
        if weight > DONE {
            weight = DONE;
        }
        q = self.shutoffqold[n] + weight * dq;
        self.shutoffqold[n] = q;
        self.shutoffdq[n] = dq;
        self.shutoffweight[n] = weight;
        q
    }

    /// Pumping rate of well `n` at head `hmaw` under its constraints
    /// (maw_calculate_wellq).
    pub fn calculate_wellq(&mut self, n: usize, hmaw: f64) -> f64 {
        let mut q;
        let rate = self.rate[n];
        if rate < DZERO {
            // extraction
            if self.shutofflevel[n] != DEP20 {
                q = self.calculate_qpot(n);
                if q < DZERO {
                    q = DZERO;
                }
                if q > -rate {
                    q = -rate;
                }
                q = self.shutoff_damp(n, q);
                if self.shutoffmin[n] > DZERO {
                    if hmaw < self.shutofflevel[n] {
                        if self.ishutoff[n] != 0 {
                            q = DZERO;
                        } else if q < self.shutoffmin[n] {
                            if *self.ishutoffcnt > 2 {
                                self.ishutoff[n] = 1;
                            }
                            q = DZERO;
                        }
                    } else {
                        if q > self.shutoffmax[n] && *self.ishutoffcnt <= 2 {
                            self.ishutoff[n] = 0;
                        }
                        if self.ishutoff[n] != 0 {
                            q = DZERO;
                        }
                    }
                }
                if q != DZERO {
                    q = -q;
                }
            } else {
                let mut scale = DONE;
                if self.reduction_length[n] != DEP20 {
                    let bt = self.pumpelev[n];
                    let tp = bt + self.reduction_length[n];
                    scale = s_q_saturation(tp, bt, hmaw, None, None);
                }
                q = scale * rate;
            }
        } else {
            // injection
            if self.shutofflevel[n] != DEP20 {
                q = self.calculate_qpot(n);
                q = -q;
                if q < DZERO {
                    q = DZERO;
                }
                if q > rate {
                    q = rate;
                }
                q = self.shutoff_damp(n, q);
            } else {
                let mut scale = DONE;
                if self.reduction_length[n] != DEP20 {
                    let bt = self.pumpelev[n];
                    let tp = bt + self.reduction_length[n];
                    scale = DONE - s_q_saturation(tp, bt, hmaw, None, None);
                }
                q = scale * rate;
            }
        }
        q
    }

    /// Groundwater inflow to well `n` at its shut-off level
    /// (maw_calculate_qpot).
    pub fn calculate_qpot(&mut self, n: usize) -> f64 {
        let mut qnet = DZERO;
        let mut vscratio = DONE;
        let h_temp = self.shutofflevel[n];
        if self.ivsc == 1 {
            vscratio = if qnet < 0.0 {
                self.viscratio(0, n)
            } else {
                self.viscratio(1, n)
            };
        }
        // flowing well discharge
        if self.iflowingwells > 0 && self.fwcond[n] > DZERO {
            let bt = self.fwelev[n];
            let tp = bt + self.fwrlen[n];
            let scale = s_q_saturation(tp, bt, h_temp, None, None);
            let cfw = scale * self.fwcond[n] * self.viscratio(1, n);
            self.ifwdischarge[n] = 0;
            if cfw > DZERO {
                self.ifwdischarge[n] = 1;
                self.xsto[n] = bt;
            }
            qnet += cfw * (bt - h_temp);
        }
        // storage
        if self.imawiss != 1 {
            let hdterm = if self.ifwdischarge[n] != 1 {
                self.xoldsto[n] - h_temp
            } else {
                self.xoldsto[n] - self.fwelev[n]
            };
            qnet -= self.area[n] * hdterm / self.delt;
        }
        // inflow from the aquifer
        for j in 0..self.nconn(n) {
            let jpos = self.jpos(n, j);
            if self.iboundconn[jpos] == 0 {
                continue;
            }
            let igwfnode = self.gwfnode(n, j);
            let sat = self.calculate_saturation(n, j, igwfnode, None);
            let cmaw = self.satcond[jpos] * vscratio * sat;
            let mut hgwf = self.gwf.xnew[igwfnode];
            let bmaw = self.botscrn[jpos];
            let mut hv = h_temp;
            if hv < bmaw {
                hv = bmaw;
            }
            if hgwf < bmaw {
                hgwf = bmaw;
            }
            qnet += cmaw * (hgwf - hv);
        }
        qnet
    }

    /// Package hcof and rhs of each connection (maw_cfupdate).
    pub fn cfupdate(&mut self) {
        if self.nbound == 0 {
            return;
        }
        *self.ishutoffcnt += 1;
        let mut flow = DZERO;
        let mut ibnd = 0;
        for n in 0..self.nmawwells {
            let hmaw = self.xnewpak[n];
            for j in 0..self.nconn(n) {
                let jpos = self.jpos(n, j);
                self.hcof[ibnd] = DZERO;
                self.rhs[ibnd] = DZERO;
                let (cmaw, term, cterm) = if self.iboundpak[n] == 0 || self.iboundconn[jpos] == 0 {
                    (DZERO, DZERO, DZERO)
                } else {
                    let t = self.conn_terms(n, j, flow, false);
                    flow = t.flow;
                    (t.cmaw, t.term, t.cterm)
                };
                self.simcond[jpos] = cmaw;
                self.bound[ibnd * self.ncolbnd + 1] = cmaw;
                self.hcof[ibnd] = -term;
                self.rhs[ibnd] = -term * hmaw + cterm;
                ibnd += 1;
            }
        }
    }

    /// Well terms of the matrix and the model `rhs` (maw_fc). `qfrommvr` is
    /// the mover inflow of each well; `ratefw` gets the flowing-well rate
    /// for the mover.
    pub fn fc(
        &mut self,
        rhs: &mut [f64],
        qfrommvr: &[f64],
        ratefw: &mut [f64],
        ops: &mut MatrixOps,
    ) {
        let mut flow = DZERO;
        let mut idx = 0;
        for n in 0..self.nmawwells {
            let iloc = self.idxlocnode[n] as usize - 1;
            // rate of the last outer iteration, for maw_cc
            self.qsim0[n] = self.ratesim[n];
            if self.iboundpak[n] < 0 {
                self.xnewpak[n] = self.well_head[n];
            }
            let hmaw = self.xnewpak[n];
            ratefw[n] = DZERO;
            if self.iboundpak[n] == 0 {
                self.ratesim[n] = DZERO;
            } else {
                let rate = self.calculate_wellq(n, hmaw);
                self.ratesim[n] = rate;
                rhs[iloc] -= rate;
                let iposd = self.idxdglo[idx];
                // flowing well
                self.xsto[n] = hmaw;
                if self.iflowingwells > 0 && self.fwcond[n] > DZERO {
                    let bt = self.fwelev[n];
                    let tp = bt + self.fwrlen[n];
                    let scale = s_q_saturation(tp, bt, hmaw, None, None);
                    let cfw = scale * self.fwcond[n];
                    self.ifwdischarge[n] = 0;
                    if cfw > DZERO {
                        self.ifwdischarge[n] = 1;
                        self.xsto[n] = bt;
                    }
                    self.fwcondsim[n] = cfw;
                    ops.add(iposd, -cfw);
                    rhs[iloc] -= cfw * bt;
                    ratefw[n] = cfw * (bt - hmaw);
                }
                // storage; the storage level does not drop below the well
                // bottom
                if self.imawiss != 1 {
                    if self.ifwdischarge[n] != 1 {
                        let tled = self.area[n] / self.delt;
                        let sd = s_quadratic0sp_derivative(hmaw, self.bot[n], Some(self.satomega));
                        let ss = s_quadratic0sp(hmaw, self.bot[n], Some(self.satomega));
                        let ssold =
                            s_quadratic0sp(self.xoldsto[n], self.bot[n], Some(self.satomega));
                        ops.add(iposd, -tled * sd);
                        rhs[iloc] -= tled * (sd * hmaw - ss + ssold);
                    } else {
                        let cterm = self.xoldsto[n] - self.fwelev[n];
                        rhs[iloc] -= self.area[n] * cterm / self.delt;
                    }
                }
                if self.imover == 1 {
                    rhs[iloc] -= qfrommvr[n];
                }
            }
            for j in 0..self.nconn(n) {
                let jpos = self.jpos(n, j);
                if self.iboundpak[n] != 0 && self.iboundconn[jpos] != 0 {
                    let t = self.conn_terms(n, j, flow, false);
                    flow = t.flow;
                    self.simcond[jpos] = t.cmaw;
                    ops.add(self.idxdglo[idx], -t.term);
                    ops.set(self.idxoffdglo[idx], t.term);
                    rhs[iloc] -= t.cterm;
                    let isymnode = self.gwfnode(n, j);
                    ops.add(self.idxsymdglo[idx], -t.term);
                    ops.set(self.idxsymoffdglo[idx], t.term);
                    rhs[isymnode] += t.cterm;
                }
                idx += 1;
            }
        }
    }

    /// Newton terms of the wells (maw_fn).
    pub fn newton(&mut self, rhs: &mut [f64], ops: &mut MatrixOps) {
        let mut flow = DZERO;
        let mut idx = 0;
        for n in 0..self.nmawwells {
            let iloc = self.idxlocnode[n] as usize - 1;
            let hmaw = self.xnewpak[n];
            if self.iboundpak[n] != 0 {
                let iposd = self.idxdglo[idx];
                let rate = self.ratesim[n];
                // derivative of the pumping rate
                let rate2 = self.calculate_wellq(n, hmaw + DEM4);
                let drterm = (rate2 - rate) / DEM4;
                ops.add(iposd, drterm);
                rhs[iloc] += drterm * hmaw;
                // flowing well
                if self.iflowingwells > 0 && self.fwcond[n] > DZERO {
                    let bt = self.fwelev[n];
                    let tp = bt + self.fwrlen[n];
                    let scale = s_q_saturation(tp, bt, hmaw, None, None);
                    let cfw = scale * self.fwcond[n];
                    self.ifwdischarge[n] = 0;
                    if cfw > DZERO {
                        self.ifwdischarge[n] = 1;
                    }
                    self.fwcondsim[n] = cfw;
                    let rterm = -cfw * hmaw;
                    if hmaw < tp {
                        let derv = s_q_saturation_derivative(tp, bt, hmaw, None, None);
                        let drterm = -(cfw + self.fwcond[n] * derv * (hmaw - bt));
                        ops.add(iposd, -self.fwcond[n] * derv * (hmaw - bt));
                        rhs[iloc] = rhs[iloc] - rterm + drterm * hmaw;
                    }
                }
            }
            for j in 0..self.nconn(n) {
                let jpos = self.jpos(n, j);
                if self.iboundpak[n] != 0 && self.iboundconn[jpos] != 0 {
                    let igwfnode = self.gwfnode(n, j);
                    let hgwf = self.gwf.xnew[igwfnode];
                    let iposd = self.idxdglo[idx];
                    let iposoffd = self.idxoffdglo[idx];
                    let isymnode = igwfnode;
                    let ipossymd = self.idxsymdglo[idx];
                    let ipossymoffd = self.idxsymoffdglo[idx];
                    let t = self.conn_terms(n, j, flow, true);
                    flow = t.flow;
                    let (term, term2) = (t.term, t.term2);
                    if hmaw > hgwf {
                        // maw is upstream
                        if t.icflow {
                            let rhsterm = term2 * hgwf + term * hmaw;
                            rhs[iloc] += rhsterm;
                            rhs[isymnode] -= rhsterm;
                            if self.iboundpak[n] > 0 {
                                ops.add(iposd, term);
                                ops.add(iposoffd, term2);
                            }
                            ops.add(ipossymd, -term2);
                            ops.add(ipossymoffd, -term);
                        } else {
                            rhs[iloc] += term * hmaw;
                            rhs[isymnode] -= term * hmaw;
                            ops.add(iposd, term);
                            if self.gwf.ibound[igwfnode] > 0 {
                                ops.add(ipossymoffd, -term);
                            }
                        }
                    } else if t.icflow {
                        // gwf is upstream
                        let rhsterm = term2 * hmaw + term * hgwf;
                        rhs[iloc] += rhsterm;
                        rhs[isymnode] -= rhsterm;
                        if self.iboundpak[n] > 0 {
                            ops.add(iposd, term2);
                            ops.add(iposoffd, term);
                        }
                        ops.add(ipossymd, -term);
                        ops.add(ipossymoffd, -term2);
                    } else {
                        rhs[iloc] += term * hgwf;
                        rhs[isymnode] -= term * hgwf;
                        if self.iboundpak[n] > 0 {
                            ops.add(iposoffd, term);
                        }
                        ops.add(ipossymd, -term);
                    }
                }
                idx += 1;
            }
        }
    }

    /// Largest rate change of a damped well, as a head change (the rate
    /// check of maw_cc); returns the well (1-based, 0 for none) and change.
    pub fn rate_change(&self) -> (i32, f64) {
        let mut dpakmax = DZERO;
        let mut locdpak = 0;
        for n in 0..self.nmawwells {
            if self.iboundpak[n] < 1 {
                continue;
            }
            if self.nurweight[n] < DONE {
                let qtolfact = if self.area[n] > DZERO {
                    self.delt / self.area[n]
                } else {
                    DZERO
                };
                let dq = (self.qsim0[n] - self.ratesim[n]) * qtolfact;
                if dq.abs() > dpakmax.abs() {
                    dpakmax = dq;
                    locdpak = n as i32 + 1;
                }
            }
        }
        (locdpak, dpakmax)
    }

    /// Largest rate the aquifer can supply to well `n` with the well head
    /// at the well bottom (the over-demand check of maw_cc).
    pub fn max_supply(&self, n: usize) -> f64 {
        let botw = self.bot[n];
        let mut qmax = DZERO;
        for j in 0..self.nconn(n) {
            let jpos = self.jpos(n, j);
            if self.iboundconn[jpos] == 0 {
                continue;
            }
            let igwfnode = self.gwfnode(n, j);
            let hgwf = self.gwf.xnew[igwfnode];
            let bmaw = self.botscrn[jpos];
            let hv = botw.max(bmaw);
            let sat = self.calculate_saturation(n, j, igwfnode, Some(hv));
            let cmaw = self.satcond[jpos] * sat;
            qmax += cmaw * (hgwf - hv).max(DZERO);
        }
        qmax
    }

    /// Well budget terms after the connection flows are in `simvals`
    /// (maw_cq, after bnd_cq).
    pub fn cq(&mut self) {
        for n in 0..self.nmawwells {
            self.qout[n] = DZERO;
            self.qsto[n] = DZERO;
            if self.iflowingwells > 0 {
                self.qfw[n] = DZERO;
            }
            if self.iboundpak[n] == 0 {
                continue;
            }
            let hmaw = self.xnewpak[n];
            self.xsto[n] = hmaw;
            let mut rrate = self.ratesim[n];
            if rrate < DZERO {
                self.qout[n] = rrate;
            }
            if self.iflowingwells > 0 && self.fwcond[n] > DZERO {
                let cfw = self.fwcondsim[n];
                if self.ifwdischarge[n] == 1 {
                    self.xsto[n] = self.fwelev[n];
                }
                rrate = cfw * (self.fwelev[n] - hmaw);
                self.qfw[n] = rrate;
                self.qout[n] += rrate;
            }
            // storage, as built in fc
            if self.imawiss != 1 {
                if self.iflowingwells > 0 && self.ifwdischarge[n] == 1 {
                    rrate = -self.area[n] * (self.xsto[n] - self.xoldsto[n]) / self.delt;
                } else {
                    let ss = s_quadratic0sp(hmaw, self.bot[n], Some(self.satomega));
                    let ssold = s_quadratic0sp(self.xoldsto[n], self.bot[n], Some(self.satomega));
                    rrate = -self.area[n] * (ss - ssold) / self.delt;
                }
                self.qsto[n] = rrate;
            }
        }
        // gwf and constant flow
        let mut ibnd = 0;
        for n in 0..self.nmawwells {
            self.qconst[n] = DZERO;
            for _ in 0..self.nconn(n) {
                let rrate = -self.simvals[ibnd];
                self.qleak[ibnd] = rrate;
                if self.iboundpak[n] < 0 {
                    self.qconst[n] -= rrate;
                    if -rrate < DZERO {
                        self.qout[n] -= rrate;
                    }
                }
                ibnd += 1;
            }
            if self.iboundpak[n] < 0 {
                self.qconst[n] -= self.ratesim[n];
                if self.iflowingwells > 0 {
                    self.qconst[n] -= self.qfw[n];
                }
                if self.imawiss != 1 {
                    self.qconst[n] -= self.qsto[n];
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn damp_weight_cuts_on_reversal_and_recovers() {
        // reversal larger than half the last change: cut
        assert_eq!(damp_weight(-8.0, 10.0, 1.0, 0.7, 0.5, 0.01, 0.2), 0.7);
        // reversal that is shrinking on its own: recover
        assert_eq!(damp_weight(-1.0, 10.0, 0.5, 0.7, 0.5, 0.01, 0.2), 0.7);
        // never below the minimum or above one
        assert_eq!(damp_weight(-8.0, 10.0, 0.011, 0.7, 0.5, 0.01, 0.2), 0.01);
        assert_eq!(damp_weight(1.0, 1.0, 0.95, 0.7, 0.5, 0.01, 0.2), 1.0);
    }

    #[test]
    fn vertical_screen_length_is_the_thickness() {
        assert_eq!(screen_length(10.0, 0.5, 0.0), 10.0);
    }

    #[test]
    fn nur_holds_a_head_above_the_well_bottom() {
        let mut nurdxold = [0.0];
        let mut nurweight = [1.0];
        let mut x = [-5.0];
        let mut dx = [0.0];
        let mut dxmax = 0.0;
        let mut locmax = 0;
        let changed = nur(
            &[1],
            &[0.0],
            &mut nurdxold,
            &mut nurweight,
            &mut x,
            &[10.0],
            &mut dx,
            &mut dxmax,
            &mut locmax,
        );
        assert!(changed);
        // 10 * (1 - 0.9) + 0 * 0.9
        assert!((x[0] - 1.0).abs() < 1.0e-12);
        assert_eq!(locmax, 1);
        assert_eq!(dx[0], 0.0);
    }
}
