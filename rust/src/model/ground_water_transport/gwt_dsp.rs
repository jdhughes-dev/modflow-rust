//! Dispersion (gwt-dsp.f90).
//!
//! The unit normal of each connection, which the Fortran computes once from
//! the grid, is passed in for each symmetric connection.

pub mod ffi;

use crate::model::model_utilities::discretization_base::Grid;
use crate::model::model_utilities::gwf_conductance_utils::staggered_thkfrac;
use crate::utilities::constants::{DHALF, DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::h_geo_util::hyeff;

/// Dispersivities and diffusion of each cell; the dispersivities are empty
/// unless `idisp` is set and the diffusion unless `idiffc` is set.
pub struct Dispersivity<'a> {
    pub idisp: i32,
    pub idiffc: i32,
    pub alh: &'a [f64],
    pub alv: &'a [f64],
    pub ath1: &'a [f64],
    pub ath2: &'a [f64],
    pub atv: &'a [f64],
    pub diffc: &'a [f64],
    pub thetam: &'a [f64],
}

/// The dispersion tensor of each cell.
pub struct Ellipse<'a> {
    pub d11: &'a mut [f64],
    pub d22: &'a mut [f64],
    pub d33: &'a mut [f64],
    pub angle1: &'a mut [f64],
    pub angle2: &'a mut [f64],
    pub angle3: &'a mut [f64],
}

/// Dispersion tensor of each cell from the specific discharge
/// (calcdispellipse).
pub fn calc_disp_ellipse(
    ibdgwfsat0: &[i32],
    spdis: &[[f64; 3]],
    p: &Dispersivity,
    e: &mut Ellipse,
) {
    for n in 0..e.d11.len() {
        e.d11[n] = DZERO;
        e.d22[n] = DZERO;
        e.d33[n] = DZERO;
        e.angle1[n] = DZERO;
        e.angle2[n] = DZERO;
        e.angle3[n] = DZERO;
        if ibdgwfsat0[n] == 0 {
            continue;
        }
        let qx = spdis[n][0];
        let qy = spdis[n][1];
        let qz = spdis[n][2];
        let mut q = qx * qx + qy * qy + qz * qz;
        if q > DZERO {
            q = q.sqrt();
        }
        let (mut alh, mut alv, mut ath1, mut ath2, mut atv) = (DZERO, DZERO, DZERO, DZERO, DZERO);
        if p.idisp > 0 {
            alh = p.alh[n];
            alv = p.alv[n];
            ath1 = p.ath1[n];
            ath2 = p.ath2[n];
            atv = p.atv[n];
        }
        let mut dstar = DZERO;
        if p.idiffc > 0 {
            dstar = p.diffc[n] * p.thetam[n];
        }
        let mut al = DZERO;
        let mut at1 = DZERO;
        let mut at2 = DZERO;
        let qpos = q > DZERO;
        if qpos {
            let qzoq = guarded_div(qz, q, qpos);
            let qzoqsquared = qzoq * qzoq;
            al = alh * (DONE - qzoqsquared) + alv * qzoqsquared;
            at1 = ath1 * (DONE - qzoqsquared) + atv * qzoqsquared;
            at2 = ath2 * (DONE - qzoqsquared) + atv * qzoqsquared;
        }
        e.d11[n] = al * q + dstar;
        e.d22[n] = at1 * q + dstar;
        e.d33[n] = at2 * q + dstar;
        if p.idisp > 0 {
            e.angle3[n] = DZERO;
            let a = if qpos {
                (-DONE).max(DONE.min(guarded_div(qz, q, qpos)))
            } else {
                DZERO
            };
            e.angle2[n] = a.asin();
            if qx != DZERO || qy != DZERO {
                e.angle1[n] = qy.atan2(qx);
            } else {
                e.angle1[n] = DZERO;
            }
        }
    }
}

/// Dispersion coefficient of each symmetric connection (calcdispcoef).
pub fn calc_disp_coef(
    grid: &Grid,
    ibdgwfsat0: &[i32],
    gwfsat: &[f64],
    normal: &[[f64; 3]],
    e: &Ellipse,
    dispcoef: &mut [f64],
) {
    let iavgmeth = 1;
    for n in 0..grid.nodes {
        if ibdgwfsat0[n] == 0 {
            continue;
        }
        let ia0 = grid.ia[n] as usize;
        let ia1 = grid.ia[n + 1] as usize - 1;
        for ipos in ia0..ia1 {
            let m = grid.ja[ipos] as usize - 1;
            if m < n {
                continue;
            }
            let isympos = grid.jas[ipos] as usize - 1;
            dispcoef[isympos] = DZERO;
            if ibdgwfsat0[m] == 0 {
                continue;
            }
            let hwva = grid.hwva[isympos];
            let mut clnm = grid.cl1[isympos];
            let mut clmn = grid.cl2[isympos];
            let ihc = grid.ihc[isympos];
            let (topn, topm) = (grid.top[n], grid.top[m]);
            let (botn, botm) = (grid.bot[n], grid.bot[m]);
            let (satn, satm) = (gwfsat[n], gwfsat[m]);
            let [vg1, vg2, vg3] = normal[isympos];
            let dn = hyeff(
                e.d11[n],
                e.d22[n],
                e.d33[n],
                e.angle1[n],
                e.angle2[n],
                e.angle3[n],
                vg1,
                vg2,
                vg3,
                iavgmeth,
            );
            let dm = hyeff(
                e.d11[m],
                e.d22[m],
                e.d33[m],
                e.angle1[m],
                e.angle2[m],
                e.angle3[m],
                vg1,
                vg2,
                vg3,
                iavgmeth,
            );
            let anm;
            let amn;
            if ihc == 0 {
                clnm = satn * (topn - botn) * DHALF;
                clmn = satm * (topm - botm) * DHALF;
                let mut a = hwva;
                if satn == DZERO || (n > m && satn < DONE) {
                    a = DZERO;
                }
                if satm == DZERO || (m > n && satm < DONE) {
                    a = DZERO;
                }
                anm = a;
                amn = a;
            } else {
                let (thksatn, thksatm) = if ihc == 2 {
                    (
                        staggered_thkfrac(topn, botn, satn, topm, botm),
                        staggered_thkfrac(topm, botm, satm, topn, botn),
                    )
                } else {
                    ((topn - botn) * satn, (topm - botm) * satm)
                };
                if satn == DZERO || satm == DZERO {
                    anm = DZERO;
                    amn = DZERO;
                } else {
                    anm = thksatn * hwva;
                    amn = thksatm * hwva;
                }
            }
            let cn = if clnm > DZERO {
                guarded_div(dn * anm, clnm, clnm > DZERO)
            } else {
                DZERO
            };
            let cm = if clmn > DZERO {
                guarded_div(dm * amn, clmn, clmn > DZERO)
            } else {
                DZERO
            };
            let denom = cn + cm;
            let cond = if denom > DZERO {
                guarded_div(cn * cm, denom, denom > DZERO)
            } else {
                DZERO
            };
            dispcoef[isympos] = cond;
        }
    }
}

/// Matrix additions in order, as connection positions (1-based) and values.
pub struct MatrixAdds<'a> {
    pub ipos: &'a mut [i32],
    pub value: &'a mut [f64],
    pub count: usize,
}

impl MatrixAdds<'_> {
    fn add(&mut self, pos: usize, v: f64) {
        self.ipos[self.count] = pos as i32 + 1;
        self.value[self.count] = v;
        self.count += 1;
    }
}

/// Dispersion terms without XT3D (dsp_fc).
pub fn fc(
    grid: &Grid,
    mask: &[i32],
    isym: &[i32],
    ibdgwfsat0: &[i32],
    dispcoef: &[f64],
    adds: &mut MatrixAdds,
) {
    for n in 0..grid.nodes {
        if ibdgwfsat0[n] == 0 {
            continue;
        }
        let idiag = grid.ia[n] as usize - 1;
        let ia0 = grid.ia[n] as usize;
        let ia1 = grid.ia[n + 1] as usize - 1;
        for ipos in ia0..ia1 {
            if mask[ipos] == 0 {
                continue;
            }
            let m = grid.ja[ipos] as usize - 1;
            if m < n {
                continue;
            }
            if ibdgwfsat0[m] == 0 {
                continue;
            }
            let isympos = grid.jas[ipos] as usize - 1;
            let dnm = dispcoef[isympos];
            adds.add(ipos, dnm);
            adds.add(idiag, -dnm);
            let idiagm = grid.ia[m] as usize - 1;
            let isymcon = isym[ipos] as usize - 1;
            adds.add(isymcon, dnm);
            adds.add(idiagm, -dnm);
        }
    }
}

/// Dispersive flow of each connection without XT3D (dsp_cq).
pub fn cq(grid: &Grid, ibdgwfsat0: &[i32], dispcoef: &[f64], cnew: &[f64], flowja: &mut [f64]) {
    for n in 0..grid.nodes {
        if ibdgwfsat0[n] == 0 {
            continue;
        }
        let ia0 = grid.ia[n] as usize;
        let ia1 = grid.ia[n + 1] as usize - 1;
        for ipos in ia0..ia1 {
            let m = grid.ja[ipos] as usize - 1;
            if ibdgwfsat0[m] == 0 {
                continue;
            }
            let isympos = grid.jas[ipos] as usize - 1;
            let dnm = dispcoef[isympos];
            flowja[ipos] += dnm * (cnew[m] - cnew[n]);
        }
    }
}
