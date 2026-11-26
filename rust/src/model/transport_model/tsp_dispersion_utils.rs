//! Dispersion coefficients shared by solute dispersion and heat conduction
//! (TspDispersionUtils.f90).

use crate::model::ground_water_transport::gwt_dsp::Ellipse;
use crate::model::model_utilities::discretization_base::Grid;
use crate::model::model_utilities::gwf_conductance_utils::flow_area;
use crate::utilities::constants::{DHALF, DONE, DZERO};
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::h_geo_util::hyeff;

/// Dispersion coefficient of each symmetric connection (calc_dispcoef): the
/// combined half-cell conductances of n and m, each from the effective
/// dispersion normal to the shared face and the saturated flow area. The
/// unit normal of each symmetric connection is in `normal`.
pub fn calc_dispcoef(
    grid: &Grid,
    ibdsat: &[i32],
    sat: &[f64],
    normal: &[[f64; 3]],
    e: &Ellipse,
    dispcoef: &mut [f64],
) {
    // arithmetic averaging for effective dispersion
    let iavgmeth = 1;
    for n in 0..grid.nodes {
        if ibdsat[n] == 0 {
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
            if ibdsat[m] == 0 {
                continue;
            }
            let mut clnm = grid.cl1[isympos];
            let mut clmn = grid.cl2[isympos];
            let ihc = grid.ihc[isympos];
            let (satn, satm) = (sat[n], sat[m]);

            // effective dispersion for n and m normal to the shared face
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

            let hwva = grid.hwva[isympos];
            let (topn, topm) = (grid.top[n], grid.top[m]);
            let (botn, botm) = (grid.bot[n], grid.bot[m]);
            let mut anm = flow_area(ihc, hwva, topn, botn, satn, topm, botm);
            let mut amn = flow_area(ihc, hwva, topm, botm, satm, topn, botn);
            if ihc == 0 {
                clnm = satn * (topn - botn) * DHALF;
                clmn = satm * (topm - botm) * DHALF;

                // no vertical dispersion if either cell is dry, or if the
                // higher-numbered cell is partially saturated
                if satn == DZERO || (n > m && satn < DONE) {
                    anm = DZERO;
                }
                if satm == DZERO || (m > n && satm < DONE) {
                    anm = DZERO;
                }
                amn = anm;
            } else if satn == DZERO || satm == DZERO {
                // no horizontal dispersion to or from a dry cell
                anm = DZERO;
                amn = DZERO;
            }

            // combine the two half-cell conductances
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
