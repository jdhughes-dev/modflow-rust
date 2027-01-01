//! Unsaturated zone flow package terms (gwf-uzf.f90): the solve over the
//! UZF cells that gives each cell's terms in the groundwater equation, the
//! split of rejected infiltration and groundwater discharge with the
//! mover, and the changes the package convergence check compares.

pub mod ffi;

use crate::model::model_utilities::uzf_cell_group::CellGroup;
use crate::utilities::constants::DZERO;
use crate::utilities::guarded_div::guarded_div;
use crate::utilities::input_output::{TABCENTER, TABLEFT};
use crate::utilities::table::{LINELENGTH, Table, TableOptions};

/// Length of a boundary name (LENBOUNDNAME).
const LENBOUNDNAME: usize = 40;

/// One row of a UZF period's PRINT_INPUT table: the UZF cell number, the
/// name of its GWF cell ("none" when it has none), its values (FINF, then
/// PET, EXTDEP, and EXTWC, then HA, HROOT, and ROOTACT, as the ET option
/// uses them), and its boundary name with BOUNDNAMES.
pub struct PeriodRow {
    pub n: i32,
    pub cellid: String,
    pub values: Vec<f64>,
    pub boundname: Option<String>,
}

/// The PRINT_INPUT table of a UZF period (uzf_rp): `text` and `packname`
/// name the package in the title, `ietflag` says which ET values the rows
/// have (0 none, 1 PET, EXTDEP, and EXTWC, 2 also HA, HROOT, and ROOTACT),
/// and `named` whether they have boundary names.
pub fn period_table(
    text: &str,
    packname: &str,
    kper: i32,
    ietflag: i32,
    named: bool,
    rows: &[PeriodRow],
) -> Table {
    let mut tags = vec!["FINF"];
    if ietflag != 0 {
        tags.extend(["PET", "EXTDEP", "EXTWC"]);
        if ietflag == 2 {
            tags.extend(["HA", "HROOT", "ROOTACT"]);
        }
    }
    let ntabcols = 2 + tags.len() + usize::from(named);
    let title = format!(
        "{} PACKAGE ({}) DATA FOR PERIOD {kper:>6}",
        text.trim(),
        packname.trim()
    );
    let mut t = Table::new(
        title.as_bytes(),
        TableOptions {
            maxbound: 1,
            ntableterm: ntabcols,
            transient: false,
            lineseparator: true,
            sep: b' ',
            finalize: false,
        },
    );
    let padded = |text: &str, n: usize| {
        let mut b = text.as_bytes().to_vec();
        b.resize(n, b' ');
        b
    };
    let _ = t.initialize_column(&padded("NUMBER", LINELENGTH), 10, TABCENTER);
    let _ = t.initialize_column(&padded("CELLID", LINELENGTH), 20, TABLEFT);
    for tag in &tags {
        let _ = t.initialize_column(&padded(tag, LINELENGTH), 12, TABCENTER);
    }
    if named {
        let _ = t.initialize_column(&padded("BOUNDNAME", LINELENGTH), LENBOUNDNAME, TABLEFT);
    }
    for r in rows {
        let _ = t.add_integer(r.n);
        let _ = t.add_string(&padded(&r.cellid, 20));
        for &v in &r.values {
            let _ = t.add_real(v);
        }
        if let Some(name) = &r.boundname {
            let _ = t.add_string(&padded(name, LENBOUNDNAME));
        }
    }
    t.finalize_table();
    t
}

/// The package flags the solve uses.
pub struct UzfFlags {
    pub ietflag: i32,
    pub igwetflag: i32,
    pub issflag: i32,
    pub iseepflag: i32,
    pub imover: bool,
}

/// The package arrays, by UZF cell unless noted. The mover arrays are
/// empty when the package has no mover.
pub struct UzfPackage<'a> {
    /// GWF node of each UZF cell (1-based)
    pub nodelist: &'a [i32],
    /// by GWF node
    pub ibound: &'a [i32],
    /// heads by GWF node
    pub xnew: &'a [f64],
    pub hcof: &'a mut [f64],
    pub rhs: &'a mut [f64],
    pub deriv: &'a mut [f64],
    pub rejinf: &'a mut [f64],
    pub rch: &'a mut [f64],
    pub gwd: &'a mut [f64],
    pub wcnew: &'a mut [f64],
    pub wcold: &'a [f64],
    pub qsto: &'a mut [f64],
    pub qfrommvr: &'a [f64],
    pub qformvr: &'a mut [f64],
}

/// Rate of change in mobile water stored in the unsaturated zone of a cell
/// (get_storage_change).
#[allow(clippy::too_many_arguments)]
pub fn get_storage_change(
    top: f64,
    bot: f64,
    carea: f64,
    hold: f64,
    hnew: f64,
    wcold: f64,
    wcnew: f64,
    thtr: f64,
    delt: f64,
    iss: i32,
) -> f64 {
    if iss == 0 {
        let thknew = top - if hnew > bot { hnew } else { bot };
        let thkold = top - if hold > bot { hold } else { bot };
        let mut qsto = DZERO;
        if thknew > DZERO {
            qsto += thknew * (wcnew - thtr);
        }
        if thkold > DZERO {
            qsto -= thkold * (wcold - thtr);
        }
        qsto * carea / delt
    } else {
        DZERO
    }
}

/// Solve each active UZF cell at the current head and set its terms in
/// the groundwater equation, its rejected infiltration, recharge, and
/// discharge, the flow it offers the mover, its water content, and its
/// change in storage (uzf_solve). Returns the water reaching the water
/// table in the last cell solved, or the 0-based cell that needs more
/// waves than allowed.
pub fn uzf_solve(
    g: &mut CellGroup,
    p: &mut UzfPackage,
    f: &UzfFlags,
    reset_state: bool,
    delt: f64,
    totfluxtot: f64,
) -> Result<f64, usize> {
    let nodes = p.nodelist.len();
    let mut totfluxtot = totfluxtot;
    for n in 0..nodes {
        g.pet[n] = g.pet_max[n];
    }
    for n in 0..nodes {
        p.hcof[n] = DZERO;
        p.rhs[n] = DZERO;
        let mut trhs2 = DZERO;
        let mut thcof2 = DZERO;
        let mut derivgwet = DZERO;
        let node = (p.nodelist[n] - 1) as usize;
        let ivertflag = g.cell_below[n];
        let watabold = g.water_table_old[n];
        if p.ibound[node] > 0 {
            let qfrommvr = if f.imover { p.qfrommvr[n] } else { DZERO };
            let hgwf = p.xnew[node];

            // solve for the current cell
            let t = match g.solve(
                n,
                f.ietflag,
                f.issflag,
                f.iseepflag,
                hgwf,
                qfrommvr,
                reset_state,
                delt,
            ) {
                Some(t) => t,
                None => return Err(n),
            };
            totfluxtot = t.totfluxtot;

            // evapotranspiration from the water table
            if f.igwetflag > 0 {
                g.setgwpet(n, delt);
                g.simgwet(
                    f.igwetflag,
                    n,
                    hgwf,
                    &mut trhs2,
                    &mut thcof2,
                    &mut derivgwet,
                );
            }

            // potential evapotranspiration left for the cell below
            if f.ietflag > 0 && g.cell_below[n] > 0 {
                g.setbelowpet(n, (ivertflag - 1) as usize, delt);
            }

            p.deriv[n] = t.deriv + derivgwet;
            p.rejinf[n] = g.finf_rej[n] * g.uzfarea[n];
            p.rch[n] = g.flux_to_wt[n] * g.uzfarea[n] / delt;
            p.gwd[n] = g.surf_seep[n];
            p.hcof[n] = t.thcof + thcof2;
            p.rhs[n] = -t.trhs + trhs2;
            if f.imover {
                p.qformvr[n] += p.gwd[n] + p.rejinf[n];
            }
            p.wcnew[n] = t.watercontent;
            p.qsto[n] = get_storage_change(
                g.celtop[n],
                g.celbot[n],
                g.uzfarea[n],
                watabold,
                g.water_table[n],
                p.wcold[n],
                p.wcnew[n],
                g.theta_res[n],
                delt,
                f.issflag,
            );
        }
    }
    Ok(totfluxtot)
}

/// Budget flows of each UZF cell.
pub struct UzfFlows<'a> {
    pub appliedinf: &'a mut [f64],
    pub infiltration: &'a mut [f64],
    pub rejinftomvr: &'a mut [f64],
    pub gwdtomvr: &'a mut [f64],
    pub uzet: &'a mut [f64],
}

/// Applied infiltration, infiltration, and evapotranspiration of each
/// active cell, and its rejected infiltration and groundwater discharge
/// split between the mover, in proportion, and the rest (uzf_cq).
/// `qtomvr` is empty when the package has no mover.
pub fn uzf_cq_cells(
    g: &CellGroup,
    p: &mut UzfPackage,
    qtomvr: &[f64],
    q: &mut UzfFlows,
    imover: bool,
    delt: f64,
) {
    for n in 0..p.nodelist.len() {
        let node = (p.nodelist[n] - 1) as usize;
        if p.ibound[node] < 1 {
            continue;
        }
        // infiltration terms
        q.appliedinf[n] = g.finf_spec[n] * g.uzfarea[n];
        q.infiltration[n] = g.surf_infil[n] * g.uzfarea[n];

        // flow to the mover
        let qout = p.rejinf[n] + g.surf_seep[n];
        let qtomvr = if imover { qtomvr[n] } else { DZERO };

        // rejected infiltration; less than zero is a volumetric error from
        // more water sent to the mover than was available
        let mut qfact = DZERO;
        if qout > DZERO {
            qfact = guarded_div(p.rejinf[n], qout, qout > DZERO);
        }
        let mut r = p.rejinf[n];
        q.rejinftomvr[n] = qfact * qtomvr;
        r -= q.rejinftomvr[n];
        if r < DZERO {
            r = DZERO;
        }
        p.rejinf[n] = r;

        // groundwater discharge
        p.gwd[n] = g.surf_seep[n];
        qfact = DZERO;
        if qout > DZERO {
            qfact = guarded_div(p.gwd[n], qout, qout > DZERO);
        }
        r = p.gwd[n];
        q.gwdtomvr[n] = qfact * qtomvr;
        r -= q.gwdtomvr[n];
        if r < DZERO {
            r = DZERO;
        }
        p.gwd[n] = r;

        q.uzet[n] = g.et_uz[n] * g.uzfarea[n] / delt;
    }
}

/// The largest change, by magnitude, over the outer iteration of the
/// rejected infiltration, recharge, discharge, and inflow from the mover,
/// as a depth over the time step, each with its 1-based cell (the final
/// check of uzf_cc). A change not checked is zero.
#[allow(clippy::too_many_arguments)]
pub fn uzf_cc_changes(
    uzfarea: &[f64],
    rejinf0: &[f64],
    rejinf: &[f64],
    rch0: &[f64],
    rch: &[f64],
    gwd0: &[f64],
    gwd: &[f64],
    qfrommvr0: &[f64],
    qfrommvr: &[f64],
    iseepflag: i32,
    imover: bool,
    delt: f64,
) -> [(f64, i32); 4] {
    let mut dmax = [(DZERO, 0); 4];
    for n in 0..uzfarea.len() {
        let qtolfact = delt / uzfarea[n];
        let mut d = [
            qtolfact * (rejinf0[n] - rejinf[n]),
            qtolfact * (rch0[n] - rch[n]),
            DZERO,
            DZERO,
        ];
        if iseepflag == 1 {
            d[2] = qtolfact * (gwd0[n] - gwd[n]);
        }
        if imover {
            d[3] = qtolfact * (qfrommvr0[n] - qfrommvr[n]);
        }
        for (m, dn) in dmax.iter_mut().zip(d.iter()) {
            if n == 0 || dn.abs() > m.0.abs() {
                *m = (*dn, n as i32 + 1);
            }
        }
    }
    dmax
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn storage_change() {
        // the water table rises 1 into a 4-thick cell over a step of 2
        let q = get_storage_change(4.0, 0.0, 2.0, 1.0, 2.0, 0.2, 0.3, 0.1, 2.0, 0);
        assert!((q - (2.0 * 0.2 - 3.0 * 0.1) * 2.0 / 2.0).abs() < 1e-15);
        assert_eq!(
            get_storage_change(4.0, 0.0, 2.0, 1.0, 2.0, 0.2, 0.3, 0.1, 2.0, 1),
            0.0
        );
    }

    #[test]
    fn largest_changes() {
        let c = uzf_cc_changes(
            &[1.0, 2.0],
            &[1.0, 0.0],
            &[0.5, 0.0],
            &[0.0, 0.0],
            &[0.0, -4.0],
            &[0.0; 2],
            &[0.0; 2],
            &[],
            &[],
            0,
            false,
            1.0,
        );
        assert_eq!(c, [(0.5, 1), (2.0, 2), (0.0, 1), (0.0, 1)]);
    }

    #[test]
    fn period_table_has_a_column_for_each_value() {
        let rows = [PeriodRow {
            n: 1,
            cellid: "(1,1,1)".to_string(),
            values: vec![0.1, 0.2, 1.0, 0.05, -1.0, -2.0, 0.5],
            boundname: Some("UZ1".to_string()),
        }];
        let t = period_table("       UZF CELLS", "UZF-1", 3, 2, true, &rows);
        assert_eq!(t.terms.len(), 10);
        assert_eq!(t.title, b"UZF CELLS PACKAGE (UZF-1) DATA FOR PERIOD      3");
        assert!(!t.out.is_empty());
    }
}
