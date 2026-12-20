//! C entry points for GwfHfbModule.
//!
//! # Safety
//! `args` describes the model grid (see GridArgs), `icelltype` and `ibound`
//! hold a value for each cell and `hnew` for each cell of the model, and the
//! barrier arrays and `viscratio`, `aterm`, `condsav`, `csatsav`, `condhfb`,
//! and `apply` hold `nhfb` values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

use super::{Barriers, Grid, condsat_modify, condsat_reset, cq, fc, locate, xt3d_conductance};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::{GridArgs, grid, size};
use crate::utilities::memory::memory_manager::MemoryStore;

/// Number of cells, connections, and symmetric connections of the grid.
unsafe fn sizes(a: &GridArgs) -> (usize, usize, usize) {
    let g = unsafe { grid(a) };
    (g.nodes, g.ja.len(), g.hwva.len())
}

/// The arrays of the grid a barrier needs.
unsafe fn hfb_grid<'a>(a: &'a GridArgs, icelltype: *const i32) -> Grid<'a> {
    unsafe {
        let g = grid(a);
        Grid {
            ia: g.ia,
            ja: g.ja,
            jas: g.jas,
            ihc: g.ihc,
            hwva: g.hwva,
            top: g.top,
            bot: g.bot,
            icelltype: values(icelltype, g.nodes),
        }
    }
}

unsafe fn barriers<'a>(
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
) -> Barriers<'a> {
    let n = size(nhfb);
    unsafe {
        Barriers {
            noden: values(noden, n),
            nodem: values(nodem, n),
            idxloc: values(idxloc, n),
            hydchr: values(hydchr, n),
        }
    }
}

/// Position of each barrier's connection and the earlier barrier on the
/// same connection, if any.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_locate(
    args: *const GridArgs,
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *mut i32,
    dup: *mut i32,
) {
    let n = size(nhfb);
    unsafe {
        let a = &*args;
        let (_, _, njas) = sizes(a);
        let g = hfb_grid(a, std::ptr::null());
        locate(
            &g,
            values(noden, n),
            values(nodem, n),
            njas,
            values_mut(idxloc, n),
            values_mut(dup, n),
        );
    }
}

/// Combine the saturated conductances with the barriers.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_condsat_modify(
    args: *const GridArgs,
    icelltype: *const i32,
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
    inewton: i32,
    condsat: *mut f64,
    csatsav: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (_, _, njas) = sizes(a);
        let b = barriers(nhfb, noden, nodem, idxloc, hydchr);
        condsat_modify(
            &hfb_grid(a, icelltype),
            &b,
            inewton,
            values_mut(condsat, njas),
            values_mut(csatsav, size(nhfb)),
        );
    }
}

/// Restore the saturated conductances.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_condsat_reset(
    args: *const GridArgs,
    nhfb: i32,
    idxloc: *const i32,
    condsat: *mut f64,
    csatsav: *const f64,
) {
    unsafe {
        let g = grid(&*args);
        let n = size(nhfb);
        condsat_reset(
            g.jas,
            values(idxloc, n),
            values_mut(condsat, g.hwva.len()),
            values(csatsav, n),
        );
    }
}

/// Conductance of each barrier for the XT3D correction; `flows` is 1 for
/// the flow calculation.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_xt3d_conductance(
    args: *const GridArgs,
    icelltype: *const i32,
    ibound: *const i32,
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
    inewton: i32,
    flows: i32,
    hnew: *const f64,
    viscratio: *const f64,
    condhfb: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nodes, _, _) = sizes(a);
        let n = size(nhfb);
        xt3d_conductance(
            &hfb_grid(a, icelltype),
            &barriers(nhfb, noden, nodem, idxloc, hydchr),
            values(ibound, nodes),
            inewton,
            flows != 0,
            values(hnew, nodes),
            values(viscratio, n),
            values_mut(condhfb, n),
        );
    }
}

/// Conductance of each barrier's connection combined with the barrier.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_fc(
    args: *const GridArgs,
    icelltype: *const i32,
    ibound: *const i32,
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
    ivsc: i32,
    hnew: *const f64,
    viscratio: *const f64,
    aterm: *const f64,
    condsav: *mut f64,
    apply: *mut i32,
) {
    unsafe {
        let a = &*args;
        let (nodes, _, _) = sizes(a);
        let n = size(nhfb);
        fc(
            &hfb_grid(a, icelltype),
            &barriers(nhfb, noden, nodem, idxloc, hydchr),
            values(ibound, nodes),
            ivsc,
            values(hnew, nodes),
            values(viscratio, n),
            values(aterm, n),
            values_mut(condsav, n),
            values_mut(apply, n),
        );
    }
}

/// Flow across each barrier.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_cq(
    args: *const GridArgs,
    icelltype: *const i32,
    ibound: *const i32,
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
    ivsc: i32,
    hnew: *const f64,
    condsav: *const f64,
    flowja: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nodes, nja, _) = sizes(a);
        cq(
            &hfb_grid(a, icelltype),
            &barriers(nhfb, noden, nodem, idxloc, hydchr),
            values(ibound, nodes),
            ivsc,
            values(hnew, nodes),
            values(condsav, size(nhfb)),
            values_mut(flowja, nja),
        );
    }
}

/// Replace the conductance of each barrier's connection in the matrix
/// values `amat` (`namat` entries) with the conductance combined with the
/// barrier; `isym` and `idxglo` hold `nja` values.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_hfb_rs_assemble_fc(
    args: *const GridArgs,
    icelltype: *const i32,
    ibound: *const i32,
    nhfb: i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
    ivsc: i32,
    hnew: *const f64,
    viscratio: *const f64,
    isym: *const i32,
    idxglo: *const i32,
    namat: i32,
    amat: *mut f64,
    condsav: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nodes, nja, _) = sizes(a);
        let n = size(nhfb);
        super::assemble_fc(
            &hfb_grid(a, icelltype),
            &barriers(nhfb, noden, nodem, idxloc, hydchr),
            values(ibound, nodes),
            ivsc,
            values(hnew, nodes),
            values(viscratio, n),
            values(isym, nja),
            values(idxglo, nja),
            values_mut(amat, size(namat)),
            values_mut(condsav, n),
        );
    }
}

/// The arguments of the HFB stages of a GWF model run from Rust, read from
/// the memory store: the connection and cell arrays of the model, the
/// barriers (`nhfb` points to their number, which a stress period can
/// change), the package's Newton-Raphson and viscosity flags, and the XT3D
/// flag of the model (the Fortran runs the stages with XT3D).
pub struct HfbStageArgs {
    nodes: usize,
    nja: usize,
    njas: usize,
    ia: *const i32,
    ja: *const i32,
    jas: *const i32,
    isym: *const i32,
    ihc: *const i32,
    hwva: *const f64,
    top: *const f64,
    bot: *const f64,
    icelltype: *const i32,
    ibound: *const i32,
    nhfb: *const i32,
    noden: *const i32,
    nodem: *const i32,
    idxloc: *const i32,
    hydchr: *const f64,
    condsav: *mut f64,
    inewton: i32,
    ivsc: i32,
    pub ixt3d: i32,
}

/// Read the HFB stage arguments of the GWF model at memory path `model`,
/// with its connections at memory path `con`, from the memory store.
///
/// # Safety
/// The variables of the model, its DIS, NPF, connections, and HFB package
/// are allocated.
pub unsafe fn stage_args_from_store(
    store: &mut MemoryStore,
    model: &str,
    con: &str,
) -> HfbStageArgs {
    let hfb = format!("{model}/HFB");
    let dis = format!("{model}/DIS");
    let npf = format!("{model}/NPF");
    let xt3d = format!("{model}/XT3D");
    unsafe {
        let ixt3d = if store.find(&xt3d, "IXT3D").is_some() {
            store.scalar(&xt3d, "IXT3D")
        } else {
            0
        };
        HfbStageArgs {
            nodes: size(store.scalar(&dis, "NODES")),
            nja: size(store.scalar(con, "NJA")),
            njas: size(store.scalar(con, "NJAS")),
            ia: store.data_of(con, "IA") as *const i32,
            ja: store.data_of(con, "JA") as *const i32,
            jas: store.data_of(con, "JAS") as *const i32,
            isym: store.data_of(con, "ISYM") as *const i32,
            ihc: store.data_of(con, "IHC") as *const i32,
            hwva: store.data_of(con, "HWVA") as *const f64,
            top: store.data_of(&dis, "TOP") as *const f64,
            bot: store.data_of(&dis, "BOT") as *const f64,
            icelltype: store.data_of(&npf, "ICELLTYPE") as *const i32,
            ibound: store.data_of(model, "IBOUND") as *const i32,
            nhfb: store.data_of(&hfb, "NHFB") as *const i32,
            noden: store.data_of(&hfb, "NODEN") as *const i32,
            nodem: store.data_of(&hfb, "NODEM") as *const i32,
            idxloc: store.data_of(&hfb, "IDXLOC") as *const i32,
            hydchr: store.data_of(&hfb, "HYDCHR") as *const f64,
            condsav: store.data_of(&hfb, "CONDSAV") as *mut f64,
            inewton: store.scalar(&hfb, "INEWTON"),
            ivsc: store.scalar(&hfb, "IVSC"),
            ixt3d,
        }
    }
}

impl HfbStageArgs {
    unsafe fn grid(&self) -> Grid<'_> {
        unsafe {
            Grid {
                ia: values(self.ia, self.nodes + 1),
                ja: values(self.ja, self.nja),
                jas: values(self.jas, self.nja),
                ihc: values(self.ihc, self.njas),
                hwva: values(self.hwva, self.njas),
                top: values(self.top, self.nodes),
                bot: values(self.bot, self.nodes),
                icelltype: values(self.icelltype, self.nodes),
            }
        }
    }

    unsafe fn barriers(&self) -> Barriers<'_> {
        unsafe { barriers(*self.nhfb, self.noden, self.nodem, self.idxloc, self.hydchr) }
    }
}

/// Run the HFB fill-coefficients stage (hfb_fc) without XT3D or viscosity:
/// with Newton-Raphson the barriers are in the saturated conductances, and
/// otherwise the conductance of each barrier's connection in the matrix
/// values `amat` is replaced. Returns false when the Fortran must run the
/// stage.
///
/// # Safety
/// `hnew` holds the model's cells, and `idxglo` its connections.
pub unsafe fn run_fc_stage(
    s: &HfbStageArgs,
    hnew: &[f64],
    idxglo: &[i32],
    amat: &mut [f64],
) -> bool {
    if s.ixt3d != 0 || (s.inewton == 0 && s.ivsc != 0) {
        return false;
    }
    if s.inewton != 0 {
        return true;
    }
    unsafe {
        let b = s.barriers();
        let n = b.hydchr.len();
        // without viscosity each ratio is one (visc_ratios)
        let viscratio = vec![1.0; n];
        super::assemble_fc(
            &s.grid(),
            &b,
            values(s.ibound, s.nodes),
            s.ivsc,
            hnew,
            &viscratio,
            values(s.isym, s.nja),
            idxglo,
            amat,
            values_mut(s.condsav, n),
        );
    }
    true
}

/// Run the HFB flow stage (hfb_cq) without XT3D: without Newton-Raphson,
/// set the flow across each barrier of a convertible cell (or with
/// viscosity) in `flowja`. Returns false when the Fortran must run the
/// stage.
///
/// # Safety
/// `hnew` holds the model's cells, and `flowja` its connections.
pub unsafe fn run_cq_stage(s: &HfbStageArgs, hnew: &[f64], flowja: &mut [f64]) -> bool {
    if s.ixt3d != 0 {
        return false;
    }
    if s.inewton != 0 {
        return true;
    }
    unsafe {
        let b = s.barriers();
        let n = b.hydchr.len();
        cq(
            &s.grid(),
            &b,
            values(s.ibound, s.nodes),
            s.ivsc,
            hnew,
            values(s.condsav, n),
            flowja,
        );
    }
    true
}

/// The barriers between active cells for the XT3D correction (hfb_fc and,
/// with `flows`, hfb_cq with XT3D): each barrier's lower and higher
/// numbered cell (0-based) and its conductance. None when the Fortran must
/// run the stage: with viscosity, whose ratios the Fortran holds.
///
/// # Safety
/// `hnew` holds the model's cells.
pub unsafe fn xt3d_barriers(
    s: &HfbStageArgs,
    hnew: &[f64],
    flows: bool,
) -> Option<Vec<(usize, usize, f64)>> {
    if s.ivsc != 0 {
        return None;
    }
    unsafe {
        let b = s.barriers();
        let nb = b.hydchr.len();
        let ibound = values(s.ibound, s.nodes);
        // without viscosity each ratio is one (visc_ratios)
        let viscratio = vec![1.0; nb];
        let mut condhfb = vec![0.0; nb];
        xt3d_conductance(
            &s.grid(),
            &b,
            ibound,
            s.inewton,
            flows,
            hnew,
            &viscratio,
            &mut condhfb,
        );
        let mut list = Vec::new();
        for (i, &cond) in condhfb.iter().enumerate() {
            let (n0, m0) = b.cells(i);
            let (n, m) = (n0.min(m0), n0.max(m0));
            if ibound[n] == 0 || ibound[m] == 0 {
                continue;
            }
            list.push((n, m, cond));
        }
        Some(list)
    }
}
