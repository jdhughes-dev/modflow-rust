//! C entry points for the default flow of GwfNpfModule.
//!
//! # Safety
//! Cell arrays hold `nodes` values (`ia` one more), position arrays `nja`,
//! and symmetric connection arrays `njas`. An angle or normal array that is
//! not allocated is passed as null, as are the exchange edges when there
//! are none and the wetting thresholds without wetting.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::slice::{from_raw_parts, from_raw_parts_mut};

use super::Npf;
use super::saturation::{Cells, NurResult, nur};
use super::spdis::{SpdisInput, calc_spdis};
use super::wetdry::{WetDry, WetDryError};
use crate::utilities::memory::memory_manager::MemoryStore;

/// Options and arrays, as the Fortran passes them.
#[repr(C)]
pub struct NpfArgs {
    nodes: i32,
    nja: i32,
    njas: i32,
    inewton: i32,
    ivarcv: i32,
    idewatcv: i32,
    iperched: i32,
    ihighcellsat: i32,
    icellavg: i32,
    iavgkeff: i32,
    ik22: i32,
    iangle1: i32,
    iangle2: i32,
    iangle3: i32,
    satomega: f64,
    ibound: *const i32,
    icelltype: *const i32,
    k11: *const f64,
    k22: *const f64,
    k33: *const f64,
    angle1: *const f64,
    angle2: *const f64,
    angle3: *const f64,
    sat: *const f64,
    top: *const f64,
    bot: *const f64,
    ia: *const i32,
    ja: *const i32,
    jas: *const i32,
    isym: *const i32,
    mask: *const i32,
    iformulation: *const i32,
    ihc: *const i32,
    condsat: *const f64,
    cl1: *const f64,
    cl2: *const f64,
    hwva: *const f64,
    normal_nm: *const [f64; 3],
    normal_mn: *const [f64; 3],
}

/// `n` values at `p`, or none when `p` is null.
unsafe fn values<'a, T>(p: *const T, n: usize) -> &'a [T] {
    if p.is_null() {
        &[]
    } else {
        unsafe { from_raw_parts(p, n) }
    }
}

pub unsafe fn npf(a: &NpfArgs) -> Npf<'_> {
    let nodes = a.nodes.max(0) as usize;
    let nja = a.nja.max(0) as usize;
    let njas = a.njas.max(0) as usize;
    unsafe {
        Npf {
            inewton: a.inewton,
            ivarcv: a.ivarcv,
            idewatcv: a.idewatcv,
            iperched: a.iperched,
            ihighcellsat: a.ihighcellsat,
            icellavg: a.icellavg,
            iavgkeff: a.iavgkeff,
            ik22: a.ik22,
            iangle1: a.iangle1,
            iangle2: a.iangle2,
            iangle3: a.iangle3,
            satomega: a.satomega,
            ibound: from_raw_parts(a.ibound, nodes),
            icelltype: from_raw_parts(a.icelltype, nodes),
            k11: from_raw_parts(a.k11, nodes),
            k22: from_raw_parts(a.k22, nodes),
            k33: from_raw_parts(a.k33, nodes),
            angle1: values(a.angle1, nodes),
            angle2: values(a.angle2, nodes),
            angle3: values(a.angle3, nodes),
            sat: from_raw_parts(a.sat, nodes),
            top: from_raw_parts(a.top, nodes),
            bot: from_raw_parts(a.bot, nodes),
            ia: from_raw_parts(a.ia, nodes + 1),
            ja: from_raw_parts(a.ja, nja),
            jas: from_raw_parts(a.jas, nja),
            isym: from_raw_parts(a.isym, nja),
            mask: from_raw_parts(a.mask, nja),
            iformulation: from_raw_parts(a.iformulation, nja),
            ihc: from_raw_parts(a.ihc, njas),
            condsat: values(a.condsat, njas),
            cl1: from_raw_parts(a.cl1, njas),
            cl2: from_raw_parts(a.cl2, njas),
            hwva: from_raw_parts(a.hwva, njas),
            normal_nm: values(a.normal_nm, nja),
            normal_mn: values(a.normal_mn, nja),
        }
    }
}

/// Conductance of each connection of the default formulation; update `rhs`
/// for perched connections.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_fc(
    args: *const NpfArgs,
    hnew: *const f64,
    rhs: *mut f64,
    cond: *mut f64,
    perched: *mut i32,
) {
    unsafe {
        let a = &*args;
        let nodes = a.nodes.max(0) as usize;
        let nja = a.nja.max(0) as usize;
        npf(a).fc(
            from_raw_parts(hnew, nodes),
            from_raw_parts_mut(rhs, nodes),
            from_raw_parts_mut(cond, nja),
            from_raw_parts_mut(perched, nja),
        );
    }
}

/// Newton-Raphson term and upstream cell of each connection of the default
/// formulation; update `rhs`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_fn(
    args: *const NpfArgs,
    hnew: *const f64,
    rhs: *mut f64,
    term: *mut f64,
    upstream: *mut i32,
) {
    unsafe {
        let a = &*args;
        let nodes = a.nodes.max(0) as usize;
        let nja = a.nja.max(0) as usize;
        npf(a).fn_(
            from_raw_parts(hnew, nodes),
            from_raw_parts_mut(rhs, nodes),
            from_raw_parts_mut(term, nja),
            from_raw_parts_mut(upstream, nja),
        );
    }
}

/// Flow at each position of the default formulation, into `flowja`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_cq(args: *const NpfArgs, hnew: *const f64, flowja: *mut f64) {
    unsafe {
        let a = &*args;
        let nodes = a.nodes.max(0) as usize;
        let nja = a.nja.max(0) as usize;
        npf(a).cq(from_raw_parts(hnew, nodes), from_raw_parts_mut(flowja, nja));
    }
}

/// Saturated conductance of each connection of cell `node` (1-based), or
/// of those to higher cells when `upper_only` is set. The conductances of
/// `args` are not read.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_condsat(
    args: *const NpfArgs,
    node: i32,
    upper_only: i32,
    ithickstartflag: *const i32,
    strt: *const f64,
    condsat: *mut f64,
) {
    unsafe {
        let a = &*args;
        let nodes = a.nodes.max(0) as usize;
        // condsat is written here, so it is not also read through args
        let b = NpfArgs {
            condsat: std::ptr::null(),
            ..*a
        };
        npf(&b).calc_condsat(
            (node - 1) as usize,
            upper_only != 0,
            from_raw_parts(ithickstartflag, nodes),
            from_raw_parts(strt, nodes),
            from_raw_parts_mut(condsat, a.njas.max(0) as usize),
        );
    }
}

/// `n` values at `p` to update, or none when `p` is null.
unsafe fn values_mut<'a, T>(p: *mut T, n: usize) -> &'a mut [T] {
    if p.is_null() {
        &mut []
    } else {
        unsafe { from_raw_parts_mut(p, n) }
    }
}

/// Cell geometry and saturation options, as the Fortran passes them.
#[repr(C)]
pub struct CellArgs {
    nodes: i32,
    inewton: i32,
    satomega: f64,
    ibound: *const i32,
    icelltype: *const i32,
    top: *const f64,
    bot: *const f64,
}

unsafe fn cells(a: &CellArgs) -> Cells<'_> {
    let n = a.nodes.max(0) as usize;
    unsafe {
        Cells {
            inewton: a.inewton,
            satomega: a.satomega,
            ibound: values(a.ibound, n),
            icelltype: values(a.icelltype, n),
            top: values(a.top, n),
            bot: values(a.bot, n),
        }
    }
}

/// Saturated fraction of a cell with top `top` and bottom `bot` at head
/// `hn`.
#[unsafe(no_mangle)]
pub extern "C" fn gwf_npf_thksat(inewton: i32, satomega: f64, top: f64, bot: f64, hn: f64) -> f64 {
    let c = Cells {
        inewton,
        satomega,
        ibound: &[],
        icelltype: &[],
        top: &[top],
        bot: &[bot],
    };
    c.thksat(0, hn)
}

/// Saturation of each convertible cell of the default formulation.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_saturation(
    args: *const CellArgs,
    ia: *const i32,
    nja: i32,
    iformulation: *const i32,
    hnew: *const f64,
    sat: *mut f64,
) {
    unsafe {
        let a = &*args;
        let n = a.nodes.max(0) as usize;
        cells(a).cf(
            values(ia, n + 1),
            values(iformulation, nja.max(0) as usize),
            values(hnew, n),
            values_mut(sat, n),
        );
    }
}

/// Saturation of each cell at the starting heads.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_initial_saturation(
    args: *const CellArgs,
    ithickstartflag: *const i32,
    strt: *const f64,
    sat: *mut f64,
) {
    unsafe {
        let a = &*args;
        let n = a.nodes.max(0) as usize;
        cells(a).initial_saturation(
            values(ithickstartflag, n),
            values(strt, n),
            values_mut(sat, n),
        );
    }
}

/// Newton-Raphson under-relaxation of heads below the bottom of a
/// convertible stack.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn gwf_npf_nur(
    nodes: i32,
    ibound: *const i32,
    icelltype: *const i32,
    ibotnode: *const i32,
    bot: *const f64,
    x: *mut f64,
    xtemp: *const f64,
    dx: *mut f64,
    inewtonur: *mut i32,
    dxmax: *mut f64,
    locmax: *mut i32,
) {
    let n = nodes.max(0) as usize;
    unsafe {
        let mut r = NurResult {
            inewtonur: *inewtonur,
            dxmax: *dxmax,
            locmax: *locmax,
        };
        nur(
            values(ibound, n),
            values(icelltype, n),
            values(ibotnode, n),
            values(bot, n),
            values_mut(x, n),
            values(xtemp, n),
            values_mut(dx, n),
            &mut r,
        );
        *inewtonur = r.inewtonur;
        *dxmax = r.dxmax;
        *locmax = r.locmax;
    }
}

/// Grid, cell state, flows, and exchange edges for the specific discharge,
/// as the Fortran passes them.
#[repr(C)]
pub struct SpdisArgs {
    nodes: i32,
    nja: i32,
    njas: i32,
    nedges: i32,
    inewton: i32,
    ibound: *const i32,
    icelltype: *const i32,
    hnew: *const f64,
    sat: *const f64,
    top: *const f64,
    bot: *const f64,
    ia: *const i32,
    ja: *const i32,
    jas: *const i32,
    ihc: *const i32,
    hwva: *const f64,
    cl1: *const f64,
    cl2: *const f64,
    conlen: *const f64,
    xnormal: *const f64,
    ynormal: *const f64,
    flowja: *const f64,
    iedge_ptr: *const i32,
    edge_idxs: *const i32,
    ihcedge: *const i32,
    propsedge: *const [f64; 5],
}

/// Specific discharge (x, y, z) of each cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_spdis(args: *const SpdisArgs, spdis: *mut [f64; 3]) {
    unsafe {
        let a = &*args;
        let n = a.nodes.max(0) as usize;
        let nja = a.nja.max(0) as usize;
        let njas = a.njas.max(0) as usize;
        let ne = a.nedges.max(0) as usize;
        let s = SpdisInput {
            inewton: a.inewton,
            ibound: values(a.ibound, n),
            icelltype: values(a.icelltype, n),
            hnew: values(a.hnew, n),
            sat: values(a.sat, n),
            top: values(a.top, n),
            bot: values(a.bot, n),
            ia: values(a.ia, n + 1),
            ja: values(a.ja, nja),
            jas: values(a.jas, nja),
            ihc: values(a.ihc, njas),
            hwva: values(a.hwva, njas),
            cl1: values(a.cl1, njas),
            cl2: values(a.cl2, njas),
            conlen: values(a.conlen, nja),
            xnormal: values(a.xnormal, nja),
            ynormal: values(a.ynormal, nja),
            flowja: values(a.flowja, nja),
            iedge_ptr: values(a.iedge_ptr, if ne > 0 { n + 1 } else { 0 }),
            edge_idxs: values(a.edge_idxs, ne),
            ihcedge: values(a.ihcedge, ne),
            propsedge: values(a.propsedge, ne),
        };
        calc_spdis(&s, values_mut(spdis, n));
    }
}

/// Wetting options and grid, as the Fortran passes them.
#[repr(C)]
pub struct WetDryArgs {
    nodes: i32,
    nja: i32,
    njas: i32,
    irewet: i32,
    iwetit: i32,
    ihdwet: i32,
    wetfct: f64,
    hdry: f64,
    wetdry: *const f64,
    icelltype: *const i32,
    top: *const f64,
    bot: *const f64,
    ia: *const i32,
    ja: *const i32,
    jas: *const i32,
    ihc: *const i32,
}

unsafe fn wetdry(a: &WetDryArgs) -> WetDry<'_> {
    let n = a.nodes.max(0) as usize;
    let nja = a.nja.max(0) as usize;
    unsafe {
        WetDry {
            irewet: a.irewet,
            iwetit: a.iwetit,
            ihdwet: a.ihdwet,
            wetfct: a.wetfct,
            hdry: a.hdry,
            wetdry: values(a.wetdry, n),
            icelltype: values(a.icelltype, n),
            top: values(a.top, n),
            bot: values(a.bot, n),
            ia: values(a.ia, n + 1),
            ja: values(a.ja, nja),
            jas: values(a.jas, nja),
            ihc: values(a.ihc, a.njas.max(0) as usize),
        }
    }
}

/// Whether dry cell `node` (1-based) with status `ibd` is rewetted by a
/// neighbor; if so, its new head is returned in `h`.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn gwf_npf_rewet(
    args: *const WetDryArgs,
    kiter: i32,
    node: i32,
    ibd: i32,
    hm: f64,
    ibdm: i32,
    ihc: i32,
    h: *mut f64,
) -> i32 {
    unsafe {
        match wetdry(&*args).rewet(kiter, node as usize - 1, ibd, hm, ibdm, ihc) {
            Some(v) => {
                *h = v;
                1
            }
            None => 0,
        }
    }
}

/// Wet and dry cells; return the changes in `events` (code and cell, two
/// per cell at most), their number in `nev`, and a problem that stopped
/// the drying in `err` (code 0 for none).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_wetdry(
    args: *const WetDryArgs,
    kiter: i32,
    ibound: *mut i32,
    hnew: *mut f64,
    events: *mut [i32; 2],
    nev: *mut i32,
    err: *mut WetDryError,
) {
    unsafe {
        let a = &*args;
        let n = a.nodes.max(0) as usize;
        let (count, e) = wetdry(a).wetdry(
            kiter,
            values_mut(ibound, n),
            values_mut(hnew, n),
            values_mut(events, 2 * n),
        );
        *nev = count as i32;
        *err = e.unwrap_or_default();
    }
}

/// Add the conductances of the default formulation to the matrix values
/// `amat` of `namat` entries; `idxglo` holds `nja` 1-based positions.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_assemble_fc(
    args: *const NpfArgs,
    cond: *const f64,
    perched: *const i32,
    idxglo: *const i32,
    namat: i32,
    amat: *mut f64,
) {
    unsafe {
        let a = &*args;
        let nja = a.nja.max(0) as usize;
        npf(a).assemble_fc(
            from_raw_parts(cond, nja),
            from_raw_parts(perched, nja),
            from_raw_parts(idxglo, nja),
            from_raw_parts_mut(amat, namat.max(0) as usize),
        );
    }
}

/// Add the Newton-Raphson terms of the default formulation to the matrix
/// values `amat` of `namat` entries; `idxglo` holds `nja` 1-based positions.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_npf_assemble_fn(
    args: *const NpfArgs,
    term: *const f64,
    upstream: *const i32,
    idxglo: *const i32,
    namat: i32,
    amat: *mut f64,
) {
    unsafe {
        let a = &*args;
        let nja = a.nja.max(0) as usize;
        npf(a).assemble_fn(
            from_raw_parts(term, nja),
            from_raw_parts(upstream, nja),
            from_raw_parts(idxglo, nja),
            from_raw_parts_mut(amat, namat.max(0) as usize),
        );
    }
}

/// The arguments of the NPF stage of a GWF model run from Rust: the NPF
/// arguments, whether XT3D or an extension formulation is used (the
/// Fortran then runs the stage), and the default formulation's work arrays.
#[repr(C)]
pub struct NpfStageArgs {
    pub args: NpfArgs,
    pub ext: i32,
    pub cond: *mut f64,
    pub perched: *mut i32,
    pub term: *mut f64,
    pub upstream: *mut i32,
}

/// Run the NPF fill-coefficients stage (default_flow_fc), or its
/// Newton-Raphson terms when `newton` (default_flow_fn), adding the terms
/// to the model right-hand side `rhs` and the matrix values `amat`
/// (`namat` entries). Returns false when the Fortran must run the stage.
///
/// # Safety
/// `hnew` and `rhs` hold the model's nodes and `idxglo` its connections.
pub unsafe fn run_stage(
    s: &NpfStageArgs,
    newton: bool,
    hnew: *const f64,
    rhs: *mut f64,
    idxglo: *const i32,
    namat: i32,
    amat: *mut f64,
) -> bool {
    if s.ext != 0 {
        return false;
    }
    unsafe {
        if newton {
            gwf_npf_fn(&s.args, hnew, rhs, s.term, s.upstream);
            gwf_npf_assemble_fn(&s.args, s.term, s.upstream, idxglo, namat, amat);
        } else {
            gwf_npf_fc(&s.args, hnew, rhs, s.cond, s.perched);
            gwf_npf_assemble_fc(&s.args, s.cond, s.perched, idxglo, namat, amat);
        }
    }
    true
}

/// Run the NPF flow stage (default_flow_cq), adding the flow at each
/// position to `flowja`. Returns false when the Fortran must run the stage.
///
/// # Safety
/// `hnew` holds the model's nodes and `flowja` its connections.
pub unsafe fn run_cq_stage(s: &NpfStageArgs, hnew: *const f64, flowja: *mut f64) -> bool {
    if s.ext != 0 {
        return false;
    }
    unsafe { gwf_npf_cq(&s.args, hnew, flowja) };
    true
}

/// The arguments of the NPF cf stage of a GWF model run from Rust: whether
/// the Fortran runs it (`ext`, with an extension formulation), the
/// Newton-Raphson flag, the wetting and saturation arguments, the model
/// heads `x` the cells are wetted and dried with, the NPF heads `hnew` the
/// saturation is calculated from, and where the wetting and drying events,
/// their number, and an error are stored for the Fortran's messages.
#[repr(C)]
pub struct NpfCfArgs {
    pub ext: i32,
    pub inewton: i32,
    pub wd: WetDryArgs,
    pub cell: CellArgs,
    pub ibound: *mut i32,
    pub x: *mut f64,
    pub hnew: *const f64,
    pub ia: *const i32,
    pub nja: i32,
    pub iformulation: *const i32,
    pub sat: *mut f64,
    pub events: *mut [i32; 2],
    pub nev: *mut i32,
    pub err: *mut WetDryError,
}

/// What running the NPF cf stage from Rust left to the Fortran.
pub enum NpfCf {
    /// The Fortran runs the stage.
    Fortran,
    /// Done, with nothing to report.
    Done,
    /// Done; the Fortran writes the wetting and drying messages or error.
    Messages,
}

/// Run the NPF cf stage (npf_cf): wet and dry the cells, unless
/// Newton-Raphson, then calculate the saturation (default_flow_cf).
///
/// # Safety
/// The arrays hold the sizes given by the arguments.
pub unsafe fn run_cf_stage(s: &NpfCfArgs, kiter: i32) -> NpfCf {
    if s.ext != 0 {
        return NpfCf::Fortran;
    }
    unsafe {
        *s.nev = 0;
        *s.err = WetDryError::default();
        if s.inewton != 1 {
            gwf_npf_wetdry(&s.wd, kiter, s.ibound, s.x, s.events, s.nev, s.err);
        }
        gwf_npf_saturation(&s.cell, s.ia, s.nja, s.iformulation, s.hnew, s.sat);
        if *s.nev > 0 || (*s.err).code != 0 {
            NpfCf::Messages
        } else {
            NpfCf::Done
        }
    }
}

/// What the Fortran NPF object holds for its stage run from Rust: whether
/// XT3D or an extension formulation is used (the Fortran then runs the
/// stage), the default formulation's work arrays, and the connection
/// normals it set up (null when not used).
#[repr(C)]
pub struct NpfObjectArgs {
    pub ext: i32,
    pub cond: *mut f64,
    pub perched: *mut i32,
    pub term: *mut f64,
    pub upstream: *mut i32,
    pub normal_nm: *const [f64; 3],
    pub normal_mn: *const [f64; 3],
}

/// The NPF arguments of the GWF model at memory path `model`, with its
/// connections at memory path `con`, read from the memory store, with the
/// connection normals of the NPF object.
///
/// # Safety
/// The variables of the model, its DIS, connections, and NPF are allocated.
pub unsafe fn npf_args_from_store(
    store: &mut MemoryStore,
    model: &str,
    con: &str,
    o: &NpfObjectArgs,
) -> NpfArgs {
    let npf = format!("{model}/NPF");
    let dis = format!("{model}/DIS");
    unsafe {
        let nodes: i32 = store.scalar(&dis, "NODES");
        // an angle is used when it is given for every cell
        let mut angle = |name: &str| {
            if store.len_of(&npf, name) >= nodes.max(0) as usize {
                store.data_of(&npf, name) as *const f64
            } else {
                std::ptr::null()
            }
        };
        let angle1 = angle("ANGLE1");
        let angle2 = angle("ANGLE2");
        let angle3 = angle("ANGLE3");
        // the mask is the connections when it is not allocated
        let mut mask = store.data_of(con, "MASK") as *const i32;
        if mask.is_null() {
            mask = store.data_of(con, "JA") as *const i32;
        }
        NpfArgs {
            nodes,
            nja: store.scalar(con, "NJA"),
            njas: store.scalar(con, "NJAS"),
            inewton: store.scalar(&npf, "INEWTON"),
            ivarcv: store.scalar(&npf, "IVARCV"),
            idewatcv: store.scalar(&npf, "IDEWATCV"),
            iperched: store.scalar(&npf, "IPERCHED"),
            ihighcellsat: store.scalar(&npf, "IHIGHCELLSAT"),
            icellavg: store.scalar(&npf, "ICELLAVG"),
            iavgkeff: store.scalar(&npf, "IAVGKEFF"),
            ik22: store.scalar(&npf, "IK22"),
            iangle1: store.scalar(&npf, "IANGLE1"),
            iangle2: store.scalar(&npf, "IANGLE2"),
            iangle3: store.scalar(&npf, "IANGLE3"),
            satomega: store.scalar(&npf, "SATOMEGA"),
            ibound: store.data_of(model, "IBOUND") as *const i32,
            icelltype: store.data_of(&npf, "ICELLTYPE") as *const i32,
            k11: store.data_of(&npf, "K11") as *const f64,
            k22: store.data_of(&npf, "K22") as *const f64,
            k33: store.data_of(&npf, "K33") as *const f64,
            angle1,
            angle2,
            angle3,
            sat: store.data_of(&npf, "SAT") as *const f64,
            top: store.data_of(&dis, "TOP") as *const f64,
            bot: store.data_of(&dis, "BOT") as *const f64,
            ia: store.data_of(con, "IA") as *const i32,
            ja: store.data_of(con, "JA") as *const i32,
            jas: store.data_of(con, "JAS") as *const i32,
            isym: store.data_of(con, "ISYM") as *const i32,
            mask,
            iformulation: store.data_of(&npf, "IFORM") as *const i32,
            ihc: store.data_of(con, "IHC") as *const i32,
            condsat: store.data_of(&npf, "CONDSAT") as *const f64,
            cl1: store.data_of(con, "CL1") as *const f64,
            cl2: store.data_of(con, "CL2") as *const f64,
            hwva: store.data_of(con, "HWVA") as *const f64,
            normal_nm: o.normal_nm,
            normal_mn: o.normal_mn,
        }
    }
}

/// The NPF stage arguments of the GWF model at memory path `model`, with
/// its connections at memory path `con`.
///
/// # Safety
/// As for [`npf_args_from_store`].
pub unsafe fn stage_args_from_store(
    store: &mut MemoryStore,
    model: &str,
    con: &str,
    o: &NpfObjectArgs,
) -> NpfStageArgs {
    NpfStageArgs {
        args: unsafe { npf_args_from_store(store, model, con, o) },
        ext: o.ext,
        cond: o.cond,
        perched: o.perched,
        term: o.term,
        upstream: o.upstream,
    }
}
