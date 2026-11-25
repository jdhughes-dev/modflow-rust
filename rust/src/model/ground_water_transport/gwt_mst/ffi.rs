//! C entry points for GwtMstModule.
//!
//! # Safety
//! MstArgs gives each array with its length: the grid and cell arrays hold
//! `nodes` values (`ia` one more), and the decay, sorption, and storage
//! arrays the lengths that follow them, which are zero for a null pointer.
//! `cold`, `cnew`, and `rhs` hold `nodes` values, `flowja` the flows of the
//! model, and the matrix additions `nadd` values.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

use super::{Fmi, MatrixAdds, Mst, Rates};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;
use crate::model::transport_model::isotherm::Isotherm;

#[repr(C)]
pub struct MstArgs {
    nodes: i32,
    idcy: i32,
    isrb: i32,
    igwfstrgss: i32,
    igwfstrgsy: i32,
    ndecay: i32,
    nsrb: i32,
    nsp2: i32,
    ndcys: i32,
    ndsorbed: i32,
    nstrgss: i32,
    nstrgsy: i32,
    delt: f64,
    area: *const f64,
    top: *const f64,
    bot: *const f64,
    ia: *const i32,
    ibound: *const i32,
    gwfsat: *const f64,
    satold: *const f64,
    gwfstrgss: *const f64,
    gwfstrgsy: *const f64,
    thetam: *const f64,
    volfracim: *const f64,
    bulk_density: *const f64,
    distcoef: *const f64,
    sp2: *const f64,
    decay: *const f64,
    decay_sorbed: *const f64,
    decaylast: *mut f64,
    decayslast: *mut f64,
    ratesto: *mut f64,
    ratedcy: *mut f64,
    ratesrb: *mut f64,
    ratedcys: *mut f64,
    csrb: *mut f64,
}

unsafe fn mst(a: &MstArgs) -> Mst<'_> {
    let nodes = size(a.nodes);
    unsafe {
        Mst {
            nodes,
            area: values(a.area, nodes),
            top: values(a.top, nodes),
            bot: values(a.bot, nodes),
            ia: values(a.ia, nodes + 1),
            ibound: values(a.ibound, nodes),
            fmi: Fmi {
                gwfsat: values(a.gwfsat, nodes),
                satold: values(a.satold, nodes),
                igwfstrgss: a.igwfstrgss,
                igwfstrgsy: a.igwfstrgsy,
                gwfstrgss: values(a.gwfstrgss, size(a.nstrgss)),
                gwfstrgsy: values(a.gwfstrgsy, size(a.nstrgsy)),
            },
            idcy: a.idcy,
            thetam: values(a.thetam, nodes),
            volfracim: values(a.volfracim, nodes),
            bulk_density: values(a.bulk_density, size(a.nsrb)),
            isotherm: Isotherm {
                isrb: a.isrb,
                distcoef: values(a.distcoef, size(a.nsrb)),
                sp2: values(a.sp2, size(a.nsp2)),
            },
            decay: values(a.decay, size(a.ndecay)),
            decay_sorbed: values(a.decay_sorbed, size(a.ndsorbed)),
            delt: a.delt,
        }
    }
}

/// Storage, decay, and sorption terms: add to `rhs` and return the number
/// of diagonal additions.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwt_mst_rs_fc(
    a: *const MstArgs,
    cold: *const f64,
    cnew: *const f64,
    kiter: i32,
    rhs: *mut f64,
    ipos: *mut i32,
    value: *mut f64,
    nadd: i32,
) -> i32 {
    unsafe {
        let a = &*a;
        let m = mst(a);
        let nodes = m.nodes;
        let mut adds = MatrixAdds {
            ipos: values_mut(ipos, size(nadd)),
            value: values_mut(value, size(nadd)),
            count: 0,
        };
        m.fc(
            values(cold, nodes),
            values(cnew, nodes),
            kiter,
            values_mut(a.decaylast, size(a.ndecay)),
            values_mut(a.decayslast, size(a.ndcys)),
            values_mut(rhs, nodes),
            &mut adds,
        );
        adds.count as i32
    }
}

/// Storage, decay, and sorption rates added to `flowja`, and the sorbed
/// concentration.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwt_mst_rs_cq(
    a: *const MstArgs,
    cnew: *const f64,
    cold: *const f64,
    flowja: *mut f64,
    nja: i32,
) {
    unsafe {
        let a = &*a;
        let m = mst(a);
        let nodes = m.nodes;
        let mut r = Rates {
            sto: values_mut(a.ratesto, nodes),
            dcy: values_mut(a.ratedcy, size(a.ndecay)),
            srb: values_mut(a.ratesrb, size(a.nsrb)),
            dcys: values_mut(a.ratedcys, size(a.ndcys)),
        };
        m.cq(
            values(cnew, nodes),
            values(cold, nodes),
            values(a.decaylast, size(a.ndecay)),
            values(a.decayslast, size(a.ndcys)),
            values_mut(flowja, size(nja)),
            &mut r,
            values_mut(a.csrb, size(a.nsrb)),
        );
    }
}
