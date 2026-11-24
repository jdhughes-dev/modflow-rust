//! C entry points for GwfVscModule.
//!
//! # Safety
//! VscArgs describes the relation: `ivisc`, `dviscdc`, and `cviscref` hold
//! `nspecies` values. Cell arrays hold `nodes` values. BndArgs describes the
//! boundaries of a package: `nodelist` holds `nbound` values, `auxvar`
//! `naux` for each, and `locconc` `nspecies`; the ratios passed with it hold
//! `nbound` values (two for each for `viscratios`).

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]
#![allow(clippy::too_many_arguments)]

use super::{
    Bounds, Conductivities, Relation, Species, ad_adv, ad_standard, connection_ratio, update_k,
};
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::model::model_utilities::discretization_base::ffi::size;

/// The viscosity relation, as the Fortran passes it.
#[repr(C)]
pub struct VscArgs {
    nspecies: i32,
    viscref: f64,
    a2: f64,
    a3: f64,
    a4: f64,
    ivisc: *const i32,
    dviscdc: *const f64,
    cviscref: *const f64,
}

unsafe fn relation(a: &VscArgs) -> (Relation, Vec<Species>) {
    let ns = size(a.nspecies);
    let rel = Relation {
        viscref: a.viscref,
        a2: a.a2,
        a3: a.a3,
        a4: a.a4,
    };
    let species = unsafe {
        let (iv, d, c) = (
            values(a.ivisc, ns),
            values(a.dviscdc, ns),
            values(a.cviscref, ns),
        );
        (0..ns)
            .map(|i| Species {
                ivisc: iv[i],
                dviscdc: d[i],
                cviscref: c[i],
            })
            .collect()
    };
    (rel, species)
}

/// Add the effect of species `ispecies` (1-based) to the viscosity of each
/// cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn vsc_rs_add_species(
    args: *const VscArgs,
    ispecies: i32,
    nodes: i32,
    conc: *const f64,
    icbund: *const i32,
    visc: *mut f64,
) {
    let n = size(nodes);
    unsafe {
        let (rel, species) = relation(&*args);
        let s = &species[ispecies as usize - 1];
        rel.add_species(s, values(conc, n), values(icbund, n), values_mut(visc, n));
    }
}

/// Viscosity ratio of the flow between cells n and m (1-based).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn vsc_rs_connection_ratio(
    viscref: f64,
    nodes: i32,
    visc: *const f64,
    n: i32,
    m: i32,
    hn: f64,
    hm: f64,
) -> f64 {
    let v = unsafe { values(visc, size(nodes)) };
    connection_ratio(viscref, v, n as usize - 1, m as usize - 1, hn, hm)
}

/// Scale the conductivities of each cell by its viscosity ratio.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn vsc_rs_update_k(
    viscref: f64,
    nodes: i32,
    visc: *const f64,
    k11input: *const f64,
    k22input: *const f64,
    k33input: *const f64,
    k11: *mut f64,
    k22: *mut f64,
    k33: *mut f64,
    nodekchange: *mut i32,
) {
    let n = size(nodes);
    unsafe {
        update_k(
            viscref,
            values(visc, n),
            Conductivities {
                k11input: values(k11input, n),
                k22input: values(k22input, n),
                k33input: values(k33input, n),
                k11: values_mut(k11, n),
                k22: values_mut(k22, n),
                k33: values_mut(k33, n),
                nodekchange: values_mut(nodekchange, n),
            },
        );
    }
}

/// Boundaries of a package, as the Fortran passes them.
#[repr(C)]
pub struct BndArgs {
    nodes: i32,
    nbound: i32,
    naux: i32,
    locvisc: i32,
    nodelist: *const i32,
    ibound: *const i32,
    auxvar: *const f64,
    locconc: *const i32,
}

unsafe fn bounds(a: &BndArgs, nspecies: usize) -> Bounds<'_> {
    let (nb, naux) = (size(a.nbound), size(a.naux));
    unsafe {
        Bounds {
            nodelist: values(a.nodelist, nb),
            ibound: values(a.ibound, size(a.nodes)),
            auxvar: values(a.auxvar, naux * nb),
            naux,
            locvisc: size(a.locvisc),
            locconc: values(a.locconc, nspecies),
        }
    }
}

/// Viscosity ratio of each GHB, DRN, or RIV boundary.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn vsc_rs_ad_standard(
    args: *const VscArgs,
    bnd: *const BndArgs,
    viscratio: *mut f64,
) {
    unsafe {
        let (rel, species) = relation(&*args);
        let b = bounds(&*bnd, species.len());
        ad_standard(&rel, &species, &b, values_mut(viscratio, b.nodelist.len()));
    }
}

/// Viscosity ratios of each LAK, SFR, or MAW boundary and of its cell.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn vsc_rs_ad_adv(
    args: *const VscArgs,
    bnd: *const BndArgs,
    visc: *const f64,
    viscratios: *mut [f64; 2],
) {
    unsafe {
        let (rel, species) = relation(&*args);
        let b = bounds(&*bnd, species.len());
        let visc = values(visc, b.ibound.len());
        ad_adv(
            &rel,
            &species,
            visc,
            &b,
            values_mut(viscratios, b.nodelist.len()),
        );
    }
}
