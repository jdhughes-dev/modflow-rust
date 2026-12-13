//! C entry points for WelModule.
//!
//! # Safety
//! Boundary arrays hold `nbound` values and cell arrays and the model
//! right-hand side `nodes` values, as described by BoundaryArgs.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::c_char;

use super::{Wells, cf, check, fn_};
use crate::model::model_utilities::boundary_package::ffi::{
    BoundaryArgs, boundaries, sizes, values, values_mut,
};
use crate::model::model_utilities::boundary_package_ext::ffi::{input_values, package_view, text};
use crate::utilities::memory::memory_manager::MemoryStore;
use crate::utilities::memory::memory_manager::ffi::with_store;

/// Well rates and reduction options, as the Fortran passes them. The cell
/// type is null when withdrawals are not reduced.
#[repr(C)]
pub struct WellArgs {
    iflowred: i32,
    iflowredlen: i32,
    iafrauxcol: i32,
    flowred: f64,
    q: *const f64,
    icelltype: *const i32,
    top: *const f64,
    bot: *const f64,
}

/// The well arguments of the WEL package at memory path `pkg`, with its
/// input context at memory path `input`, of the GWF model at memory path
/// `model`, read from the memory store (wel_args).
///
/// # Safety
/// The variables of the package, its input context, and the model's DIS
/// are allocated.
pub unsafe fn well_args_from_store(
    store: &mut MemoryStore,
    model: &str,
    pkg: &str,
    input: &str,
) -> WellArgs {
    let dis = format!("{model}/DIS");
    unsafe {
        WellArgs {
            iflowred: store.scalar(pkg, "IFLOWRED"),
            iflowredlen: store.scalar(pkg, "IFLOWREDLEN"),
            iafrauxcol: store.scalar(pkg, "IAFRAUXCOL"),
            flowred: store.scalar(pkg, "FLOWRED"),
            q: store.data_of(input, "Q") as *const f64,
            icelltype: store.data_of(&format!("{model}/NPF"), "ICELLTYPE") as *const i32,
            top: store.data_of(&dis, "TOP") as *const f64,
            bot: store.data_of(&dis, "BOT") as *const f64,
        }
    }
}

/// Well arguments as slices.
unsafe fn wells<'a>(w: &'a WellArgs, nb: usize, n: usize) -> Wells<'a> {
    unsafe {
        Wells {
            q: values(w.q, nb),
            iflowred: w.iflowred,
            flowred: w.flowred,
            iflowredlen: w.iflowredlen,
            iafrauxcol: w.iafrauxcol,
            icelltype: values(w.icelltype, n),
            top: values(w.top, n),
            bot: values(w.bot, n),
        }
    }
}

/// Right-hand side term of each well.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_wel_cf(
    args: *const BoundaryArgs,
    wargs: *const WellArgs,
    hcof: *mut f64,
    rhs: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nb, n) = sizes(a);
        let w = wells(&*wargs, nb, n);
        cf(
            &boundaries(a),
            &w,
            values_mut(hcof, nb),
            values_mut(rhs, nb),
        );
    }
}

/// Newton-Raphson terms of each reduced withdrawal: update the model `rhs`
/// and return the diagonal term of each well in `amat`.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn gwf_wel_fn(
    args: *const BoundaryArgs,
    wargs: *const WellArgs,
    wrhs: *const f64,
    rhs: *mut f64,
    amat: *mut f64,
) {
    unsafe {
        let a = &*args;
        let (nb, n) = sizes(a);
        let w = wells(&*wargs, nb, n);
        fn_(
            &boundaries(a),
            &w,
            values(wrhs, nb),
            values_mut(rhs, n),
            values_mut(amat, nb),
        );
    }
}

/// Check the wells of the WEL package at memory path `pkg`, with its input
/// at memory path `input`, in the grid at memory path `dis` with the cell
/// types at memory path `ict` (wel_ck): write the problem of each well to
/// `flags` (the `CK_` flags of gwf_wel). `provider` is 1 when a
/// flow-reduction provider reduces the withdrawals.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wel_rs_ck(
    dis: *const c_char,
    ict: *const c_char,
    pkg: *const c_char,
    input: *const c_char,
    provider: i32,
    flags: *mut i32,
) {
    let (dis, ict, pkg, input) = unsafe { (text(dis), text(ict), text(pkg), text(input)) };
    with_store(|store| unsafe {
        let v = package_view(store, &dis, &ict, &pkg, &input);
        let nb = v.b.nbound();
        let w = Wells {
            q: input_values(store, &input, "Q", nb),
            iflowred: store.scalar(&pkg, "IFLOWRED"),
            flowred: store.scalar(&pkg, "FLOWRED"),
            iflowredlen: store.scalar(&pkg, "IFLOWREDLEN"),
            iafrauxcol: store.scalar(&pkg, "IAFRAUXCOL"),
            icelltype: v.icelltype,
            top: v.top,
            bot: v.bot,
        };
        check(&v.b, &w, provider != 0, values_mut(flags, nb));
    })
}
