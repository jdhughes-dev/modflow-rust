//! C entry points for BndExtModule.
//!
//! # Safety
//! The memory paths are null-terminated; the status and user node arrays
//! hold a value for each boundary.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use std::ffi::{CStr, c_char};

use super::{cellid_to_nlist, nodeu_to_nlist};
use crate::model::model_utilities::boundary_package::Boundaries;
use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
use crate::utilities::memory::memory_manager::MemoryStore;
use crate::utilities::memory::memory_manager::ffi::with_store;

/// A string the Fortran passes, null-terminated.
pub unsafe fn text(p: *const c_char) -> String {
    unsafe { CStr::from_ptr(p) }
        .to_str()
        .unwrap_or("")
        .to_string()
}

/// Read the boundaries of the stress period from the input of the
/// list-based boundary package at memory path `pkg` (bndext_rp): the number of boundaries and
/// their node list in the grid at memory path `dis`, from the cell ids or,
/// with `readarraygrid`, the user node numbers in its input at memory path
/// `input`. Writes the user node and status of each boundary
/// (boundary_package_ext); returns 1, or 0 when the input has no data for
/// this stress period.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn bnd_rs_rp(
    dis: *const c_char,
    pkg: *const c_char,
    input: *const c_char,
    readarraygrid: i32,
    nodeu: *mut i32,
    status: *mut i32,
) -> i32 {
    let (dis, pkg, input) = unsafe { (text(dis), text(pkg), text(input)) };
    with_store(|store| unsafe {
        read_period(store, &dis, &pkg, &input, readarraygrid, nodeu, status)
    })
}

unsafe fn read_period(
    store: &mut MemoryStore,
    dis: &str,
    pkg: &str,
    input: &str,
    readarraygrid: i32,
    nodeu: *mut i32,
    status: *mut i32,
) -> i32 {
    unsafe {
        let kper: i32 = store.scalar("TDIS", "KPER");
        let iper: i32 = store.scalar(input, "IPER");
        if iper != kper {
            return 0;
        }
        // the number of boundaries this stress period, when the input has it
        let nb_input = store.data_of(input, "NBOUND") as *const i32;
        if !nb_input.is_null() {
            *(store.data_of(pkg, "NBOUND") as *mut i32) = *nb_input;
        }
        let nb = store.scalar::<i32>(pkg, "NBOUND").max(0) as usize;
        let nodes: i32 = store.scalar(dis, "NODES");
        let nodesuser: i32 = store.scalar(dis, "NODESUSER");
        let nodereduced = if nodes < nodesuser {
            values(
                store.data_of(dis, "NODEREDUCED") as *const i32,
                nodesuser as usize,
            )
        } else {
            &[]
        };
        let nodelist = values_mut(store.data_of(pkg, "NODELIST") as *mut i32, nb);
        let nodeu = values_mut(nodeu, nb);
        let status = values_mut(status, nb);
        if readarraygrid != 0 {
            let nodeulist = values(store.data_of(input, "NODEULIST") as *const i32, nb);
            nodeu.copy_from_slice(nodeulist);
            nodeu_to_nlist(nodeulist, nodereduced, nodelist, status);
        } else {
            let ndim = store.scalar::<i32>(dis, "NDIM").max(0) as usize;
            let mshape = values(store.data_of(dis, "MSHAPE") as *const i32, ndim);
            let cellid = values(store.data_of(input, "CELLID") as *const i32, ndim * nb);
            cellid_to_nlist(cellid, mshape, nodereduced, nodelist, nodeu, status);
        }
        1
    }
}

/// A list-based boundary package as its checks read it from the memory
/// store: its boundaries (without the model heads), and the cell tops,
/// bottoms, and types of its grid.
pub struct PackageView<'a> {
    pub b: Boundaries<'a>,
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub icelltype: &'a [i32],
}

/// The package at memory path `pkg` with its input context at memory path
/// `input`, in the grid at memory path `dis` with the cell types at memory
/// path `ict`.
///
/// # Safety
/// The variables of the package, its input context, and the grid are
/// allocated and outlive the view.
pub unsafe fn package_view<'a>(
    store: &mut MemoryStore,
    dis: &str,
    ict: &str,
    pkg: &str,
    input: &str,
) -> PackageView<'a> {
    unsafe {
        let nb = store.scalar::<i32>(pkg, "NBOUND").max(0) as usize;
        let naux = store.scalar::<i32>(pkg, "NAUX").max(0) as usize;
        let nodes = store.scalar::<i32>(dis, "NODES").max(0) as usize;
        PackageView {
            b: Boundaries {
                nodelist: values(store.data_of(pkg, "NODELIST") as *const i32, nb),
                ibound: &[],
                xnew: &[],
                naux,
                iauxmultcol: store.scalar(pkg, "IAUXMULTCOL"),
                auxvar: values(store.data_of(input, "AUXVAR") as *const f64, naux * nb),
                viscratio: &[],
            },
            top: values(store.data_of(dis, "TOP") as *const f64, nodes),
            bot: values(store.data_of(dis, "BOT") as *const f64, nodes),
            icelltype: values(store.data_of(ict, "ICELLTYPE") as *const i32, nodes),
        }
    }
}

/// The value of each boundary of a package in the array `name` of its
/// input context at memory path `input`.
///
/// # Safety
/// The array holds a value for each boundary and outlives the slice.
pub unsafe fn input_values<'a>(
    store: &mut MemoryStore,
    input: &str,
    name: &str,
    nb: usize,
) -> &'a [f64] {
    unsafe { values(store.data_of(input, name) as *const f64, nb) }
}
