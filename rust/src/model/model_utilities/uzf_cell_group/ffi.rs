//! C entry points for UzfCellGroupModule. Cell numbers are 1-based.

use super::{CellGroup, Store, WaveStore};
use crate::model::model_utilities::boundary_package::ffi::values_mut;
use crate::model::model_utilities::discretization_base::ffi::size;

/// The arrays of a UzfCellGroupType.
#[repr(C)]
pub struct UzfCellArgs {
    pub ncells: i32,
    nwaves_max: i32,
    itmuni: i32,
    ntrailwaves: *mut i32,
    wave_depth: *mut f64,
    wave_theta: *mut f64,
    wave_flux: *mut f64,
    wave_speed: *mut f64,
    nwaves: *mut i32,
    theta_res: *mut f64,
    theta_sat: *mut f64,
    theta_init: *mut f64,
    bc_eps: *mut f64,
    vks: *mut f64,
    celtop: *mut f64,
    celbot: *mut f64,
    landtop: *mut f64,
    surfdep: *mut f64,
    cellarea: *mut f64,
    uzfarea: *mut f64,
    landflag: *mut i32,
    cell_below: *mut i32,
    water_table: *mut f64,
    water_table_old: *mut f64,
    finf_spec: *mut f64,
    finf: *mut f64,
    finf_rej: *mut f64,
    surf_infil: *mut f64,
    surf_infil_below: *mut f64,
    surf_seep: *mut f64,
    flux_to_wt: *mut f64,
    pet: *mut f64,
    pet_max: *mut f64,
    gw_pet: *mut f64,
    gwet: *mut f64,
    et_uz: *mut f64,
    ext_depth: *mut f64,
    ext_depth_uz: *mut f64,
    theta_ext: *mut f64,
    air_entry: *mut f64,
    root_pot: *mut f64,
    root_act: *mut f64,
    wavsav_depth: *mut f64,
    wavsav_theta: *mut f64,
    wavsav_flux: *mut f64,
    wavsav_speed: *mut f64,
    wavsav_nwaves: *mut i32,
    etsav_depth: *mut f64,
    etsav_theta: *mut f64,
    etsav_flux: *mut f64,
    etsav_speed: *mut f64,
    etsav_nwaves: *mut i32,
    overtake_time: *mut f64,
    wave_merges: *mut i32,
}

/// The cell group of the arguments.
///
/// # Safety
/// Each pointer is to an array of its size in the Fortran type.
pub unsafe fn cells(a: &UzfCellArgs) -> CellGroup<'_> {
    let n = size(a.ncells);
    let nw = size(a.nwaves_max);
    unsafe {
        CellGroup {
            nwaves_max: nw,
            ntrailwaves: &mut *a.ntrailwaves,
            itmuni: a.itmuni,
            wave_depth: values_mut(a.wave_depth, nw * n),
            wave_theta: values_mut(a.wave_theta, nw * n),
            wave_flux: values_mut(a.wave_flux, nw * n),
            wave_speed: values_mut(a.wave_speed, nw * n),
            nwaves: values_mut(a.nwaves, n),
            theta_res: values_mut(a.theta_res, n),
            theta_sat: values_mut(a.theta_sat, n),
            theta_init: values_mut(a.theta_init, n),
            bc_eps: values_mut(a.bc_eps, n),
            vks: values_mut(a.vks, n),
            celtop: values_mut(a.celtop, n),
            celbot: values_mut(a.celbot, n),
            landtop: values_mut(a.landtop, n),
            surfdep: values_mut(a.surfdep, n),
            cellarea: values_mut(a.cellarea, n),
            uzfarea: values_mut(a.uzfarea, n),
            landflag: values_mut(a.landflag, n),
            cell_below: values_mut(a.cell_below, n),
            water_table: values_mut(a.water_table, n),
            water_table_old: values_mut(a.water_table_old, n),
            finf_spec: values_mut(a.finf_spec, n),
            finf: values_mut(a.finf, n),
            finf_rej: values_mut(a.finf_rej, n),
            surf_infil: values_mut(a.surf_infil, n),
            surf_infil_below: values_mut(a.surf_infil_below, n),
            surf_seep: values_mut(a.surf_seep, n),
            flux_to_wt: values_mut(a.flux_to_wt, n),
            pet: values_mut(a.pet, n),
            pet_max: values_mut(a.pet_max, n),
            gw_pet: values_mut(a.gw_pet, n),
            gwet: values_mut(a.gwet, n),
            et_uz: values_mut(a.et_uz, n),
            ext_depth: values_mut(a.ext_depth, n),
            ext_depth_uz: values_mut(a.ext_depth_uz, n),
            theta_ext: values_mut(a.theta_ext, n),
            air_entry: values_mut(a.air_entry, n),
            root_pot: values_mut(a.root_pot, n),
            root_act: values_mut(a.root_act, n),
            wavsav: WaveStore {
                depth: values_mut(a.wavsav_depth, nw),
                theta: values_mut(a.wavsav_theta, nw),
                flux: values_mut(a.wavsav_flux, nw),
                speed: values_mut(a.wavsav_speed, nw),
                nwaves: &mut *a.wavsav_nwaves,
            },
            etsav: WaveStore {
                depth: values_mut(a.etsav_depth, nw),
                theta: values_mut(a.etsav_theta, nw),
                flux: values_mut(a.etsav_flux, nw),
                speed: values_mut(a.etsav_speed, nw),
                nwaves: &mut *a.etsav_nwaves,
            },
            overtake_time: values_mut(a.overtake_time, nw),
            wave_merges: values_mut(a.wave_merges, nw),
        }
    }
}

/// 0-based cell of a 1-based cell number.
fn cell(icell: i32) -> usize {
    icell as usize - 1
}

/// 0-based cell of a 1-based cell number, or None for 0.
fn below(jbelow: i32) -> Option<usize> {
    (jbelow > 0).then(|| jbelow as usize - 1)
}

/// Set the properties of a cell.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn uzf_cell_rs_setdata(
    a: &UzfCellArgs,
    icell: i32,
    area: f64,
    top: f64,
    bot: f64,
    surfdep: f64,
    vks: f64,
    thtr: f64,
    thts: f64,
    thti: f64,
    eps: f64,
    ntrail: i32,
    landflag: i32,
    ivertcon: i32,
) {
    let mut g = unsafe { cells(a) };
    g.setdata(
        cell(icell),
        area,
        top,
        bot,
        surfdep,
        vks,
        thtr,
        thts,
        thti,
        eps,
        ntrail,
        landflag,
        ivertcon,
    );
}

/// Set the water table of a cell from the head.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_sethead(a: &UzfCellArgs, icell: i32, hgwf: f64) {
    unsafe { cells(a) }.sethead(cell(icell), hgwf);
}

/// Set the infiltration rate of a cell.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_setdatafinf(a: &UzfCellArgs, icell: i32, finf: f64) {
    unsafe { cells(a) }.setdatafinf(cell(icell), finf);
}

/// Scale the area of a cell.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_setdatauzfarea(a: &UzfCellArgs, icell: i32, areamult: f64) {
    unsafe { cells(a) }.setdatauzfarea(cell(icell), areamult);
}

/// Set the potential evapotranspiration and extinction depth of a cell.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_setdataet(
    a: &UzfCellArgs,
    icell: i32,
    jbelow: i32,
    pet: f64,
    extdp: f64,
) {
    unsafe { cells(a) }.setdataet(cell(icell), below(jbelow), pet, extdp);
}

/// Set the extinction water content of a cell.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_setdataetwc(
    a: &UzfCellArgs,
    icell: i32,
    jbelow: i32,
    extwc: f64,
) {
    unsafe { cells(a) }.setdataetwc(cell(icell), below(jbelow), extwc);
}

/// Set the air entry and root potentials and root activity of a cell.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_setdataetha(
    a: &UzfCellArgs,
    icell: i32,
    jbelow: i32,
    ha: f64,
    hroot: f64,
    rootact: f64,
) {
    unsafe { cells(a) }.setdataetha(cell(icell), below(jbelow), ha, hroot, rootact);
}

/// Start a new time step for a cell.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_advance(a: &UzfCellArgs, icell: i32) {
    unsafe { cells(a) }.advance(cell(icell));
}

/// Route infiltration through a cell; `ierr` is set to 1 if it needs
/// more waves than allowed.
///
/// # Safety
/// See [`cells`]; the outputs are single values.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn uzf_cell_rs_solve(
    a: &UzfCellArgs,
    icell: i32,
    ietflag: i32,
    issflag: i32,
    iseepflag: i32,
    hgwf: f64,
    qfrommvr: f64,
    reset_state: i32,
    delt: f64,
    totfluxtot: &mut f64,
    ierr: &mut i32,
    trhs: &mut f64,
    thcof: &mut f64,
    deriv: &mut f64,
    watercontent: &mut f64,
) {
    let mut g = unsafe { cells(a) };
    *totfluxtot = 0.0;
    let r = g.solve(
        cell(icell),
        ietflag,
        issflag,
        iseepflag,
        hgwf,
        qfrommvr,
        reset_state != 0,
        delt,
    );
    match r {
        Some(t) => {
            *totfluxtot = t.totfluxtot;
            *trhs = t.trhs;
            *thcof = t.thcof;
            *deriv = t.deriv;
            *watercontent = t.watercontent;
        }
        None => *ierr = 1,
    }
}

/// Start a cell with one wave.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_setwaves(a: &UzfCellArgs, icell: i32) {
    unsafe { cells(a) }.setwaves(cell(icell));
}

/// Water content at a depth below the top of a cell.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_water_content_at_depth(
    a: &UzfCellArgs,
    icell: i32,
    depth: f64,
) -> f64 {
    unsafe { cells(a) }.get_water_content_at_depth(cell(icell), depth)
}

/// Average water content of the unsaturated part of a cell.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_wcnew(a: &UzfCellArgs, icell: i32) -> f64 {
    unsafe { cells(a) }.get_wcnew(cell(icell))
}

/// Potential evapotranspiration left for the water table.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_setgwpet(a: &UzfCellArgs, icell: i32, delt: f64) {
    unsafe { cells(a) }.setgwpet(cell(icell), delt);
}

/// Potential evapotranspiration left for the cell below.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_setbelowpet(
    a: &UzfCellArgs,
    icell: i32,
    jbelow: i32,
    delt: f64,
) {
    unsafe { cells(a) }.setbelowpet(cell(icell), cell(jbelow), delt);
}

/// Evapotranspiration from the water table and its terms.
///
/// # Safety
/// See [`cells`]; the outputs are single values.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_simgwet(
    a: &UzfCellArgs,
    igwetflag: i32,
    icell: i32,
    hgwf: f64,
    trhs: &mut f64,
    thcof: &mut f64,
    det: &mut f64,
) {
    unsafe { cells(a) }.simgwet(igwetflag, cell(icell), hgwf, trhs, thcof, det);
}

/// Copy wave j + shft to wave j of a cell for j from strt to stp by cntr.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_shift_waves(
    a: &UzfCellArgs,
    icell: i32,
    shft: i32,
    strt: i32,
    stp: i32,
    cntr: i32,
) {
    unsafe { cells(a) }.shift_waves(
        cell(icell),
        shft as isize,
        strt as usize,
        stp as usize,
        cntr as isize,
    );
}

/// Save the waves of a cell in the wavsav arrays of the arguments.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_store_waves(a: &UzfCellArgs, icell: i32) {
    unsafe { cells(a) }.store_waves(cell(icell), Store::Solve);
}

/// Restore the waves of a cell from the wavsav arrays of the arguments.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_load_waves(a: &UzfCellArgs, icell: i32) {
    unsafe { cells(a) }.load_waves(cell(icell), Store::Solve);
}

/// Water stored in a cell above depth d1, which is limited to the depth of
/// the first wave.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_unsat_stor(a: &UzfCellArgs, icell: i32, d1: &mut f64) -> f64 {
    unsafe { cells(a) }.unsat_stor(cell(icell), d1)
}

/// Add trailing waves to a cell; `ierr` is set to 1 if it needs more waves
/// than allowed.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_trailwav(a: &UzfCellArgs, icell: i32, ierr: &mut i32) {
    if unsafe { cells(a) }.trailwav(cell(icell)).is_err() {
        *ierr = 1;
    }
}

/// Capillary pressure head of a cell at water content tho.
///
/// # Safety
/// See [`cells`].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn uzf_cell_rs_caph(a: &UzfCellArgs, icell: i32, tho: f64) -> f64 {
    unsafe { cells(a) }.caph(cell(icell), tho)
}
