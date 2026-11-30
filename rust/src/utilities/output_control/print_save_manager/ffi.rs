//! C entry points for PrintSaveManagerModule.
//!
//! # Safety
//! A handle comes from `psm_rs_new` and is freed by `psm_rs_destroy`; each
//! string is `len` bytes and `msg` holds `lmsg` bytes.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::PrintSaveManager;

/// Fortran routine that writes `len` characters of `line` to unit `iout`.
pub type WriteLine = extern "C" fn(iout: i32, line: *const u8, len: i32);

unsafe fn text<'a>(s: *const u8, len: i32) -> &'a [u8] {
    if s.is_null() || len <= 0 {
        &[]
    } else {
        unsafe { std::slice::from_raw_parts(s, len as usize) }
    }
}

/// Write the listing lines to `iout` if it is positive and return 0, or
/// copy the error message into `msg`, blank-padded, and return 1.
unsafe fn report(
    r: Result<Vec<String>, String>,
    iout: i32,
    write: WriteLine,
    msg: *mut u8,
    lmsg: i32,
) -> i32 {
    match r {
        Ok(lines) => {
            if iout > 0 {
                for l in lines {
                    write(iout, l.as_ptr(), l.len() as i32);
                }
            }
            0
        }
        Err(e) => {
            if !msg.is_null() && lmsg > 0 {
                let m = unsafe { std::slice::from_raw_parts_mut(msg, lmsg as usize) };
                m.fill(b' ');
                let n = e.len().min(m.len());
                m[..n].copy_from_slice(&e.as_bytes()[..n]);
            }
            1
        }
    }
}

/// A print/save manager selecting no steps.
#[unsafe(no_mangle)]
pub extern "C" fn psm_rs_new() -> *mut PrintSaveManager {
    Box::into_raw(Box::default())
}

/// Free a print/save manager.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn psm_rs_destroy(h: *mut PrintSaveManager) {
    unsafe { drop(Box::from_raw(h)) }
}

/// Select no steps.
#[unsafe(no_mangle)]
pub extern "C" fn psm_rs_init(h: &mut PrintSaveManager) {
    *h = PrintSaveManager::default();
}

/// Add a PRINT or SAVE setting (see `PrintSaveManager::read`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn psm_rs_read(
    h: &mut PrintSaveManager,
    line: *const u8,
    len: i32,
    iout: i32,
    write: WriteLine,
    msg: *mut u8,
    lmsg: i32,
) -> i32 {
    unsafe {
        let r = h.read(text(line, len));
        report(r, iout, write, msg, lmsg)
    }
}

/// Add a setting for an action (see `PrintSaveManager::set`).
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn psm_rs_set(
    h: &mut PrintSaveManager,
    action: *const u8,
    laction: i32,
    setting: *const u8,
    lsetting: i32,
    iout: i32,
    write: WriteLine,
    msg: *mut u8,
    lmsg: i32,
) -> i32 {
    unsafe {
        let r = h.set(text(action, laction), text(setting, lsetting));
        report(r, iout, write, msg, lmsg)
    }
}

/// 1 if step `kstp` is printed.
#[unsafe(no_mangle)]
pub extern "C" fn psm_rs_should_print(h: &PrintSaveManager, kstp: i32, endofperiod: i32) -> i32 {
    h.should_print(kstp, endofperiod != 0) as i32
}

/// 1 if step `kstp` is saved.
#[unsafe(no_mangle)]
pub extern "C" fn psm_rs_should_save(h: &PrintSaveManager, kstp: i32, endofperiod: i32) -> i32 {
    h.should_save(kstp, endofperiod != 0) as i32
}

/// 1 if any step is saved.
#[unsafe(no_mangle)]
pub extern "C" fn psm_rs_any_save(h: &PrintSaveManager) -> i32 {
    h.save_steps.any() as i32
}

/// Print flag and save unit at step `kstp` (see
/// `PrintSaveManager::ot_flags`); an override flag below 0 is not given.
#[unsafe(no_mangle)]
pub extern "C" fn psm_rs_ot_flags(
    h: &PrintSaveManager,
    kstp: i32,
    endofperiod: i32,
    iprint_opt: i32,
    isav_opt: i32,
    idataun: i32,
    iprint: &mut i32,
    isave_unit: &mut i32,
) {
    let opt = |f: i32| if f < 0 { None } else { Some(f) };
    let (p, u) = h.ot_flags(
        kstp,
        endofperiod != 0,
        opt(iprint_opt),
        opt(isav_opt),
        idataun,
    );
    *iprint = p as i32;
    *isave_unit = u;
}
