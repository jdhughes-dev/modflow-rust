//! C entry points for ParticleTracksModule.
//!
//! # Safety
//! A handle comes from `prt_trk_rs_new` and is freed by
//! `prt_trk_rs_destroy`; `selected` holds `NKINDS` flags.

// the safety contract is the module's, not each function's
#![allow(clippy::missing_safety_doc)]

use super::{NKINDS, ParticleTracks, TrackFile};
use crate::model::model_utilities::boundary_package::ffi::values;
use crate::solution::particle_tracker::particle::particle_track_event_buffer::{
    TrackBuffer, TrackRecord,
};
use crate::utilities::input_output::ffi::write_bytes;

/// A track manager with a buffer in memory, or in a scratch file if
/// `scratch`; `istat` is nonzero and the handle null if the scratch file
/// cannot be opened.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_trk_rs_new(scratch: i32, istat: *mut i32) -> *mut ParticleTracks {
    let t = Box::into_raw(Box::new(ParticleTracks::new(TrackBuffer::memory())));
    unsafe {
        *istat = 0;
        if scratch != 0 {
            let name = format!("mf6-trk-{}-{:x}", std::process::id(), t as usize);
            match TrackBuffer::scratch(&name) {
                Ok(b) => (*t).buffer = b,
                Err(_) => {
                    drop(Box::from_raw(t));
                    *istat = 1;
                    return std::ptr::null_mut();
                }
            }
        }
    }
    t
}

/// Add a track file (see `TrackFile`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_trk_rs_add_file(
    t: *mut ParticleTracks,
    iun: i32,
    csv: i32,
    iprp: i32,
) {
    unsafe {
        (*t).files.push(TrackFile {
            iun,
            csv: csv != 0,
            iprp,
        });
    }
}

/// Select the kinds of event to track.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_trk_rs_select(t: *mut ParticleTracks, selected: *const i32) {
    unsafe {
        let s = values(selected, NKINDS);
        for (k, f) in (*t).selected.iter_mut().zip(s.iter()) {
            *k = *f != 0;
        }
    }
}

/// 1 if events of kind `kind` (1-based) are tracked.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_trk_rs_is_selected(t: *const ParticleTracks, kind: i32) -> i32 {
    unsafe { (*t).selected[(kind - 1) as usize] as i32 }
}

/// Buffer an event of kind `kind` (1-based) (see `ParticleTracks::add`).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_trk_rs_add(
    t: *mut ParticleTracks,
    kind: i32,
    rec: *const TrackRecord,
) {
    unsafe { (*t).add((kind - 1) as usize, &*rec) }
}

/// Write the buffered records to the files Rust holds for the track
/// files, as a CSV line or as the binary record, and empty the buffer; the
/// unit of the first file that could not be written, or 0.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_trk_rs_flush(t: *mut ParticleTracks) -> i32 {
    let mut iufail = 0;
    unsafe {
        (*t).flush(|file, rec| {
            if iufail != 0 {
                return;
            }
            let status = if file.csv {
                write_bytes(file.iun, rec.csv_line().as_bytes(), true, false)
            } else {
                write_bytes(file.iun, &rec.to_bytes(), false, false)
            };
            if status != 0 {
                iufail = file.iun;
            }
        });
    }
    iufail
}

/// Empty the buffer without writing.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_trk_rs_discard(t: *mut ParticleTracks) {
    unsafe { (*t).buffer.discard() }
}

/// Free a track manager, closing its scratch file.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn prt_trk_rs_destroy(t: *mut ParticleTracks) {
    unsafe { drop(Box::from_raw(t)) }
}
