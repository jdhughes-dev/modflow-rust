//! Particle track output: the events selected for the track files, the
//! files, and the buffer of events not yet written (ParticleTracks.f90).
//! The Fortran writes each record to its file.

pub mod ffi;

use super::particle_track_event_buffer::{TrackBuffer, TrackRecord};

/// Kinds of event a user can select, in the order of the OC options.
pub const NKINDS: usize = 8;

/// A binary or CSV track file, for one PRP package (`iprp`, 1-based) or
/// for the model (-1) (ParticleTrackFileType).
pub struct TrackFile {
    pub iun: i32,
    pub csv: bool,
    pub iprp: i32,
}

/// Particle track output manager (ParticleTracksType).
pub struct ParticleTracks {
    /// whether each kind of event is tracked: release, cell exit, time
    /// step, termination, weak sink, user time, subcell exit, and drop
    pub selected: [bool; NKINDS],
    pub files: Vec<TrackFile>,
    pub buffer: TrackBuffer,
}

impl ParticleTracks {
    pub fn new(buffer: TrackBuffer) -> ParticleTracks {
        ParticleTracks {
            selected: [false; NKINDS],
            files: Vec::new(),
            buffer,
        }
    }

    /// Buffer an event of kind `kind` (0-based) if any file is open and
    /// the kind is selected (add_particle_event).
    pub fn add(&mut self, kind: usize, rec: &TrackRecord) {
        if !self.files.is_empty() && self.selected[kind] {
            self.buffer.append(rec);
        }
    }

    /// Pass each buffered record to `save` once for every file it belongs
    /// in, the model's and its package's, and empty the buffer
    /// (flush_buffer).
    pub fn flush(&mut self, mut save: impl FnMut(&TrackFile, &TrackRecord)) {
        let files = &self.files;
        self.buffer.flush(|rec| {
            for file in files.iter() {
                if file.iun > 0 && (file.iprp == -1 || file.iprp == rec.iprp) {
                    save(file, rec);
                }
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::super::particle_track_event_buffer::LENNAME;
    use super::*;

    fn record(iprp: i32) -> TrackRecord {
        TrackRecord {
            kper: 1,
            kstp: 1,
            imdl: 1,
            iprp,
            irpt: 1,
            ilay: 1,
            icu: 1,
            izone: 0,
            istatus: 1,
            ireason: 0,
            trelease: 0.0,
            ttrack: 0.0,
            x: 0.0,
            y: 0.0,
            z: 0.0,
            name: [b' '; LENNAME],
        }
    }

    // a package's record goes to the model's file and its own; an event
    // kind not selected is not buffered
    #[test]
    fn records_to_files() {
        let mut t = ParticleTracks::new(TrackBuffer::memory());
        t.selected[0] = true;
        t.files.push(TrackFile {
            iun: 10,
            csv: false,
            iprp: 1,
        });
        t.files.push(TrackFile {
            iun: 11,
            csv: true,
            iprp: -1,
        });
        t.add(0, &record(1));
        t.add(0, &record(2));
        t.add(1, &record(1));
        let mut saved = Vec::new();
        t.flush(|f, r| saved.push((f.iun, r.iprp)));
        assert_eq!(saved, [(10, 1), (11, 1), (11, 2)]);
        assert_eq!(t.buffer.nrecords, 0);
    }
}
