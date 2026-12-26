//! Particle track records and the buffer that holds them until a time step
//! is finished (ParticleTrackEventBuffer.f90, MemoryBuffer.f90, and
//! ScratchFileBuffer.f90).

use std::fs::{File, OpenOptions, remove_file};
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};

use crate::utilities::fortran_format::g0;

/// Length of a particle name.
pub const LENNAME: usize = 40;

/// Bytes in a record: ten integers, five reals, and the name.
pub const RECLEN: usize = 10 * 4 + 5 * 8 + LENNAME;

/// Flat record of a particle track event (ParticleTrackRecordType).
#[repr(C)]
#[derive(Clone, Copy)]
pub struct TrackRecord {
    pub kper: i32,
    pub kstp: i32,
    pub imdl: i32,
    pub iprp: i32,
    pub irpt: i32,
    pub ilay: i32,
    pub icu: i32,
    pub izone: i32,
    pub istatus: i32,
    pub ireason: i32,
    pub trelease: f64,
    pub ttrack: f64,
    pub x: f64,
    pub y: f64,
    pub z: f64,
    /// blank-padded
    pub name: [u8; LENNAME],
}

impl TrackRecord {
    fn ints(&self) -> [i32; 10] {
        [
            self.kper,
            self.kstp,
            self.imdl,
            self.iprp,
            self.irpt,
            self.ilay,
            self.icu,
            self.izone,
            self.istatus,
            self.ireason,
        ]
    }

    fn reals(&self) -> [f64; 5] {
        [self.trelease, self.ttrack, self.x, self.y, self.z]
    }

    /// The record as a binary track file holds it.
    pub fn to_bytes(self) -> [u8; RECLEN] {
        let mut b = [0u8; RECLEN];
        let mut k = 0;
        for v in self.ints() {
            b[k..k + 4].copy_from_slice(&v.to_ne_bytes());
            k += 4;
        }
        for v in self.reals() {
            b[k..k + 8].copy_from_slice(&v.to_ne_bytes());
            k += 8;
        }
        b[k..].copy_from_slice(&self.name);
        b
    }

    fn from_bytes(b: &[u8; RECLEN]) -> TrackRecord {
        let int = |k: usize| i32::from_ne_bytes(b[k..k + 4].try_into().unwrap());
        let real = |k: usize| f64::from_ne_bytes(b[k..k + 8].try_into().unwrap());
        let mut name = [b' '; LENNAME];
        name.copy_from_slice(&b[80..]);
        TrackRecord {
            kper: int(0),
            kstp: int(4),
            imdl: int(8),
            iprp: int(12),
            irpt: int(16),
            ilay: int(20),
            icu: int(24),
            izone: int(28),
            istatus: int(32),
            ireason: int(36),
            trelease: real(40),
            ttrack: real(48),
            x: real(56),
            y: real(64),
            z: real(72),
            name,
        }
    }

    /// The record as a line of a CSV track file, without the line end
    /// (save_record).
    pub fn csv_line(&self) -> String {
        let mut fields: Vec<String> = Vec::with_capacity(16);
        for v in self.ints() {
            fields.push(v.to_string());
        }
        for v in self.reals() {
            fields.push(g0(v));
        }
        let mut n = LENNAME;
        while n > 0 && self.name[n - 1] == b' ' {
            n -= 1;
        }
        fields.push(String::from_utf8_lossy(&self.name[..n]).into_owned());
        fields.join(",")
    }
}

/// Records held in memory, or in a scratch file if `scratch` was opened.
#[derive(Default)]
pub struct TrackBuffer {
    pub nrecords: usize,
    records: Vec<TrackRecord>,
    scratch: Option<BufWriter<File>>,
}

impl TrackBuffer {
    /// A buffer in memory.
    pub fn memory() -> TrackBuffer {
        TrackBuffer::default()
    }

    /// A buffer in a scratch file named `name` in the temporary directory,
    /// removed once open so it goes when it is closed (scratch_init).
    pub fn scratch(name: &str) -> std::io::Result<TrackBuffer> {
        let path = std::env::temp_dir().join(name);
        let file = OpenOptions::new()
            .read(true)
            .write(true)
            .create_new(true)
            .open(&path)?;
        let _ = remove_file(&path);
        Ok(TrackBuffer {
            scratch: Some(BufWriter::new(file)),
            ..Default::default()
        })
    }

    /// Hold one record (append).
    pub fn append(&mut self, rec: &TrackRecord) {
        match self.scratch.as_mut() {
            Some(w) => w.write_all(&rec.to_bytes()).expect("track buffer write"),
            None => self.records.push(*rec),
        }
        self.nrecords += 1;
    }

    /// Pass each record held, in order, to `save`, and empty the buffer
    /// (flush).
    pub fn flush(&mut self, mut save: impl FnMut(&TrackRecord)) {
        match self.scratch.as_mut() {
            Some(w) => {
                w.flush().expect("track buffer write");
                let file = w.get_mut();
                file.seek(SeekFrom::Start(0)).expect("track buffer rewind");
                let mut r = BufReader::new(&*file);
                let mut b = [0u8; RECLEN];
                for _ in 0..self.nrecords {
                    r.read_exact(&mut b).expect("track buffer read");
                    save(&TrackRecord::from_bytes(&b));
                }
            }
            None => {
                for rec in self.records.iter() {
                    save(rec);
                }
            }
        }
        self.discard();
    }

    /// Empty the buffer without saving (discard).
    pub fn discard(&mut self) {
        if let Some(w) = self.scratch.as_mut() {
            w.flush().expect("track buffer write");
            w.get_mut()
                .seek(SeekFrom::Start(0))
                .expect("track buffer rewind");
        }
        self.records.clear();
        self.nrecords = 0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn record(irpt: i32, x: f64) -> TrackRecord {
        let mut name = [b' '; LENNAME];
        name[..2].copy_from_slice(b"p1");
        TrackRecord {
            kper: 1,
            kstp: 2,
            imdl: 1,
            iprp: 1,
            irpt,
            ilay: 1,
            icu: 10,
            izone: 0,
            istatus: 1,
            ireason: -1,
            trelease: 0.0,
            ttrack: 0.5,
            x,
            y: -0.25,
            z: 1e-5,
            name,
        }
    }

    #[test]
    fn csv() {
        assert_eq!(
            record(3, 1.0).csv_line(),
            "1,2,1,1,3,1,10,0,1,-1,0.0000000000000000,0.50000000000000000,\
             1.0000000000000000,-0.25000000000000000,0.10000000000000001E-004,p1"
        );
    }

    // the scratch file returns the records as the memory buffer does, and
    // a discarded record is not returned
    #[test]
    fn scratch_matches_memory() {
        let name = format!("mf6-trk-test-{}", std::process::id());
        let mut bufs = [TrackBuffer::memory(), TrackBuffer::scratch(&name).unwrap()];
        for b in bufs.iter_mut() {
            b.append(&record(9, 9.0));
            b.discard();
            b.append(&record(1, 0.1));
            b.append(&record(2, 1e20));
        }
        let mut lines = [Vec::new(), Vec::new()];
        for (b, l) in bufs.iter_mut().zip(lines.iter_mut()) {
            b.flush(|r| l.push(r.csv_line()));
            assert_eq!(b.nrecords, 0);
        }
        assert_eq!(lines[0].len(), 2);
        assert_eq!(lines[0], lines[1]);
    }
}
