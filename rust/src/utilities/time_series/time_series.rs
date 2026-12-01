//! The records of the time series in a time-series file and the values
//! interpolated from them (TimeSeries.f90).
//!
//! Records are read from the file only as they are needed: a search that
//! reaches the last record asks for the next line of the file, at the same
//! points the Fortran list traversal does.

pub mod ffi;

use crate::utilities::constants::{DNODATA, DSAME, DZERO};
use crate::utilities::math_util::is_close;

/// Interpolation methods (ConstantsModule).
pub const UNDEFINED: i32 = 0;
pub const STEPWISE: i32 = 1;
pub const LINEAR: i32 = 2;
pub const LINEAREND: i32 = 3;

/// Why a value could not be found.
#[derive(Debug, PartialEq)]
pub enum TsError {
    /// no value at this time
    ValueAtTime(f64),
    /// the records end before the end of the interval
    Integration,
    /// a series with no records
    NoRecords,
}

/// Reads the next line of the file into `values`, one for each series, and
/// returns its time, or None at the end of the data.
pub type ReadLine<'a> = &'a mut dyn FnMut(&mut [f64]) -> Option<f64>;

/// A time series: its records from the first still kept.
pub struct TimeSeries {
    pub method: i32,
    pub sfac: f64,
    /// whether records before those needed are dropped
    pub auto_deallocate: bool,
    pub times: Vec<f64>,
    pub values: Vec<f64>,
    /// first record kept
    pub first: usize,
}

/// The time series of a time-series file.
pub struct TsFile {
    pub series: Vec<TimeSeries>,
    /// whether the end of the data has been read
    pub finished: bool,
}

fn close(a: f64, b: f64) -> bool {
    is_close(a, b, DSAME, DZERO)
}

impl TsFile {
    pub fn new(nseries: usize) -> Self {
        let series = (0..nseries)
            .map(|_| TimeSeries {
                method: UNDEFINED,
                sfac: 1.0,
                auto_deallocate: true,
                times: Vec::new(),
                values: Vec::new(),
                first: 0,
            })
            .collect();
        TsFile {
            series,
            finished: false,
        }
    }

    /// Read a line and add its values, times the scale factor of each
    /// series, to the series without a no-data value; false at the end of
    /// the data (read_tsfile_line).
    pub fn read_line(&mut self, read: ReadLine) -> bool {
        let mut vals = vec![0.0; self.series.len()];
        let Some(time) = read(&mut vals) else {
            return false;
        };
        for (s, &v) in self.series.iter_mut().zip(&vals) {
            if v == DNODATA {
                continue;
            }
            s.times.push(time);
            s.values.push(v * s.sfac);
        }
        true
    }

    /// Read a line unless the end of the data has been read
    /// (read_next_record).
    fn read_next_record(&mut self, read: ReadLine) -> bool {
        if self.finished {
            return false;
        }
        let ok = self.read_line(read);
        if !ok {
            self.finished = true;
        }
        ok
    }

    fn len(&self, k: usize) -> usize {
        self.series[k].times.len()
    }

    fn t(&self, k: usize, i: usize) -> f64 {
        self.series[k].times[i]
    }

    /// The records at or before and at or after `time`, reading records as
    /// needed (get_surrounding_records).
    pub fn surrounding_records(
        &mut self,
        k: usize,
        time: f64,
        read: ReadLine,
    ) -> (Option<usize>, Option<usize>) {
        let first = self.series[k].first;
        if first >= self.len(k) {
            return (None, None);
        }
        let mut curr = first;
        loop {
            if curr + 1 < self.len(k) {
                let t = self.t(k, curr + 1);
                if t < time && !close(t, time) {
                    curr += 1;
                } else {
                    break;
                }
            } else if !self.read_next_record(read) {
                break;
            }
        }
        let mut n0 = curr;
        let mut time0 = self.t(k, n0);
        while time0 > time {
            if n0 > first {
                n0 -= 1;
                time0 = self.t(k, n0);
            } else {
                break;
            }
        }
        let mut n1 = curr;
        let mut time1 = self.t(k, n1);
        while time1 < time && !close(time1, time) {
            if n1 + 1 < self.len(k) {
                n1 += 1;
                time1 = self.t(k, n1);
            } else if !self.read_next_record(read) {
                break;
            }
        }
        let earlier = (time0 < time || close(time0, time)).then_some(n0);
        let later = (time1 > time || close(time1, time)).then_some(n1);
        (earlier, later)
    }

    /// The value at `time` (get_value_at_time).
    pub fn value_at_time(
        &mut self,
        k: usize,
        time: f64,
        extend: bool,
        read: ReadLine,
    ) -> Result<f64, TsError> {
        let (earlier, later) = self.surrounding_records(k, time, read);
        let s = &self.series[k];
        let err = Err(TsError::ValueAtTime(time));
        match (earlier, later) {
            (Some(e), Some(l)) => {
                if s.method == STEPWISE {
                    Ok(s.values[e])
                } else if s.method == LINEAR || s.method == LINEAREND {
                    let time0 = s.times[e];
                    let time1 = s.times[l];
                    let timediff = time1 - time0;
                    let timediffi = time - time0;
                    let ratio = if timediff > 0.0 {
                        timediffi / timediff
                    } else {
                        0.5
                    };
                    let val0 = s.values[e];
                    let val1 = s.values[l];
                    let valdiff = val1 - val0;
                    Ok(val0 + (ratio * valdiff))
                } else {
                    err
                }
            }
            (Some(e), None) => {
                if extend || close(s.times[e], time) || s.method == STEPWISE {
                    Ok(s.values[e])
                } else {
                    err
                }
            }
            (None, Some(l)) => {
                if close(s.times[l], time) {
                    Ok(s.values[l])
                } else {
                    err
                }
            }
            (None, None) => err,
        }
    }

    /// The last record at or before `time`, reading records as needed
    /// (get_latest_preceding_node).
    fn latest_preceding(
        &mut self,
        k: usize,
        time: f64,
        read: ReadLine,
    ) -> Result<Option<usize>, TsError> {
        let first = self.series[k].first;
        if first >= self.len(k) {
            return Err(TsError::NoRecords);
        }
        let mut curr = first;
        loop {
            if curr + 1 < self.len(k) {
                let t = self.t(k, curr + 1);
                if t < time || close(t, time) {
                    curr += 1;
                } else {
                    break;
                }
            } else if !self.read_next_record(read) {
                break;
            }
        }
        let mut n0 = curr;
        let mut time0 = self.t(k, n0);
        while time0 > time {
            if n0 > first {
                n0 -= 1;
                time0 = self.t(k, n0);
            } else {
                break;
            }
        }
        Ok((time0 < time || close(time0, time)).then_some(n0))
    }

    /// The integral from `time0` to `time1`, or for LINEAREND the value at
    /// `time1`; records before the one preceding `time0` are then dropped
    /// if the series drops them (get_integrated_value).
    pub fn integrated_value(
        &mut self,
        k: usize,
        time0: f64,
        time1: f64,
        extend: bool,
        read: ReadLine,
    ) -> Result<f64, TsError> {
        let mut value = DZERO;
        let mut ldone = false;
        let mut t1 = -1.0;
        let preceding = self.latest_preceding(k, time0, read)?;
        if let Some(p) = preceding {
            let mut curr = p;
            while !ldone {
                let curr_time = self.t(k, curr);
                if close(curr_time, time1) {
                    ldone = true;
                } else if curr_time < time1 {
                    if curr + 1 >= self.len(k) && !self.read_next_record(read) && !extend {
                        return Err(TsError::Integration);
                    }
                    let s = &self.series[k];
                    let curr_val = s.values[curr];
                    let next = if curr + 1 < s.times.len() {
                        Some((s.times[curr + 1], s.values[curr + 1]))
                    } else if extend {
                        Some((time1, curr_val))
                    } else {
                        None
                    };
                    if let Some((next_time, next_val)) = next {
                        let t0 = if curr_time > time0 || close(curr_time, time0) {
                            curr_time
                        } else {
                            time0
                        };
                        t1 = if next_time < time1 || close(next_time, time1) {
                            next_time
                        } else {
                            time1
                        };
                        let t01 = t1 - t0;
                        let mut area = DZERO;
                        if s.method == STEPWISE {
                            area = curr_val * t01;
                        } else if s.method == LINEAR || s.method == LINEAREND {
                            let timediff = next_time - curr_time;
                            let ratio0 = (t0 - curr_time) / timediff;
                            let ratio1 = (t1 - curr_time) / timediff;
                            let valuediff = next_val - curr_val;
                            let value0 = curr_val + ratio0 * valuediff;
                            let value1 = curr_val + ratio1 * valuediff;
                            if s.method == LINEAR {
                                area = 0.5 * t01 * (value0 + value1);
                            } else {
                                value = value1;
                            }
                        }
                        value += area;
                    }
                }
                if t1 > time1 || close(t1, time1) {
                    ldone = true;
                } else if curr + 1 >= self.len(k) {
                    if !self.read_next_record(read) {
                        return Err(TsError::Integration);
                    }
                } else {
                    curr += 1;
                }
            }
        }
        let s = &mut self.series[k];
        if s.auto_deallocate
            && let Some(p) = preceding
            && p > s.first
        {
            s.first = p;
        }
        Ok(value)
    }

    /// The average from `time0` to `time1`, or the value at `time0` if the
    /// interval is empty (get_average_value).
    fn average_value(
        &mut self,
        k: usize,
        time0: f64,
        time1: f64,
        extend: bool,
        read: ReadLine,
    ) -> Result<f64, TsError> {
        let timediff = time1 - time0;
        if timediff > 0.0 {
            let integrated = self.integrated_value(k, time0, time1, extend, read)?;
            if self.series[k].method == LINEAREND {
                Ok(integrated)
            } else {
                Ok(integrated / timediff)
            }
        } else {
            self.value_at_time(k, time0, extend, read)
        }
    }

    /// The value of series `k` for the interval from `time0` to `time1`:
    /// its average for STEPWISE and LINEAR, and its value at `time1` for
    /// LINEAREND (GetValue).
    pub fn get_value(
        &mut self,
        k: usize,
        time0: f64,
        time1: f64,
        extend: bool,
        read: ReadLine,
    ) -> Result<f64, TsError> {
        match self.series[k].method {
            STEPWISE | LINEAR => self.average_value(k, time0, time1, extend, read),
            LINEAREND => self.value_at_time(k, time1, extend, read),
            _ => Ok(DZERO),
        }
    }

    /// The time of the last record, after reading to the end of the data if
    /// `read_to_end` (FindLatestTime).
    pub fn latest_time(&mut self, k: usize, read_to_end: bool, read: ReadLine) -> f64 {
        if read_to_end {
            while self.read_next_record(read) {}
        }
        self.series[k].times.last().copied().unwrap_or(DZERO)
    }

    /// Whether series `k` has the same records as series `k2` of `other`
    /// (SameTimeSeries).
    pub fn same_series(&self, k: usize, other: &TsFile, k2: usize) -> bool {
        let a = &self.series[k];
        let b = &other.series[k2];
        a.times[a.first..] == b.times[b.first..] && a.values[a.first..] == b.values[b.first..]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A reader of `lines`, each a time and one value per series.
    fn reader(lines: Vec<Vec<f64>>) -> impl FnMut(&mut [f64]) -> Option<f64> {
        let mut it = lines.into_iter();
        move |vals: &mut [f64]| {
            let l = it.next()?;
            vals.copy_from_slice(&l[1..]);
            Some(l[0])
        }
    }

    fn file(method: i32, lines: Vec<Vec<f64>>) -> (TsFile, impl FnMut(&mut [f64]) -> Option<f64>) {
        let mut f = TsFile::new(lines[0].len() - 1);
        for s in &mut f.series {
            s.method = method;
        }
        let mut r = reader(lines);
        assert!(f.read_line(&mut r));
        (f, r)
    }

    #[test]
    fn stepwise_and_linear_averages() {
        let lines = vec![vec![0.0, 1.0], vec![10.0, 3.0], vec![20.0, 3.0]];
        let (mut f, mut r) = file(STEPWISE, lines.clone());
        assert_eq!(f.get_value(0, 5.0, 15.0, false, &mut r), Ok(2.0));
        let (mut f, mut r) = file(LINEAR, lines.clone());
        // mean of 2..3 over 5..10 and 3 over 10..15
        assert_eq!(f.get_value(0, 5.0, 15.0, false, &mut r), Ok(2.75));
        assert_eq!(f.series[0].first, 0);
        assert_eq!(f.get_value(0, 12.0, 12.0, false, &mut r), Ok(3.0));
        // a later interval drops the records before the one preceding it
        assert_eq!(f.get_value(0, 15.0, 20.0, false, &mut r), Ok(3.0));
        assert_eq!(f.series[0].first, 1);
        let (mut f, mut r) = file(LINEAREND, lines);
        assert_eq!(f.get_value(0, 0.0, 5.0, false, &mut r), Ok(2.0));
        assert_eq!(f.latest_time(0, true, &mut r), 20.0);
    }

    #[test]
    fn records_end_and_no_data() {
        let lines = vec![vec![0.0, 1.0, 5.0], vec![10.0, DNODATA, 6.0]];
        let (mut f, mut r) = file(LINEAR, lines.clone());
        assert_eq!(f.series[0].times.len(), 1);
        assert_eq!(
            f.get_value(0, 0.0, 20.0, false, &mut r),
            Err(TsError::Integration)
        );
        let (mut f, mut r) = file(LINEAR, lines.clone());
        assert_eq!(f.get_value(0, 0.0, 20.0, true, &mut r), Ok(1.0));
        assert_eq!(f.get_value(1, 0.0, 10.0, false, &mut r), Ok(5.5));
        let (mut f, mut r) = file(LINEAR, lines);
        assert_eq!(
            f.value_at_time(1, 15.0, false, &mut r),
            Err(TsError::ValueAtTime(15.0))
        );
        assert_eq!(f.value_at_time(1, 15.0, true, &mut r), Ok(6.0));
    }
}
