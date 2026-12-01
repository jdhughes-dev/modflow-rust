//! The arrays of a time-array-series file and the arrays interpolated from
//! them (TimeArraySeries.f90, TimeArray.f90).
//!
//! Arrays are read from the file only as they are needed, at the same points
//! the Fortran list traversal reads them.

pub mod ffi;

use crate::utilities::constants::{DSAME, DZERO};
use crate::utilities::math_util::is_close;
use crate::utilities::time_series::time_series::{LINEAR, STEPWISE};

/// Why values could not be found.
#[derive(Debug, PartialEq)]
pub enum TasError {
    /// no array at this time
    ValueAtTime,
    /// no next array while integrating
    Integration,
    /// no next array when advancing to the next interval
    IntegrationAdvance,
    /// a series with no arrays
    NoRecords,
}

/// Reads the next array of the file into `values` and returns its time, or
/// None if there are no more.
pub type ReadArray<'a> = &'a mut dyn FnMut(&mut [f64]) -> Option<f64>;

/// A time-array series: its arrays from the first still needed.
pub struct TimeArraySeries {
    pub method: i32,
    pub sfac: f64,
    /// whether arrays before those needed are dropped
    pub auto_deallocate: bool,
    /// values in each array
    pub nvals: usize,
    pub times: Vec<f64>,
    pub arrays: Vec<Vec<f64>>,
}

fn close(a: f64, b: f64) -> bool {
    is_close(a, b, DSAME, DZERO)
}

/// Copy `src` into the first values of `dst`.
fn copy(dst: &mut [f64], src: &[f64]) {
    let n = dst.len();
    dst.copy_from_slice(&src[..n]);
}

impl TimeArraySeries {
    pub fn new(method: i32, sfac: f64, auto_deallocate: bool, nvals: usize) -> Self {
        TimeArraySeries {
            method,
            sfac,
            auto_deallocate,
            nvals,
            times: Vec::new(),
            arrays: Vec::new(),
        }
    }

    /// Read the next array, times the scale factor; false if there are no
    /// more (read_next_array).
    pub fn read_next_array(&mut self, read: ReadArray) -> bool {
        let mut a = vec![0.0; self.nvals];
        let Some(time) = read(&mut a) else {
            return false;
        };
        for v in a.iter_mut() {
            *v *= self.sfac;
        }
        self.times.push(time);
        self.arrays.push(a);
        true
    }

    /// The arrays at or before and at or after `time`, reading arrays as
    /// needed (get_surrounding_records).
    fn surrounding_records(
        &mut self,
        time: f64,
        read: ReadArray,
    ) -> (Option<usize>, Option<usize>) {
        if self.times.is_empty() {
            return (None, None);
        }
        let mut curr = 0;
        loop {
            if curr + 1 < self.times.len() {
                if self.times[curr + 1] <= time {
                    curr += 1;
                } else {
                    break;
                }
            } else if !self.read_next_array(read) {
                break;
            }
        }
        let mut n0 = curr;
        let mut time0 = self.times[n0];
        while time0 > time {
            if n0 > 0 {
                n0 -= 1;
                time0 = self.times[n0];
            } else {
                break;
            }
        }
        let mut n1 = curr;
        let mut time1 = self.times[n1];
        while time1 < time {
            if n1 + 1 < self.times.len() {
                n1 += 1;
                time1 = self.times[n1];
            } else if !self.read_next_array(read) {
                break;
            }
        }
        ((time0 <= time).then_some(n0), (time1 >= time).then_some(n1))
    }

    /// The values at `time` (get_values_at_time).
    pub fn values_at_time(
        &mut self,
        values: &mut [f64],
        time: f64,
        read: ReadArray,
    ) -> Result<(), TasError> {
        let (earlier, later) = self.surrounding_records(time, read);
        match (earlier, later) {
            (Some(e), Some(l)) => {
                if self.method == STEPWISE {
                    copy(values, &self.arrays[e]);
                } else if self.method == LINEAR {
                    let time0 = self.times[e];
                    let time1 = self.times[l];
                    let timediff = time1 - time0;
                    let timediffi = time - time0;
                    let ratio = if timediff > 0.0 {
                        timediffi / timediff
                    } else {
                        0.5
                    };
                    for i in 0..values.len() {
                        let val0 = self.arrays[e][i];
                        let val1 = self.arrays[l][i];
                        let valdiff = val1 - val0;
                        values[i] = val0 + (ratio * valdiff);
                    }
                } else {
                    return Err(TasError::ValueAtTime);
                }
            }
            (Some(e), None) => {
                if close(self.times[e], time) || self.method == STEPWISE {
                    copy(values, &self.arrays[e]);
                } else {
                    return Err(TasError::ValueAtTime);
                }
            }
            (None, Some(l)) => {
                if close(self.times[l], time) {
                    copy(values, &self.arrays[l]);
                } else {
                    return Err(TasError::ValueAtTime);
                }
            }
            (None, None) => return Err(TasError::ValueAtTime),
        }
        Ok(())
    }

    /// The last array at or before `time`, reading arrays as needed
    /// (get_latest_preceding_node).
    fn latest_preceding(&mut self, time: f64, read: ReadArray) -> Result<Option<usize>, TasError> {
        if self.times.is_empty() {
            return Err(TasError::NoRecords);
        }
        let mut curr = 0;
        loop {
            if curr + 1 < self.times.len() {
                let t = self.times[curr + 1];
                if t < time || close(t, time) {
                    curr += 1;
                } else {
                    break;
                }
            } else if !self.read_next_array(read) {
                break;
            }
        }
        let mut n0 = curr;
        let mut time0 = self.times[n0];
        while time0 > time {
            if n0 > 0 {
                n0 -= 1;
                time0 = self.times[n0];
            } else {
                break;
            }
        }
        Ok((time0 <= time).then_some(n0))
    }

    /// The integrals from `time0` to `time1`; arrays before the one
    /// preceding `time0` are then dropped if the series drops them
    /// (get_integrated_values).
    pub fn integrated_values(
        &mut self,
        values: &mut [f64],
        time0: f64,
        time1: f64,
        read: ReadArray,
    ) -> Result<(), TasError> {
        for v in values.iter_mut() {
            *v = DZERO;
        }
        let mut ldone = false;
        let mut t1 = -1.0;
        let preceding = self.latest_preceding(time0, read)?;
        if let Some(p) = preceding {
            let mut curr = p;
            while !ldone {
                let curr_time = self.times[curr];
                if curr_time < time1 {
                    if curr + 1 >= self.times.len() && !self.read_next_array(read) {
                        return Err(TasError::Integration);
                    }
                    let next_time = self.times[curr + 1];
                    let t0 = if curr_time >= time0 { curr_time } else { time0 };
                    t1 = if next_time <= time1 { next_time } else { time1 };
                    let t01 = t1 - t0;
                    let curr_a = &self.arrays[curr];
                    let next_a = &self.arrays[curr + 1];
                    if self.method == STEPWISE {
                        for i in 0..values.len() {
                            let value0 = curr_a[i];
                            let area = value0 * t01;
                            values[i] += area;
                        }
                    } else if self.method == LINEAR {
                        for i in 0..values.len() {
                            let timediff = next_time - curr_time;
                            let ratio0 = (t0 - curr_time) / timediff;
                            let ratio1 = (t1 - curr_time) / timediff;
                            let valuediff = next_a[i] - curr_a[i];
                            let value0 = curr_a[i] + ratio0 * valuediff;
                            let value1 = curr_a[i] + ratio1 * valuediff;
                            let area = 0.5 * t01 * (value0 + value1);
                            values[i] += area;
                        }
                    }
                } else {
                    ldone = true;
                }
                if t1 >= time1 {
                    ldone = true;
                } else {
                    if curr + 1 >= self.times.len() && !self.read_next_array(read) {
                        return Err(TasError::IntegrationAdvance);
                    }
                    curr += 1;
                }
            }
        }
        if self.auto_deallocate
            && let Some(p) = preceding
            && p > 0
        {
            self.times.drain(..p);
            self.arrays.drain(..p);
        }
        Ok(())
    }

    /// The averages from `time0` to `time1`, or the values at `time0` if
    /// the interval is empty (GetAverageValues).
    pub fn average_values(
        &mut self,
        values: &mut [f64],
        time0: f64,
        time1: f64,
        read: ReadArray,
    ) -> Result<(), TasError> {
        let timediff = time1 - time0;
        if timediff > 0.0 {
            self.integrated_values(values, time0, time1, read)?;
            for v in values.iter_mut() {
                *v /= timediff;
            }
            Ok(())
        } else {
            self.values_at_time(values, time0, read)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A reader of `arrays`, each a time and its values.
    fn reader(arrays: Vec<Vec<f64>>) -> impl FnMut(&mut [f64]) -> Option<f64> {
        let mut it = arrays.into_iter();
        move |vals: &mut [f64]| {
            let a = it.next()?;
            vals.copy_from_slice(&a[1..]);
            Some(a[0])
        }
    }

    fn series(
        method: i32,
        arrays: Vec<Vec<f64>>,
    ) -> (TimeArraySeries, impl FnMut(&mut [f64]) -> Option<f64>) {
        let mut s = TimeArraySeries::new(method, 2.0, true, arrays[0].len() - 1);
        let mut r = reader(arrays);
        assert!(s.read_next_array(&mut r));
        (s, r)
    }

    #[test]
    fn averages_and_values_at_time() {
        let arrays = vec![
            vec![0.0, 0.5, 1.0],
            vec![10.0, 1.5, 1.0],
            vec![20.0, 1.5, 2.0],
        ];
        let mut v = [0.0; 2];
        let (mut s, mut r) = series(STEPWISE, arrays.clone());
        assert_eq!(s.average_values(&mut v, 5.0, 15.0, &mut r), Ok(()));
        assert_eq!(v, [2.0, 2.0]);
        let (mut s, mut r) = series(LINEAR, arrays.clone());
        assert_eq!(s.average_values(&mut v, 5.0, 15.0, &mut r), Ok(()));
        assert_eq!(v, [2.75, 2.25]);
        assert_eq!(s.times.len(), 3);
        // a later interval drops the arrays before the one preceding it
        assert_eq!(s.average_values(&mut v, 12.0, 12.0, &mut r), Ok(()));
        assert_eq!(v, [3.0, 2.4]);
        assert_eq!(s.average_values(&mut v, 15.0, 20.0, &mut r), Ok(()));
        assert_eq!(s.times, [10.0, 20.0]);
        assert_eq!(
            s.average_values(&mut v, 15.0, 25.0, &mut r),
            Err(TasError::Integration)
        );
        assert_eq!(
            s.average_values(&mut v, 25.0, 25.0, &mut r),
            Err(TasError::ValueAtTime)
        );
    }
}
