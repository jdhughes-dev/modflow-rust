//! Water mover package (gwf-mvr.f90).
//!
//! A model's own water mover keeps its movers for the stress period in a
//! `GwfMvr`: each mover's type and value, its provider and receiver, and
//! the rates it found available and moved. The mover arrays it reads and
//! writes are each package's (PackageMoverType). An exchange mover keeps
//! its movers here too when both models are on the process, and runs the
//! providers in its exchange's cf and the receivers in its fc
//! (GwfExchangeMover.f90).

use crate::model::model_utilities::mover::update_provider;
use crate::utilities::budget::Budget;
use crate::utilities::constants::DZERO;

/// The mover arrays of a package (PackageMoverType): the flow available to
/// the movers of each provider, in total and after the movers before have
/// taken theirs, the flow each provider sends to the movers, and the flow
/// each receiver gets from them.
pub struct PackageMover {
    pub qformvr: *mut f64,
    pub qtformvr: *const f64,
    pub qtomvr: *mut f64,
    pub nproviders: usize,
    pub qfrommvr: *mut f64,
    pub nreceivers: usize,
}

/// A mover of the stress period: its type and value, the package (0-based)
/// and feature (0-based) it takes water from and gives it to, and the rate
/// that was available and the rate moved in the last outer iteration.
#[derive(Debug, Clone, PartialEq)]
pub struct Mover {
    pub imvrtype: i32,
    pub value: f64,
    pub src: usize,
    pub isrc: usize,
    pub tgt: usize,
    pub itgt: usize,
    pub qavailable: f64,
    pub qpactual: f64,
}

/// A model's water mover: the mover arrays and name of each package in its
/// PACKAGES block, and the movers of the stress period.
pub struct GwfMvr {
    pub packages: Vec<PackageMover>,
    pub names: Vec<String>,
    pub movers: Vec<Mover>,
}

impl GwfMvr {
    /// Move water through each mover in order, since movers that share a
    /// provider draw on it in turn: take the rate from the provider and add
    /// it to the receiver (mvr_fc).
    ///
    /// # Safety
    /// The mover arrays of each package hold its providers and receivers,
    /// and each mover's features are within them.
    pub unsafe fn fc(&mut self) {
        for m in &mut self.movers {
            let p = &self.packages[m.src];
            let r = &self.packages[m.tgt];
            assert!(m.isrc < p.nproviders && m.itgt < r.nreceivers);
            unsafe {
                (m.qavailable, m.qpactual) = update_provider(
                    m.imvrtype,
                    m.value,
                    &mut *p.qformvr.add(m.isrc),
                    *p.qtformvr.add(m.isrc),
                    &mut *p.qtomvr.add(m.isrc),
                );
                *r.qfrommvr.add(m.itgt) += m.qpactual;
            }
        }
    }

    /// Take the rate of each mover from its provider, in order
    /// (update_provider of xmvr_cf).
    ///
    /// # Safety
    /// As for `fc`.
    pub unsafe fn provide(&mut self) {
        for m in &mut self.movers {
            let p = &self.packages[m.src];
            assert!(m.isrc < p.nproviders);
            unsafe {
                (m.qavailable, m.qpactual) = update_provider(
                    m.imvrtype,
                    m.value,
                    &mut *p.qformvr.add(m.isrc),
                    *p.qtformvr.add(m.isrc),
                    &mut *p.qtomvr.add(m.isrc),
                );
            }
        }
    }

    /// Add the rate of each mover to its receiver (update_receiver of
    /// xmvr_fc).
    ///
    /// # Safety
    /// As for `fc`.
    pub unsafe fn receive(&self) {
        for m in &self.movers {
            let r = &self.packages[m.tgt];
            assert!(m.itgt < r.nreceivers);
            unsafe { *r.qfrommvr.add(m.itgt) += m.qpactual };
        }
    }

    /// Reset the mover budget and add the rate each package provides and
    /// receives, then add the time step's volumes (mvr_ot_bdsummary);
    /// false, with the budget unchanged, when its names are not those of
    /// the packages, which the Fortran reports.
    pub fn bdsummary(&self, budget: &mut Budget, delt: f64) -> bool {
        let names: Vec<&str> = self.names.iter().map(|s| s.as_str()).collect();
        if !budget.names_match(&names) {
            return false;
        }
        let npak = self.names.len();
        let (mut ratin, mut ratout) = (vec![DZERO; npak], vec![DZERO; npak]);
        for m in &self.movers {
            ratin[m.src] += m.qpactual;
            ratout[m.tgt] += m.qpactual;
        }
        budget.reset();
        for j in 0..npak {
            budget.add_entry(ratin[j], ratout[j], &self.names[j], None);
        }
        budget.finalize_step(delt);
        true
    }
}

/// Rate each package provides to and receives from the movers, from the
/// provider and receiver package (1-based) and the rate of each mover
/// (mvr_ot_bdsummary).
pub fn rates(
    ipaksrc: &[i32],
    ipaktgt: &[i32],
    qpactual: &[f64],
    ratin: &mut [f64],
    ratout: &mut [f64],
) {
    for j in 0..ratin.len() {
        ratin[j] = DZERO;
        ratout[j] = DZERO;
    }
    for i in 0..qpactual.len() {
        ratin[ipaksrc[i] as usize - 1] += qpactual[i];
        ratout[ipaktgt[i] as usize - 1] += qpactual[i];
    }
}

/// C entry points for GwfMvrModule.
pub mod ffi {
    use super::{GwfMvr, Mover, PackageMover, rates};
    use crate::model::model_utilities::boundary_package::ffi::{values, values_mut};
    use crate::model::model_utilities::discretization_base::ffi::size;
    use crate::utilities::budget::Budget;
    use crate::utilities::memory::memory_manager::ffi::with_store;
    use std::ffi::c_char;

    /// The `n` texts of length `len` in `p`, without trailing blanks.
    unsafe fn texts(p: *const c_char, len: i32, n: usize) -> Vec<String> {
        let len = size(len);
        let chars = unsafe { values(p as *const u8, n * len) };
        (0..n)
            .map(|k| {
                String::from_utf8_lossy(&chars[k * len..(k + 1) * len])
                    .trim_end()
                    .to_string()
            })
            .collect()
    }

    /// A model mover without packages or movers.
    #[unsafe(no_mangle)]
    pub extern "C" fn gwf_mvr_rs_new() -> *mut GwfMvr {
        Box::into_raw(Box::new(GwfMvr {
            packages: Vec::new(),
            names: Vec::new(),
            movers: Vec::new(),
        }))
    }

    /// Free a model mover.
    ///
    /// # Safety
    /// `h` is from gwf_mvr_rs_new, or null.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn gwf_mvr_rs_free(h: *mut GwfMvr) {
        if !h.is_null() {
            drop(unsafe { Box::from_raw(h) });
        }
    }

    /// Set the packages and the movers of the stress period: the memory
    /// path (`lenpath` characters each) and name (`lenname`) of each of the
    /// `npak` packages, whose mover arrays are read from the memory store,
    /// and the type, value, provider package and feature, and receiver
    /// package and feature (all 1-based) of each of the `nmvr` movers.
    ///
    /// # Safety
    /// `h` is from gwf_mvr_rs_new; the texts and the mover arrays hold
    /// `npak` and `nmvr` values; each package's mover arrays are allocated.
    #[unsafe(no_mangle)]
    #[allow(clippy::too_many_arguments)]
    pub unsafe extern "C" fn gwf_mvr_rs_set(
        h: &mut GwfMvr,
        npak: i32,
        lenpath: i32,
        paths: *const c_char,
        lenname: i32,
        names: *const c_char,
        nmvr: i32,
        imvrtype: *const i32,
        value: *const f64,
        ipaksrc: *const i32,
        idsrc: *const i32,
        ipaktgt: *const i32,
        idtgt: *const i32,
    ) {
        let (np, n) = (size(npak), size(nmvr));
        unsafe {
            let paths = texts(paths, lenpath, np);
            h.names = texts(names, lenname, np);
            h.packages = with_store(|store| {
                paths
                    .iter()
                    .map(|path| PackageMover {
                        qformvr: store.data_of(path, "QFORMVR") as *mut f64,
                        qtformvr: store.data_of(path, "QTFORMVR") as *const f64,
                        qtomvr: store.data_of(path, "QTOMVR") as *mut f64,
                        nproviders: store.len_of(path, "QFORMVR"),
                        qfrommvr: store.data_of(path, "QFROMMVR") as *mut f64,
                        nreceivers: store.len_of(path, "QFROMMVR"),
                    })
                    .collect()
            });
            let (t, v) = (values(imvrtype, n), values(value, n));
            let (ps, is) = (values(ipaksrc, n), values(idsrc, n));
            let (pt, it) = (values(ipaktgt, n), values(idtgt, n));
            h.movers = (0..n)
                .map(|i| Mover {
                    imvrtype: t[i],
                    value: v[i],
                    src: size(ps[i] - 1),
                    isrc: size(is[i] - 1),
                    tgt: size(pt[i] - 1),
                    itgt: size(it[i] - 1),
                    qavailable: 0.0,
                    qpactual: 0.0,
                })
                .collect();
        }
    }

    /// Move water through the movers (mvr_fc).
    ///
    /// # Safety
    /// `h` is from gwf_mvr_rs_set's mover, whose package arrays are still
    /// allocated.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn gwf_mvr_rs_fc(h: &mut GwfMvr) {
        unsafe { h.fc() }
    }

    /// Take each mover's rate from its provider (xmvr_cf).
    ///
    /// # Safety
    /// As for gwf_mvr_rs_fc.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn gwf_mvr_rs_provide(h: &mut GwfMvr) {
        unsafe { h.provide() }
    }

    /// Add each mover's rate to its receiver (xmvr_fc).
    ///
    /// # Safety
    /// As for gwf_mvr_rs_fc.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn gwf_mvr_rs_receive(h: &GwfMvr) {
        unsafe { h.receive() }
    }

    /// Write the rate available to and moved by each of the `nmvr` movers.
    ///
    /// # Safety
    /// `qavailable` and `qpactual` hold `nmvr` values.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn gwf_mvr_rs_moved(
        h: &GwfMvr,
        nmvr: i32,
        qavailable: *mut f64,
        qpactual: *mut f64,
    ) {
        let n = size(nmvr);
        unsafe {
            let (qa, qp) = (values_mut(qavailable, n), values_mut(qpactual, n));
            for (i, m) in h.movers.iter().take(n).enumerate() {
                qa[i] = m.qavailable;
                qp[i] = m.qpactual;
            }
        }
    }

    /// Fill the mover budget for the time step of length `delt`; returns 1,
    /// or 0 when the Fortran fills it, as GwfMvr::bdsummary.
    #[unsafe(no_mangle)]
    pub extern "C" fn gwf_mvr_rs_bdsummary(h: &GwfMvr, budget: &mut Budget, delt: f64) -> i32 {
        h.bdsummary(budget, delt) as i32
    }

    /// Rate each of the `npak` packages provides and receives.
    ///
    /// # Safety
    /// The mover arrays hold `nmvr` values and the rates `npak`.
    #[unsafe(no_mangle)]
    pub unsafe extern "C" fn gwf_mvr_rs_rates(
        nmvr: i32,
        npak: i32,
        ipaksrc: *const i32,
        ipaktgt: *const i32,
        qpactual: *const f64,
        ratin: *mut f64,
        ratout: *mut f64,
    ) {
        let (n, np) = (size(nmvr), size(npak));
        unsafe {
            rates(
                values(ipaksrc, n),
                values(ipaktgt, n),
                values(qpactual, n),
                values_mut(ratin, np),
                values_mut(ratout, np),
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::model_utilities::mover::{FACTOR, UPTO};

    #[test]
    fn movers_draw_on_a_shared_provider_in_turn() {
        // package 1 offers 10 from its one provider; the first mover takes
        // half, the second up to 8 of what is left, both to package 2
        let (mut qformvr, qtformvr, mut qtomvr) = ([10.0], [10.0], [0.0]);
        let mut qfrommvr = [0.0, 1.0];
        let pkg = |qformvr: &mut [f64], qtomvr: &mut [f64], qfrommvr: &mut [f64]| PackageMover {
            qformvr: qformvr.as_mut_ptr(),
            qtformvr: qtformvr.as_ptr(),
            qtomvr: qtomvr.as_mut_ptr(),
            nproviders: qformvr.len(),
            qfrommvr: qfrommvr.as_mut_ptr(),
            nreceivers: qfrommvr.len(),
        };
        let mover = |imvrtype, value, itgt| Mover {
            imvrtype,
            value,
            src: 0,
            isrc: 0,
            tgt: 1,
            itgt,
            qavailable: 0.0,
            qpactual: 0.0,
        };
        let mut m = GwfMvr {
            packages: vec![
                pkg(&mut qformvr, &mut qtomvr, &mut []),
                pkg(&mut [], &mut [], &mut qfrommvr),
            ],
            names: vec!["A".into(), "B".into()],
            movers: vec![mover(FACTOR, 0.5, 0), mover(UPTO, 8.0, 1)],
        };
        unsafe { m.fc() };
        assert_eq!(
            m.movers
                .iter()
                .map(|m| (m.qavailable, m.qpactual))
                .collect::<Vec<_>>(),
            [(10.0, 5.0), (5.0, 5.0)]
        );
        assert_eq!((qformvr, qtomvr, qfrommvr), ([0.0], [10.0], [5.0, 6.0]));
        let mut budget = Budget::default();
        assert!(m.bdsummary(&mut budget, 2.0));
        assert_eq!(
            budget.vbvl[..2],
            [[20.0, 0.0, 10.0, 0.0], [0.0, 20.0, 0.0, 10.0]]
        );
    }

    #[test]
    fn rates_by_package() {
        let (mut ratin, mut ratout) = ([9.0; 2], [9.0; 2]);
        rates(&[1, 1], &[2, 2], &[1.0, 2.0], &mut ratin, &mut ratout);
        assert_eq!((ratin, ratout), ([3.0, 0.0], [0.0, 3.0]));
    }
}
