//! Transport mover terms (tsp-mvt.f90).

pub mod ffi;

/// Provider concentration of each mover entry (mvt_fill_mvrterm): the
/// feature value of an advanced transport package, or the value of the
/// cell when `nodelist` is given. `id1` and `nodelist` are 1-based.
pub fn provider_values(id1: &[i32], conc: &[f64], nodelist: Option<&[i32]>, qty: &mut [f64]) {
    for n in 0..id1.len() {
        let id = id1[n] as usize - 1;
        qty[n] = match nodelist {
            Some(nodes) => conc[nodes[id] as usize - 1],
            None => conc[id],
        };
    }
}

/// Add the mass (or energy) moved into each receiver (mvt_update_qmfrommvr);
/// `id2` is 1-based.
pub fn update_qmfrommvr(
    id2: &[i32],
    flow: &[f64],
    qty: &[f64],
    eqnsclfac: f64,
    qmfrommvr: &mut [f64],
) {
    for n in 0..id2.len() {
        let i = id2[n] as usize - 1;
        qmfrommvr[i] -= flow[n] * qty[n] * eqnsclfac;
    }
}

/// Mover rate of each entry for the budget (mvt_fill_budobj).
pub fn rates(flow: &[f64], qty: &[f64], eqnsclfac: f64, rate: &mut [f64]) {
    for n in 0..flow.len() {
        rate[n] = -flow[n] * qty[n] * eqnsclfac;
    }
}
