//! Pollock's method on a rectangular cell (MethodCellPollock.f90).

pub mod ffi;

/// Cell face through which a particle leaves the lone subcell of a
/// rectangular cell by subcell face `exitface`, accounting for the cell's
/// rotation by its origin vertex `ipvorigin`; 0 if it has not left
/// (pass_mcp).
pub fn cell_face(exitface: i32, ipvorigin: i32) -> i32 {
    // the subcell faces are numbered left, right, front, back, bottom, top
    let mut face = match exitface {
        1 => 1,
        2 => 3,
        3 => 4,
        4 => 2,
        // face 5 is face 1 again by wraparound
        5 => 6,
        6 => 7,
        _ => return 0,
    };
    if (1..=4).contains(&face) {
        face += ipvorigin - 1;
        if face > 4 {
            face -= 4;
        }
    }
    face
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn faces() {
        assert_eq!(cell_face(0, 1), 0);
        assert_eq!(cell_face(2, 1), 3);
        assert_eq!(cell_face(2, 3), 1);
        assert_eq!(cell_face(6, 3), 7);
    }
}
