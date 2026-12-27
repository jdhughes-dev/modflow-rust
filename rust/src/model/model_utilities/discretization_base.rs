//! Grid arrays and the operations every discretization shares
//! (DiscretizationBase.f90).

pub mod ffi;

use std::io::{self, Write};

use crate::utilities::constants::{DHALF, DIS, DISV, DONE, DZERO};
use crate::utilities::sin_cos::sin_cos;
use crate::utilities::smoothing_functions::s_quadratic_saturation;

/// The arrays of a grid. Cells are 0-based here; the connection arrays
/// hold 1-based values as in the Fortran.
pub struct Grid<'a> {
    pub nodes: usize,
    pub nlay: usize,
    pub nrow: usize,
    pub ncol: usize,
    pub ncpl: usize,
    /// user node of each cell (1-based); empty when the grid is not reduced
    pub nodeuser: &'a [i32],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub area: &'a [f64],
    pub xc: &'a [f64],
    pub yc: &'a [f64],
    pub ia: &'a [i32],
    pub ja: &'a [i32],
    pub jas: &'a [i32],
    pub ihc: &'a [i32],
    pub cl1: &'a [f64],
    pub cl2: &'a [f64],
    pub hwva: &'a [f64],
    pub anglex: &'a [f64],
    /// center of each cell in a layer (DISV) or of each user cell (DISU)
    pub cellxy: &'a [[f64; 2]],
}

impl Grid<'_> {
    /// User node (0-based) of cell n.
    pub fn nodeuser(&self, n: usize) -> usize {
        if self.nodeuser.is_empty() {
            n
        } else {
            self.nodeuser[n] as usize - 1
        }
    }

    /// The cell below n (vertical connection to a higher cell number), if
    /// there is one.
    fn below(&self, n: usize) -> Option<usize> {
        (self.ia[n] as usize..self.ia[n + 1] as usize - 1).find_map(|ii| {
            let m = self.ja[ii] as usize - 1;
            let vertical = self.ihc[self.jas[ii] as usize - 1] == 0;
            (vertical && m > n).then_some(m)
        })
    }

    /// The first cell from n down that is active, or the bottom cell
    /// (highest_active).
    pub fn highest_active(&self, mut n: usize, ibound: &[i32]) -> usize {
        while let Some(m) = self.below(n) {
            n = m;
            if ibound[m] != 0 {
                break;
            }
        }
        n
    }

    /// The first cell below n that is saturated, or the bottom cell
    /// (highest_saturated).
    pub fn highest_saturated(&self, mut n: usize, sat: &[f64]) -> usize {
        while let Some(m) = self.below(n) {
            n = m;
            if sat[m] > DZERO {
                break;
            }
        }
        n
    }

    /// Volume of water in cell n at head x, or of the full cell without x
    /// (get_cell_volume).
    pub fn cell_volume(&self, n: usize, x: Option<f64>) -> f64 {
        let tp = self.top[n];
        let bt = self.bot[n];
        let thick = match x {
            Some(x) => {
                let sat = s_quadratic_saturation(tp, bt, x, None);
                (tp - bt) * sat
            }
            None => tp - bt,
        };
        self.area[n] * thick
    }

    /// Elevation of the middle of the saturated part of cell n.
    pub fn center_z(&self, n: usize, sat: f64) -> f64 {
        self.bot[n] + DHALF * sat * (self.top[n] - self.bot[n])
    }

    /// Unit normal of the vertical connection from n to m.
    pub fn vertical_normal(n: usize, m: usize) -> [f64; 3] {
        let z = if m < n { DONE } else { -DONE };
        [DZERO, DZERO, z]
    }

    /// Unit vector and length of the vertical connection from n to m,
    /// between the middles of the cells.
    pub fn vertical_vector(&self, n: usize, m: usize) -> ([f64; 3], f64) {
        let z1 = self.bot[n] + DHALF * (self.top[n] - self.bot[n]);
        let z2 = self.bot[m] + DHALF * (self.top[m] - self.bot[m]);
        (Self::vertical_normal(n, m), (z2 - z1).abs())
    }

    /// Unit normal of the connection from n to m at position ipos
    /// (0-based) from the angle of its face (DISV and DISU).
    pub fn anglex_normal(&self, n: usize, m: usize, ihc: i32, ipos: usize) -> [f64; 3] {
        if ihc == 0 {
            return Self::vertical_normal(n, m);
        }
        let angle = self.anglex[self.jas[ipos] as usize - 1];
        let dmult = if m < n { -DONE } else { DONE };
        let (s, c) = sin_cos(angle);
        [c * dmult, s * dmult, DZERO]
    }
}

/// Reduced node of each user node (zero when excluded, -1 when a cell
/// passes flow through) and user node of each reduced node, from IDOMAIN.
pub fn fill_node_maps(idomain: &[i32], nodereduced: &mut [i32], nodeuser: &mut [i32]) {
    let mut noder = 0;
    for (node, &id) in idomain.iter().enumerate() {
        if id > 0 {
            nodereduced[node] = noder as i32 + 1;
            nodeuser[noder] = node as i32 + 1;
            noder += 1;
        } else if id < 0 {
            nodereduced[node] = -1;
        } else {
            nodereduced[node] = 0;
        }
    }
}

/// Values of each user cell from the values of each cell: `dinact` for a
/// cell that is not in the grid (record_array).
pub fn to_user(nodereduced: &[i32], darray: &[f64], dinact: f64, dtemp: &mut [f64]) {
    for (t, &nr) in dtemp.iter_mut().zip(nodereduced) {
        *t = if nr <= 0 {
            dinact
        } else {
            darray[nr as usize - 1]
        };
    }
}

/// The values a discretization writes to its binary grid file (write_grb).
/// Arrays hold their values as the Fortran stores them; `vertices` and
/// `cellxy` hold x, y pairs.
#[derive(Default)]
pub struct GridFile<'a> {
    pub nodesuser: i32,
    pub nodes: i32,
    pub nlay: i32,
    pub nrow: i32,
    pub ncol: i32,
    pub ncpl: i32,
    pub nvert: i32,
    pub nja: i32,
    pub xorigin: f64,
    pub yorigin: f64,
    pub angrot: f64,
    pub delr: &'a [f64],
    pub delc: &'a [f64],
    pub top: &'a [f64],
    pub bot: &'a [f64],
    pub vertices: &'a [f64],
    pub cellxy: &'a [f64],
    pub iausr: &'a [i32],
    pub jausr: &'a [i32],
    pub idomain: &'a [i32],
    pub icelltype: &'a [i32],
    pub iavert: &'a [i32],
    pub javert: &'a [i32],
    /// the coordinate reference system, none when not given
    pub crs: Option<&'a [u8]>,
}

/// The values of one variable of a binary grid file.
pub enum GridValue<'a> {
    Int(i32),
    Dbl(f64),
    Ints(&'a [i32]),
    Dbls(&'a [f64]),
    /// the first (0) or second (1) value of each pair, `n` pairs
    Column(&'a [f64], usize, usize),
    Chars(&'a [u8]),
}

/// A variable of a binary grid file: its definition line and its values.
pub struct GridVar<'a> {
    pub line: String,
    pub value: GridValue<'a>,
}

impl<'a> GridVar<'a> {
    /// An integer scalar.
    pub fn int(name: &str, v: i32) -> Self {
        GridVar {
            line: format!("{name} INTEGER NDIM 0 # {v}"),
            value: GridValue::Int(v),
        }
    }

    /// A double precision scalar shown as `text` in its definition.
    pub fn dbl(name: &str, text: String, v: f64) -> Self {
        GridVar {
            line: format!("{name} DOUBLE NDIM 0 # {text}"),
            value: GridValue::Dbl(v),
        }
    }

    /// An integer array defined with `n` values.
    pub fn ints(name: &str, n: i32, v: &'a [i32]) -> Self {
        GridVar {
            line: format!("{name} INTEGER NDIM 1 {n}"),
            value: GridValue::Ints(v),
        }
    }

    /// A double precision array defined with `n` values.
    pub fn dbls(name: &str, n: i32, v: &'a [f64]) -> Self {
        GridVar {
            line: format!("{name} DOUBLE NDIM 1 {n}"),
            value: GridValue::Dbls(v),
        }
    }

    /// The x (`k` 0) or y (`k` 1) values of the first `n` pairs of `v`.
    pub fn column(name: &str, n: i32, v: &'a [f64], k: usize) -> Self {
        GridVar {
            line: format!("{name} DOUBLE NDIM 1 {n}"),
            value: GridValue::Column(v, k, n.max(0) as usize),
        }
    }

    /// The x, y pairs of `nvert` vertices.
    pub fn vertices(nvert: i32, v: &'a [f64]) -> Self {
        GridVar {
            line: format!("VERTICES DOUBLE NDIM 2 2 {nvert}"),
            value: GridValue::Dbls(v),
        }
    }

    /// The vertex variables of a grid with cell centers for `n` cells:
    /// VERTICES, CELLX, CELLY, IAVERT, and JAVERT.
    pub fn vertex_vars(g: &GridFile<'a>, n: i32) -> [Self; 5] {
        [
            GridVar::vertices(g.nvert, g.vertices),
            GridVar::column("CELLX", n, g.cellxy, 0),
            GridVar::column("CELLY", n, g.cellxy, 1),
            GridVar::ints("IAVERT", n + 1, g.iavert),
            GridVar::ints("JAVERT", g.javert.len() as i32, g.javert),
        ]
    }
}

/// A text of `n` bytes: `s` padded with blanks (or cut), ending in a new line.
fn line(s: &str, n: usize) -> Vec<u8> {
    let mut b = vec![b' '; n];
    let k = s.len().min(n - 1);
    b[..k].copy_from_slice(&s.as_bytes()[..k]);
    b[n - 1] = b'\n';
    b
}

/// Write a binary grid file of `grid_type` with the variables `vars`, and
/// the CRS of `g` when it has one (version 2): the four header lines, the
/// definition of each variable, then the values of each.
pub fn write_grid_file<'a>(
    w: &mut impl Write,
    grid_type: &str,
    g: &GridFile<'a>,
    mut vars: Vec<GridVar<'a>>,
) -> io::Result<()> {
    const LENHDR: usize = 50;
    const LENTXT: usize = 100;
    let mut version = 1;
    if let Some(crs) = g.crs {
        version = 2;
        vars.push(GridVar {
            line: format!("CRS CHARACTER NDIM 1 {}", crs.len()),
            value: GridValue::Chars(crs),
        });
    }
    w.write_all(&line(&format!("GRID {grid_type}"), LENHDR))?;
    w.write_all(&line(&format!("VERSION {version}"), LENHDR))?;
    w.write_all(&line(&format!("NTXT {}", vars.len()), LENHDR))?;
    w.write_all(&line(&format!("LENTXT {LENTXT}"), LENHDR))?;
    for v in &vars {
        w.write_all(&line(&v.line, LENTXT))?;
    }
    for v in &vars {
        match v.value {
            GridValue::Int(i) => w.write_all(&i.to_ne_bytes())?,
            GridValue::Dbl(x) => w.write_all(&x.to_ne_bytes())?,
            GridValue::Ints(a) => {
                for i in a {
                    w.write_all(&i.to_ne_bytes())?;
                }
            }
            GridValue::Dbls(a) => {
                for x in a {
                    w.write_all(&x.to_ne_bytes())?;
                }
            }
            GridValue::Column(a, k, n) => {
                for i in 0..n {
                    w.write_all(&a[2 * i + k].to_ne_bytes())?;
                }
            }
            GridValue::Chars(c) => w.write_all(c)?,
        }
    }
    Ok(())
}

/// A user node (1-based) as the listing file names it (nodeu_to_string):
/// (k,i,j) in a DIS grid of `nrow` rows and `ncol` columns, (k,j) in a DISV
/// grid of `ncol` cells per layer, and (n) otherwise.
pub fn nodeu_to_string(distype: i32, nrow: usize, ncol: usize, nodeu: usize) -> String {
    match distype {
        DIS => {
            let ncpl = nrow * ncol;
            let k = (nodeu - 1) / ncpl + 1;
            let ij = nodeu - (k - 1) * ncpl;
            let i = (ij - 1) / ncol + 1;
            let j = ij - (i - 1) * ncol;
            format!("({k},{i},{j})")
        }
        DISV => {
            let k = (nodeu - 1) / ncol + 1;
            let j = nodeu - (k - 1) * ncol;
            format!("({k},{j})")
        }
        _ => format!("({nodeu})"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn highest_active_skips_inactive_cells() {
        // one column of three cells
        let g = Grid {
            nodes: 3,
            nlay: 3,
            nrow: 1,
            ncol: 1,
            ncpl: 1,
            nodeuser: &[],
            top: &[3.0, 2.0, 1.0],
            bot: &[2.0, 1.0, 0.0],
            area: &[1.0; 3],
            xc: &[],
            yc: &[],
            ia: &[1, 3, 6, 8],
            ja: &[1, 2, 2, 1, 3, 3, 2],
            jas: &[0, 1, 0, 1, 2, 0, 2],
            ihc: &[0, 0],
            cl1: &[],
            cl2: &[],
            hwva: &[],
            anglex: &[],
            cellxy: &[],
        };
        assert_eq!(g.highest_active(0, &[0, 0, 1]), 2);
        assert_eq!(g.highest_active(0, &[0, 1, 1]), 1);
        assert_eq!(g.highest_active(0, &[0, 0, 0]), 2);
        assert_eq!(g.highest_saturated(0, &[1.0, 0.0, 0.0]), 2);
        assert_eq!(g.vertical_vector(0, 1), ([0.0, 0.0, -1.0], 1.0));
        let mut nodereduced = [0; 4];
        let mut nodeuser = [0; 2];
        fill_node_maps(&[1, -1, 0, 1], &mut nodereduced, &mut nodeuser);
        assert_eq!((nodereduced, nodeuser), ([1, -1, 0, 2], [1, 4]));
    }

    #[test]
    fn grid_file_layout() {
        let g = GridFile {
            nodesuser: 2,
            iausr: &[1, 2, 3],
            crs: Some(b"EPSG:26916"),
            ..Default::default()
        };
        let vars = vec![GridVar::int("NODES", 2), GridVar::ints("IA", 3, g.iausr)];
        let mut out = Vec::new();
        write_grid_file(&mut out, "DISU", &g, vars).unwrap();
        assert_eq!(out.len(), 4 * 50 + 3 * 100 + 4 * 4 + 10);
        assert_eq!(&out[..9], b"GRID DISU");
        assert_eq!(out[49], b'\n');
        assert_eq!(&out[100..106], b"NTXT 3");
        assert_eq!(&out[200..224], b"NODES INTEGER NDIM 0 # 2");
        assert_eq!(&out[400..421], b"CRS CHARACTER NDIM 1 ");
        assert_eq!(&out[500..504], &2i32.to_ne_bytes());
        assert_eq!(&out[out.len() - 10..], b"EPSG:26916");
    }

    #[test]
    fn nodes_are_named_by_grid_type() {
        assert_eq!(nodeu_to_string(DIS, 2, 3, 11), "(2,2,2)");
        assert_eq!(nodeu_to_string(DISV, 1, 4, 6), "(2,2)");
        assert_eq!(nodeu_to_string(3, 1, 1, 6), "(6)");
    }
}
