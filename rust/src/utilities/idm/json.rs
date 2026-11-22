//! JSON output of loaded input, for inspection and testing.

use std::fmt::Write;

use crate::utilities::idm::idm_load::Simulation;
use crate::utilities::idm::input_value::*;

fn esc(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            c if (c as u32) < 0x20 => write!(o, "\\u{:04x}", c as u32).unwrap(),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn num(v: f64) -> String {
    if v.is_finite() {
        format!("{v:?}")
    } else {
        "null".to_string()
    }
}

fn list<T>(v: &[T], f: impl Fn(&T) -> String) -> String {
    format!("[{}]", v.iter().map(f).collect::<Vec<_>>().join(","))
}

fn opt(v: &Option<u32>) -> String {
    v.map_or("null".to_string(), |x| x.to_string())
}

fn cellid(c: &Option<CellId>) -> String {
    match c {
        None => "null".to_string(),
        Some(CellId::Dis { layer, row, col }) => format!("[{layer},{row},{col}]"),
        Some(CellId::Disv { layer, cell }) => format!("[{layer},{cell}]"),
        Some(CellId::Disu { node }) => format!("[{node}]"),
    }
}

fn ts(t: &TsDouble) -> String {
    match t {
        TsDouble::Value(v) => num(*v),
        TsDouble::Series(s) => esc(s),
    }
}

fn signed(s: &SignedIndex) -> String {
    format!("{}{}", if s.negative { "-" } else { "" }, s.index)
}

fn column(c: &Column) -> String {
    match c {
        Column::Int(v) => list(v, |x| x.to_string()),
        Column::Index(v) => list(v, opt),
        Column::SignedIndex(v) => list(v, |s| esc(&signed(s))),
        Column::Double(v) => list(v, |x| num(*x)),
        Column::TsDouble(v) => list(v, ts),
        Column::Str(v) => list(v, |s| esc(s)),
        Column::CellId(v) => list(v, cellid),
        Column::DoubleN { width, data } => {
            list(&data.chunks(*width.max(&1)).collect::<Vec<_>>(), |r| {
                list(r, |x| num(*x))
            })
        }
        Column::TsDoubleN { width, data } => {
            list(&data.chunks(*width.max(&1)).collect::<Vec<_>>(), |r| {
                list(r, ts)
            })
        }
        Column::IntRagged(v) => list(v, |r| list(r, |x| x.to_string())),
        Column::IndexRagged(v) => list(v, |r| list(r, opt)),
        Column::SignedIndexRagged(v) => list(v, |r| list(r, |s| esc(&signed(s)))),
        Column::Setting(v) => list(v, |s| {
            format!(
                "{{\"tag\":{},\"values\":{}}}",
                esc(s.tag),
                list(&s.values, |(_, v)| value(v))
            )
        }),
    }
}

fn value(v: &Value) -> String {
    match v {
        Value::Keyword => "true".to_string(),
        Value::Int(i) => i.to_string(),
        Value::Index(i) => opt(i),
        Value::SignedIndex(s) => esc(&signed(s)),
        Value::Double(d) => num(*d),
        Value::TsDouble(t) => ts(t),
        Value::Str(s) => esc(s),
        Value::Strings(s) => list(s, |x| esc(x)),
        Value::CellId(c) => cellid(&Some(*c)),
        Value::IntArray(a) => format!(
            "{{\"shape\":{},\"data\":{}}}",
            list(&a.shape, |x| x.to_string()),
            list(&a.data, |x| x.to_string())
        ),
        Value::IndexArray(a) => format!(
            "{{\"shape\":{},\"data\":{}}}",
            list(&a.shape, |x| x.to_string()),
            list(&a.data, opt)
        ),
        Value::DoubleArray(a) => format!(
            "{{\"shape\":{},\"data\":{}}}",
            list(&a.shape, |x| x.to_string()),
            list(&a.data, |x| num(*x))
        ),
        Value::Netcdf => "\"NETCDF\"".to_string(),
        Value::Record(r) => format!(
            "{{{}}}",
            r.iter()
                .map(|(p, v)| format!("{}:{}", esc(p.tag), value(v)))
                .collect::<Vec<_>>()
                .join(",")
        ),
        Value::Table(t) => format!(
            "{{\"nrow\":{},\"columns\":{{{}}}}}",
            t.nrow,
            t.columns
                .iter()
                .map(|(p, c)| format!("{}:{}", esc(p.tag), column(c)))
                .collect::<Vec<_>>()
                .join(",")
        ),
    }
}

/// One component as JSON; repeated tags in a block become a list.
pub fn component(c: &ComponentInput) -> String {
    let blocks = c
        .blocks
        .iter()
        .map(|b| {
            let mut tags: Vec<&str> = Vec::new();
            for (p, _) in &b.values {
                if !tags.contains(&p.tag) {
                    tags.push(p.tag);
                }
            }
            let fields = tags
                .iter()
                .map(|t| {
                    let vs: Vec<&Value> = b
                        .values
                        .iter()
                        .filter(|(p, _)| p.tag == *t)
                        .map(|(_, v)| v)
                        .collect();
                    let s = if vs.len() == 1 {
                        value(vs[0])
                    } else {
                        list(&vs, |v| value(v))
                    };
                    format!("{}:{s}", esc(t))
                })
                .collect::<Vec<_>>()
                .join(",");
            let header = b.header.as_deref().map_or("null".to_string(), esc);
            format!(
                "{{\"name\":{},\"index\":{},\"header\":{header},\"values\":{{{fields}}}}}",
                esc(b.name),
                opt(&b.index)
            )
        })
        .collect::<Vec<_>>()
        .join(",");
    format!(
        "{{\"component\":{},\"subcomponent\":{},\"name\":{},\"blocks\":[{blocks}],\"children\":{}}}",
        esc(c.def.component),
        esc(c.def.subcomponent),
        esc(&c.name),
        list(&c.children, component)
    )
}

/// Start a new line at the given depth.
fn newline(out: &mut String, depth: usize) {
    out.push('\n');
    for _ in 0..depth {
        out.push_str("  ");
    }
}

/// Indent JSON written by this module: each object field on its own line,
/// and each array on one line unless it holds objects, so two outputs can
/// be compared with a line diff.
pub fn pretty(json: &str) -> String {
    let chars: Vec<char> = json.chars().collect();
    let mut out = String::new();
    let mut depth = 0;
    // for each open object or array, whether its items go on their own lines
    let mut on_lines: Vec<bool> = Vec::new();
    let mut in_string = false;
    let mut escaped = false;
    for (i, &c) in chars.iter().enumerate() {
        if in_string {
            out.push(c);
            if escaped {
                escaped = false;
            } else if c == '\\' {
                escaped = true;
            } else if c == '"' {
                in_string = false;
            }
            continue;
        }
        match c {
            '"' => {
                in_string = true;
                out.push(c);
            }
            '{' | '[' => {
                let next = chars.get(i + 1).copied();
                let empty = next == Some('}') || next == Some(']');
                let lines = !empty && (c == '{' || next == Some('{'));
                on_lines.push(lines);
                out.push(c);
                if lines {
                    depth += 1;
                    newline(&mut out, depth);
                }
            }
            '}' | ']' => {
                if on_lines.pop() == Some(true) {
                    depth -= 1;
                    newline(&mut out, depth);
                }
                out.push(c);
            }
            ',' => {
                out.push(c);
                if on_lines.last() == Some(&true) {
                    newline(&mut out, depth);
                } else {
                    out.push(' ');
                }
            }
            ':' => out.push_str(": "),
            _ => out.push(c),
        }
    }
    out.push('\n');
    out
}

/// Whole simulation as JSON.
pub fn simulation(s: &Simulation) -> String {
    let models = list(&s.models, |m| {
        format!(
            "{{\"name\":{},\"mtype\":{},\"nam\":{},\"packages\":{}}}",
            esc(&m.name),
            esc(&m.mtype),
            component(&m.nam),
            list(&m.packages, component)
        )
    });
    format!(
        "{{\"nam\":{},\"tdis\":{},\"solutions\":{},\"exchanges\":{},\"models\":{models}}}",
        component(&s.nam),
        component(&s.tdis),
        list(&s.solutions, component),
        list(&s.exchanges, component)
    )
}
