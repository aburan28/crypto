//! Small JSON helpers over `serde_json::Value`.
use serde_json::{json, Value};

/// A JSON object preserving insertion (alphabetical) order of its keys.
pub type Obj = serde_json::Map<String, Value>;

pub fn obj() -> Obj {
    Obj::new()
}
pub fn arr(items: impl IntoIterator<Item = Value>) -> Value {
    Value::Array(items.into_iter().collect())
}
pub fn ops_json(o: &crate::ledger::Ops) -> Value {
    json!({
        "field_add": o.f_add, "field_mul": o.f_mul, "field_sq": o.f_sq, "field_inv": o.f_inv,
        "group_add": o.g_add, "group_double": o.g_double, "group_mul": o.g_mul, "group_combine": o.g_combine,
        "hash_probes": o.hash_probes, "rank_ops": o.rank_ops, "other": o.other,
        "field_mul_sq": o.field_mul_sq(), "group_ops": o.group_ops(), "total": o.total()
    })
}
pub fn ledger_json() -> Value {
    let s = crate::ledger::snapshot();
    let mut m = obj();
    for (i, p) in crate::ledger::PHASES.iter().enumerate() {
        m.insert(crate::ledger::name(*p).into(), ops_json(&s[i]));
    }
    m.insert("sum".into(), ops_json(&crate::ledger::sum()));
    Value::Object(m)
}
pub fn write(path: &std::path::Path, v: &Value) -> std::io::Result<()> {
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir)?;
    }
    std::fs::write(path, serde_json::to_string_pretty(v)? + "\n")
}
