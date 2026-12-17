//! Read-only, call-local counter partition. No arithmetic or clocks live here.
//! Each embedding owns its TLS independently; origins/units are never combined.
use std::{
    cell::{Cell, RefCell},
    marker::PhantomData,
    rc::Rc,
};
pub type Counts = [u64; 4];
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Event {
    pub id: usize,
    pub parent: Option<usize>,
    pub name: &'static str,
    pub inclusive: Counts,
    pub exclusive: Counts,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Snapshot {
    pub valid: bool,
    pub fault: Option<&'static str>,
    pub totals: Counts,
    pub open_frames: usize,
    pub events: Vec<Event>,
}
struct Frame {
    id: usize,
    parent: Option<usize>,
    name: &'static str,
    before: Counts,
    children: Counts,
}
struct Context {
    token: u64,
    read: fn() -> Counts,
    stack: Vec<Frame>,
    events: Vec<Event>,
    next_id: usize,
    fault: Option<&'static str>,
}
thread_local! {
    static SESSION: RefCell<Option<Context>> = const { RefCell::new(None) };
    static GENERATION: Cell<u64> = const { Cell::new(0) };
}
pub fn is_collecting() -> bool {
    SESSION.with(|s| s.borrow().is_some())
}
pub fn invalidate(reason: &'static str) {
    SESSION.with(|s| {
        if let Some(c) = s.borrow_mut().as_mut() {
            c.fault.get_or_insert(reason);
        }
    });
}
fn subtract(a: Counts, b: Counts) -> Option<Counts> {
    let mut out = [0; 4];
    for i in 0..4 {
        out[i] = a[i].checked_sub(b[i])?;
    }
    Some(out)
}
pub struct Guard {
    token: Option<(u64, usize)>,
    _local: PhantomData<Rc<()>>,
}
pub fn enter(name: &'static str) -> Guard {
    let token = SESSION.with(|s| {
        let mut s = s.borrow_mut();
        let c = s.as_mut()?;
        if name.is_empty() || name.len() > 96 || c.stack.len() >= 64 || c.next_id >= 8192 {
            c.fault.get_or_insert("phase_limit");
            return None;
        }
        let id = c.next_id;
        c.next_id += 1;
        let parent = c.stack.last().map(|f| f.id);
        c.stack.push(Frame {
            id,
            parent,
            name,
            before: (c.read)(),
            children: [0; 4],
        });
        Some((c.token, id))
    });
    Guard {
        token,
        _local: PhantomData,
    }
}
impl Drop for Guard {
    fn drop(&mut self) {
        let Some((token, id)) = self.token.take() else {
            return;
        };
        SESSION.with(|s| {
            let mut s = s.borrow_mut();
            let Some(c) = s.as_mut() else {
                return;
            };
            if c.token != token {
                c.fault.get_or_insert("foreign_guard");
                return;
            }
            if c.stack.last().map(|f| f.id) != Some(id) {
                c.fault.get_or_insert("non_lifo_guard");
                return;
            }
            let f = c.stack.pop().unwrap();
            let inclusive = subtract((c.read)(), f.before).unwrap_or_else(|| {
                c.fault.get_or_insert("counter_decreased");
                [0; 4]
            });
            let exclusive = subtract(inclusive, f.children).unwrap_or_else(|| {
                c.fault.get_or_insert("children_exceed_parent");
                [0; 4]
            });
            if let Some(parent) = c.stack.last_mut() {
                for (p, child) in parent.children.iter_mut().zip(inclusive) {
                    *p = p.checked_add(child).unwrap_or_else(|| {
                        c.fault.get_or_insert("counter_overflow");
                        u64::MAX
                    });
                }
            }
            c.events.push(Event {
                id,
                parent: f.parent,
                name: f.name,
                inclusive,
                exclusive,
            });
        });
    }
}
/// Reader must be side-effect-free and count exactly one declared origin.
/// Panic resets the TLS; escaped/misordered guards refuse partition admission.
pub fn collect<T>(read: fn() -> Counts, work: impl FnOnce() -> T) -> (T, Snapshot) {
    assert!(!is_collecting(), "nested field-ledger session");
    let token = GENERATION.with(|g| {
        let n = g.get().checked_add(1).expect("generation overflow");
        g.set(n);
        n
    });
    SESSION.with(|s| {
        *s.borrow_mut() = Some(Context {
            token,
            read,
            stack: Vec::new(),
            events: Vec::new(),
            next_id: 0,
            fault: None,
        })
    });
    struct Reset;
    impl Drop for Reset {
        fn drop(&mut self) {
            SESSION.with(|s| *s.borrow_mut() = None);
        }
    }
    let _reset = Reset;
    let root = enter("complete");
    let result = work();
    drop(root);
    let mut c = SESSION.with(|s| s.borrow_mut().take().unwrap());
    if !c.stack.is_empty() {
        c.fault.get_or_insert("escaped_guard");
    }
    c.events.sort_by_key(|e| e.id);
    let totals = c
        .events
        .first()
        .filter(|e| e.id == 0)
        .map_or([0; 4], |e| e.inclusive);
    let snapshot = Snapshot {
        valid: c.fault.is_none(),
        fault: c.fault,
        totals,
        open_frames: c.stack.len(),
        events: c.events,
    };
    (result, snapshot)
}

#[cfg(test)]
mod tests {
    use super::*;
    thread_local! {static OPS:Cell<Counts>=const{Cell::new([0;4])};}
    fn read() -> Counts {
        OPS.with(Cell::get)
    }
    fn set(v: Counts) {
        OPS.with(|c| c.set(v));
    }
    fn add(v: u64) {
        OPS.with(|c| {
            let mut a = c.get();
            a[0] += v;
            c.set(a);
        });
    }
    #[test]
    fn nested_exclusives_reconcile() {
        set([0; 4]);
        let (_, s) = collect(read, || {
            add(2);
            {
                let _a = enter("a");
                add(3);
                {
                    let _b = enter("b");
                    add(5);
                }
                add(7);
            }
            add(11);
        });
        assert!(s.valid);
        assert_eq!(s.totals, [28, 0, 0, 0]);
        assert_eq!(s.events.iter().map(|e| e.exclusive[0]).sum::<u64>(), 28);
        assert_eq!(
            s.events.iter().map(|e| e.exclusive[0]).collect::<Vec<_>>(),
            [13, 10, 5]
        );
    }
    #[test]
    fn inactive_scope_does_not_create_session() {
        drop(enter("inactive"));
        assert!(!is_collecting());
    }
    #[test]
    fn nested_and_panicking_calls_reset() {
        assert!(std::panic::catch_unwind(|| collect(read, || collect(read, || ()))).is_err());
        assert!(!is_collecting());
        assert!(collect(read, || 7).1.valid);
    }
    #[test]
    fn decreasing_counter_refuses() {
        set([9; 4]);
        let (_, s) = collect(read, || set([0; 4]));
        assert!(!s.valid);
        assert_eq!(s.fault, Some("counter_decreased"));
    }
    #[test]
    fn escaped_and_foreign_guards_refuse() {
        let (g, s) = collect(read, || enter("escaped"));
        assert!(!s.valid);
        let (_, next) = collect(read, || drop(g));
        assert!(!next.valid);
        assert_eq!(next.fault, Some("foreign_guard"));
        assert!(collect(read, || ()).1.valid);
    }
    #[test]
    fn non_lifo_and_caps_refuse_without_math_changes() {
        let (_, s) = collect(read, || {
            let a = enter("a");
            let b = enter("b");
            drop(a);
            drop(b);
        });
        assert!(!s.valid);
        set([0; 4]);
        let (_, s) = collect(read, || {
            for _ in 0..8200 {
                let _g = enter("item");
                add(1);
            }
        });
        assert!(!s.valid);
        assert_eq!(s.totals[0], 8200);
    }
}
