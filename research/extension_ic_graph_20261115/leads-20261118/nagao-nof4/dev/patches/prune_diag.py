# DEV (apply after prune.py): stderr diagnostics for activation and fallbacks (uncharged, no arithmetic).
import sys
fn=sys.argv[1]; s=open(fn).read()
a="""        if st.steps.as_slice() == pending {
            st.builds += 1;
        } else {
            st.broken = true;
        }"""
b="""        if st.steps.as_slice() == pending {
            st.builds += 1;
            if st.builds == prune_cert() {
                let live: usize = st.steps.iter().map(|(m, _)| m.iter().filter(|&&x| x).count()).sum();
                let all: usize = st.steps.iter().map(|(m, _)| m.len()).sum();
                eprintln!("PRUNE active after {} replays: {} of {} trace rows live, ranks {:?}", st.builds, live, all, st.steps.iter().map(|x| x.1).collect::<Vec<_>>());
            }
        } else {
            st.broken = true;
            eprintln!("PRUNE broken: live masks differ between certification replays");
        }"""
assert s.count(a)==1; s=s.replace(a,b)
a="""                        PRUNE_STATS.with(|c| { let mut v = c.get(); v.1 += 1; c.set(v); });"""
b="""                        PRUNE_STATS.with(|c| { let mut v = c.get(); v.1 += 1; c.set(v); });
                        eprintln!("PRUNE fallback: step {} rank {} != recorded {}", replay_step, pivots.len(), r);"""
assert s.count(a)==1; s=s.replace(a,b)
open(fn,"w").write(s); print("ok")
