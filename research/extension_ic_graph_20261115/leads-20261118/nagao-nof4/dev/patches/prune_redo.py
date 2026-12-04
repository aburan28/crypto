# DEV follow-up (apply after prune.py, prune_done.py): (1) a pruned step short of the
# recorded rank is redone with all its trace rows, and the rest of that replay is not
# pruned (no trace mismatch, no full F4); the wasted pruned attempt stays counted.
# (2) certification replays that disagree restart the certification (K consecutive
# agreeing replays) instead of disabling pruning.
import sys
fn=sys.argv[1]; s=open(fn).read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)==cnt,(a[:70],s.count(a)); s=s.replace(a,b)
rep("""        } else {
            st.broken = true;
            eprintln!("PRUNE broken: live masks differ between certification replays");
        }""","""        } else {
            st.steps = pending.to_vec();
            st.builds = 1;
            eprintln!("PRUNE recertify: live masks differ between certification replays");
        }""")
rep("""    let mut prune_active: Option<Vec<(Vec<bool>, usize)>> = None;""","""    let mut prune_active: Option<Vec<(Vec<bool>, usize)>> = None;
    let mut prune_redo = false;""")
rep("""            let mask = prune_active.as_ref().and_then(|v| v.get(replay_step)).cloned();""","""            let mask = if prune_redo { None } else { prune_active.as_ref().and_then(|v| v.get(replay_step)).cloned() };""")
rep("""                    if pivots.len() != r {
                        PRUNE_STATS.with(|c| { let mut v = c.get(); v.1 += 1; c.set(v); });
                        eprintln!("PRUNE fallback: step {} rank {} != recorded {}", replay_step, pivots.len(), r);
                        mismatch = true;
                        trace = TraceMode::Off;
                    }""","""                    if pivots.len() != r {
                        PRUNE_STATS.with(|c| { let mut v = c.get(); v.1 += 1; c.set(v); });
                        eprintln!("PRUNE redo: step {} rank {} != recorded {}", replay_step, pivots.len(), r);
                        // nothing of this step is in the basis yet: redo it with every trace row
                        replay_step -= 1;
                        prune_redo = true;
                        continue;
                    }""")
open(fn,"w").write(s); print("ok")
