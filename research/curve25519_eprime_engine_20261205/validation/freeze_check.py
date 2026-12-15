#!/usr/bin/env python3
"""FREEZE check (validator's own code; independent of validate.py and of the study's analyse.py).
usage: freeze_check.py <repo> <cells_dir_extracted_from_final_commit> <out.json>
1. committer time of the freeze commit from git itself;
2. sha256 of the five frozen files from `git show <freeze>:path`, from `git show <final>:path`, and from the working tree,
   against FREEZE.sha256 read from the freeze commit;
3. every cell's ext.started_utc strictly after the freeze committer time (parsed datetimes, not strings);
4. cells/ absent from the freeze commit tree; no cell file modified or deleted after it was added."""
import datetime as dt, glob, hashlib, json, os, subprocess, sys

REPO, CELLS, OUT = sys.argv[1], sys.argv[2], sys.argv[3]
FREEZE, FINAL = "dc7ebbfb49", "febaf1d39d"
S = "research/curve25519_eprime_engine_20261205"


def git(*a, raw=False):
    r = subprocess.run(["git", "-C", REPO, *a], capture_output=True, check=True)
    return r.stdout if raw else r.stdout.decode()


R = {"freeze_commit": git("rev-parse", FREEZE).strip(), "final_commit": git("rev-parse", FINAL).strip()}
cit = git("show", "-s", "--format=%cI", FREEZE).strip()
ait = git("show", "-s", "--format=%aI", FREEZE).strip()
ft = dt.datetime.fromisoformat(cit).astimezone(dt.timezone.utc)
R["freeze_committer_time_iso"] = cit; R["freeze_author_time_iso"] = ait; R["freeze_committer_time_utc"] = ft.isoformat()
R["working_tree_head"] = git("rev-parse", "HEAD").strip()

rec = {}
for line in git("show", f"{FREEZE}:{S}/FREEZE.sha256").splitlines():
    h, name = line.split()
    rec[name] = h
R["FREEZE.sha256_entries"] = rec
expect = ["PROTOCOL.md", "run_cells.py", "analyse.py", "control_check.py", "l3_baselines.json"]
assert sorted(rec) == sorted(expect), rec
hs = {}
for f in expect:
    a = hashlib.sha256(git("show", f"{FREEZE}:{S}/{f}", raw=True)).hexdigest()
    b = hashlib.sha256(git("show", f"{FINAL}:{S}/{f}", raw=True)).hexdigest()
    wpath = os.path.join(REPO, S, f)
    c = hashlib.sha256(open(wpath, "rb").read()).hexdigest()
    hs[f] = {"recorded": rec[f], "freeze_commit": a, "final_commit": b, "working_tree": c,
             "all_match": a == rec[f] == b == c}
R["hashes"] = hs
R["all_hashes_match"] = all(v["all_match"] for v in hs.values())

late, early, n = [], [], 0
firsts = []
for f in sorted(glob.glob(os.path.join(CELLS, "*.json"))):
    c = json.load(open(f))
    s = c["ext"]["started_utc"]           # [] index: KeyError if absent
    t = dt.datetime.fromisoformat(s.replace("Z", "+00:00"))
    assert t.tzinfo is not None, f
    n += 1
    firsts.append((t, os.path.basename(f)))
    if not t > ft:
        early.append((os.path.basename(f), s))
firsts.sort()
R["n_cells_checked"] = n
R["n_not_after_freeze"] = len(early); R["not_after_freeze"] = early[:10]
R["earliest_started"] = (firsts[0][1], firsts[0][0].isoformat())
R["latest_started"] = (firsts[-1][1], firsts[-1][0].isoformat())
R["earliest_minus_freeze_seconds"] = (firsts[0][0] - ft).total_seconds()

R["cells_dir_in_freeze_tree_entries"] = len([l for l in git("ls-tree", FREEZE, f"{S}/cells").splitlines() if l.strip()])
mod = git("log", "--diff-filter=M", "--name-only", "--format=", f"{FREEZE}..{FINAL}", "--", f"{S}/cells").split()
dele = git("log", "--diff-filter=D", "--name-only", "--format=", f"{FREEZE}..{FINAL}", "--", f"{S}/cells").split()
R["cell_files_modified_after_added"] = sorted(set(mod)); R["cell_files_deleted"] = sorted(set(dele))
R["ok"] = (R["all_hashes_match"] and R["n_not_after_freeze"] == 0 and R["cells_dir_in_freeze_tree_entries"] == 0
           and not mod and not dele)
json.dump(R, open(OUT, "w"), indent=1)
print(json.dumps(R, indent=1))
