#!/usr/bin/env python3
"""Run a command in its own session; poll total RSS of the process tree every 0.5 s from /proc;
SIGKILL the tree when it exceeds LIMIT_KIB (5 GiB). Writes <name>.meta.json and <name>.rss.csv (t_s,rss_kib).
usage: watchdog.py NAME LIMIT_GIB cmd... (stdout/stderr go to NAME.stdout/NAME.stderr)"""
import json, os, signal, subprocess, sys, time
name, lim, cmd = sys.argv[1], float(sys.argv[2]), sys.argv[3:]
LIM = int(lim * 1024 * 1024)
def tree_rss(pid):
    tot = 0; pids = [pid]; seen = set()
    while pids:
        q = pids.pop()
        if q in seen: continue
        seen.add(q)
        try:
            for l in open(f'/proc/{q}/status'):
                if l.startswith('VmRSS:'): tot += int(l.split()[1])
            for t in os.listdir(f'/proc/{q}/task'):
                try: pids += [int(x) for x in open(f'/proc/{q}/task/{t}/children').read().split()]
                except OSError: pass
        except OSError: pass
    return tot
t0 = time.time()
p = subprocess.Popen(cmd, stdout=open(name + '.stdout', 'w'), stderr=open(name + '.stderr', 'w'), start_new_session=True)
peak = 0; killed = False; csv = open(name + '.rss.csv', 'w'); last = 0
while p.poll() is None:
    r = tree_rss(p.pid); peak = max(peak, r)
    t = time.time() - t0
    if t - last >= 5: csv.write(f'{t:.1f},{r}\n'); csv.flush(); last = t
    if r > LIM:
        killed = True; os.killpg(p.pid, signal.SIGKILL); break
    time.sleep(0.5)
p.wait()
json.dump({'cmd': ' '.join(cmd), 'wall_s': round(time.time() - t0, 2), 'peak_rss_kib_polled': peak, 'limit_kib': LIM,
           'killed_by_watchdog': killed, 'exit': p.returncode}, open(name + '.meta.json', 'w'), indent=1)
