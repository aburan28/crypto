#!/usr/bin/env python3
"""Render the exp5 outputs as the markdown table of the README (section 6)."""
import re, sys

def parse(path):
    out = []
    cfg = None
    for ln in open(path):
        if ln.startswith('['):
            m = re.search(r'\[(.*?)\].*?d=(\d+)\s+l=(\d+).*?rows=(\d+)\s+coarse=(\w+)', ln)
            cfg = {'label': m.group(1), 'd': int(m.group(2)), 'l': int(m.group(3)),
                   'rows': int(m.group(4)), 'coarse': m.group(5) == 'True', 'classes': {}, 'env': {}}
            out.append(cfg)
        elif ln.startswith('      '):
            m = re.match(r'\s+(\S+)\s+rows=(\d+)\s+max=(\d+)\s+e=\s*([-\d.]+)', ln)
            if m:
                cfg['classes'][m.group(1)] = (int(m.group(2)), int(m.group(3)), float(m.group(4)))
                continue
            m = re.match(r'\s+envelope check, cf rows: max \(actual / P\) = ([\d.]+) at .*: actual (\d+), P (\d+)', ln)
            if m:
                cfg['env']['cf'] = (float(m.group(1)), int(m.group(2)))
                continue
            m = re.match(r'\s+generic rows \(coarse regime\): max actual / 2\^\(b/2\) = ([\d.]+).*: actual (\d+)', ln)
            if m:
                cfg['env']['gen'] = (float(m.group(1)), int(m.group(2)))
    return out

p1, p2 = sys.argv[1], sys.argv[2]
A, B = parse(p1), parse(p2)
print("| configuration | d | ℓ | generic rows | generic max | e | top flagged class | max | e |")
print("|---|---|---|---|---|---|---|---|---|")
for a, b in zip(A, B):
    def gp(c):
        g = c['classes'].get('generic')
        return g
    ga, gb = gp(a), gp(b)
    flag = [(k, v) for k, v in a['classes'].items() if k != 'generic']
    top = max(flag, key=lambda kv: kv[1][1]) if flag else None
    def fmt(g):
        return f"{g[0]:,} / {g[1]:,} / {g[2]:.3f}" if g else "—"
    gen = f"{a['classes'].get('generic', (0,0,0))[0]:,}" if ga else "0"
    mx = f"{ga[1]:,}" if ga else "—"
    e = f"{ga[2]:.3f}" if ga else "—"
    if top:
        ts = f"{top[0]} ({top[1][0]:,})"
        tm = f"{top[1][1]:,}"
        te = f"{top[1][2]:.3f}"
    else:
        ts = tm = te = "—"
    print(f"| {a['label']} | {a['d']} | {a['l']} | {gen} | {mx} | {e} | {ts} | {tm} | {te} |")
print()
for a, b in zip(A, B):
    print(f"{a['label']}: p = 65521 envelope: {a['env']}; p = 65267 envelope: {b['env']}")
