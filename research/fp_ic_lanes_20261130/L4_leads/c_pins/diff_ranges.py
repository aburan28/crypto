#!/usr/bin/env python3
"""L4(c): for every extract() in f4-source/build.rs, select the build script's byte ranges from the pinned
blob (git history, /tmp/L4/hist.git) and from the working tree, report identical/different, write unified diffs."""
import subprocess,re,sys,difflib,hashlib,os
R='/home/user/crypto'; H='/tmp/L4/hist.git'
OUT=os.path.dirname(os.path.abspath(__file__))
bs=open(R+'/research/prime31_four_summand_20261122/native/f4-source/build.rs').read()
PIN={'src/cryptanalysis/ic_boundary.rs':'0172387735','src/cryptanalysis/semaev_prime_poly.rs':'bb3f756f6e',
 'src/cryptanalysis/glv_invariant_base.rs':'d4f4dc3799','src/cryptanalysis/prime_fast.rs':'1c6a3bfe94'}
blocks=re.findall(r'extract\(\s*&root,\s*&out,\s*"([^"]+)",.*?&\[(.*?)\],\s*"[^"]+",\s*\)',bs,re.S)
def unesc(x): return bytes(x,'utf8').decode('unicode_escape').encode('latin1').decode('utf8')
def ranges(t): return [(unesc(a),unesc(b)) for a,b in re.finditer(r'start:\s*"((?:[^"\\]|\\.)*)",\s*end:\s*"((?:[^"\\]|\\.)*)"',t,re.S) and [m.groups() for m in re.finditer(r'start:\s*"((?:[^"\\]|\\.)*)",\s*end:\s*"((?:[^"\\]|\\.)*)"',t,re.S)]]
def sel(s,rs):
    r=[]
    for a,e in rs:
        assert s.count(a)==1 and s.count(e)==1,(a[:40],s.count(a),s.count(e)); i,j=s.index(a),s.index(e); assert i<j; r.append(s[i:j])
    return r
for f,c in PIN.items():
    rs=ranges([t for p,t in blocks if p==f][0])
    old=subprocess.check_output(['git','-C',H,'show',f'{c}:{f}']).decode(); new=open(f'{R}/{f}').read()
    print(f'## {f} pinned@{c} sha {hashlib.sha256(old.encode()).hexdigest()[:12]} current sha {hashlib.sha256(new.encode()).hexdigest()[:12]} ranges={len(rs)}')
    for k,(a,b) in enumerate(zip(sel(old,rs),sel(new,rs))):
        print(f' range {k}: {len(a)} -> {len(b)} bytes', 'IDENTICAL' if a==b else 'DIFFERENT')
        if a!=b: open(f'{OUT}/range_diff_{os.path.basename(f)}_{k}.diff','w').writelines(difflib.unified_diff(a.splitlines(1),b.splitlines(1),'pinned','current'))
