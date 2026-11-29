import subprocess,sys,re,hashlib,difflib
R='/home/user/crypto'
bs=open(R+'/research/prime31_four_summand_20261122/native/f4-source/build.rs').read()
def sh(c,f): return subprocess.check_output(['git','-C',R,'show',f'{c}:{f}'])
def cur(f): return open(R+'/'+f,'rb').read()
def lit(s): return s.encode().decode('unicode_escape') if False else s
# parse extract() blocks
blocks=re.findall(r'extract\(\s*&root,\s*&out,\s*"([^"]+)",.*?&\[(.*?)\],\s*"[^"]+",\s*\)',bs,re.S)
def parse_ranges(t):
    out=[]
    for m in re.finditer(r'start:\s*"((?:[^"\\]|\\.)*)",\s*end:\s*"((?:[^"\\]|\\.)*)"',t,re.S):
        out.append(tuple(bytes(x,'utf8').decode('unicode_escape').encode('latin1').decode('utf8') for x in m.groups()))
    return out
def sel(b,rs):
    s=b.decode(); res=[]
    for a,e in rs:
        assert s.count(a)==1 and s.count(e)==1,(a,s.count(a),s.count(e))
        i=s.index(a);j=s.index(e);assert i<j;res.append(s[i:j])
    return res
for f,pc in [('src/cryptanalysis/glv_invariant_base.rs','442dd3e7ea'),('src/cryptanalysis/prime_fast.rs','1c6a3bfe94')]:
    rs=parse_ranges([t for p,t in blocks if p==f][0])
    print('##',f,len(rs),'ranges; pinned sha',hashlib.sha256(sh(pc,f)).hexdigest())
    A=sel(sh(pc,f),rs);B=sel(cur(f),rs)
    for k,(a,b) in enumerate(zip(A,B)):
        print('range',k,'bytes',len(a),len(b),'IDENTICAL' if a==b else 'DIFFERENT')
        if a!=b: sys.stdout.writelines(difflib.unified_diff(a.splitlines(1),b.splitlines(1),'pinned','current'))
