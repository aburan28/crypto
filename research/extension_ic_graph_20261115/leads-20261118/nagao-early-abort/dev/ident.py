# ident.py A.det.json B.det.json : compare identity fields (solution chain, rows, scalar, accepted_at, processed, tau) and counted window
import json,sys,gzip,hashlib
def ld(f): return json.load(gzip.open(f) if f.endswith('.gz') else open(f))
K=('chain_at_end','rows','scalar','accepted_at','processed','tau','tau1','verified','full_rows','l1_rows','trace')
a,b=ld(sys.argv[1]),ld(sys.argv[2])
ha=hashlib.sha256(json.dumps({k:a.get(k) for k in K},sort_keys=True).encode()).hexdigest()[:16]
hb=hashlib.sha256(json.dumps({k:b.get(k) for k in K},sort_keys=True).encode()).hexdigest()[:16]
diff=[k for k in K if a.get(k)!=b.get(k)]
ca,cb=int(a['counted']['window_bitops']),int(b['counted']['window_bitops'])
na,nb=int(a['counted']['components']['nagao']['bitops']),int(b['counted']['components']['nagao']['bitops'])
print(json.dumps({"id_hash_a":ha,"id_hash_b":hb,"identical":not diff,"diff_fields":diff,"window_a":ca,"window_b":cb,"R_window":cb/ca,"nagao_a":na,"nagao_b":nb,"R_nagao":nb/na}))
