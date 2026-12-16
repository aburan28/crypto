"""Recheck all panel invariants and aggregate the exact evidence."""
from pathlib import Path
from collections import Counter

lines=Path(__file__).with_name('panel38.txt').read_text().splitlines()
cols=lines[0].split()
totals={k:Counter() for k in ('control','anchor','pair','all')}
for line in lines[1:]:
    if line.startswith('fixture'):
        continue
    row=dict(zip(cols,line.split(),strict=True))
    mode=row.pop('mode')
    c=Counter({k:int(v) for k,v in row.items()})
    assert c['L']==6*c['n']
    assert c['valid']==c['raw']-c['reject']
    assert c['hit']==c['kept']+c['badfirst']
    assert c['private']+c['kept']==c['literal']
    assert c['literal']+c['reuse']==c['kept']*dict(control=1+3*c['m'],anchor=13,pair=21)[mode]
    assert c['after']<=c['g']<=c['union_g']<=1
    for prefix in ('','union_'):
        assert c[prefix+'g']==bool(c[prefix+'active'])==bool(c[prefix+'lift'])
    c.update(dict(panels=1,empty=int(not c['kept']),no_g=int(bool(c['kept']) and not c['g']),
                  rank_gains=int(c['union_rank']>c['rank'])))
    totals[mode].update(c)
    totals['all'].update(c)
names='panels draws singleton L hit raw reject valid badfirst kept fed reuse literal private empty no_g g after active lift rank_gains union_g union_active union_lift'.split()
print('mode',*names)
for mode,c in totals.items():
    assert c['panels']==(48 if mode=='all' else 16)
    print(mode,*(c[s] for s in names))
