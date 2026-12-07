"""Render recorded native search counters; no cryptographic computation."""
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
here=Path(__file__).resolve().parent
v=json.loads((here/'plot-input.json').read_text())
fig, axes=plt.subplots(1,2,figsize=(9,3.2),layout='constrained')
for ax,labels,keys,title in [(axes[0],['q draws','q primes','splitting q'],['q_draws','q_primes','splitting_q'],'Subgroup sampling'),(axes[1],['degree tests','degree primes','field primes'],['degree_candidates','degree_primes','field_primes'],'Degree/field search')]:
    values=[v['work'][k] for k in keys]
    bars=ax.bar(labels,values,color=['#286484','#46856c','#9c6b30'])
    ax.bar_label(bars,padding=3)
    ax.set_ylabel('Recorded count (one fixed-seed run)')
    ax.set_title(title)
    ax.set_ylim(0,max(values)*1.2)
fig.suptitle('generate-a: native42-bit coordinate search, seed2026113042')
for ext in ['svg','pdf','png']:
    fig.savefig(here/f'search-counts.{ext}',dpi=150)
