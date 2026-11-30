"""Administrative malformed-input fixtures; no curve arithmetic."""
from pathlib import Path
import json,sys
source,out=map(Path,sys.argv[1:]);assert not out.exists();out.mkdir()
original=json.loads(source.read_text())
for name in ['source-query-in-parameters','unknown-scalar','origin-extra-fields','outside-field','nondecimal']:
 v=json.loads(json.dumps(original))
 c=v['cases'][0]
 if name=='source-query-in-parameters':c['parameters']['points']=[['0','0']]
 elif name=='unknown-scalar':c['points'][1]['scalar']='1'
 elif name=='origin-extra-fields':c['points'][0]['coordinates']=['0','0','1','0']
 elif name=='outside-field':c['points'][1]['coordinates'][0]=c['parameters']['p']
 else:c['points'][1]['coordinates'][2]='-1'
 (out/(name+'.json')).write_text(json.dumps(v,indent=2)+'\n')
