"""Rebuild inputs using the physical coordinate order, test the unexamined files first."""
from pathlib import Path
import json,hashlib,subprocess,time,sys
import numpy as np
f=Path('finish49')
def load(p):return json.loads(p.read_text())
def source(z):
 p,r=z['pred'],z['rad']
 assert p.shape==(1499,12) and r.shape==(1499,) and not p[-1].any()
 data=np.c_[p,r]
 rows=np.zeros((250,7,13))
 rows[:,0,:]=data[3]
 rows[0,[1,5,6],:]=data[[0,2,1]]
 rows[1:,1:,:]=data[4:-1].reshape(249,6,13)
 return ''.join(' '.join(format(x,'.17g') for x in row)+'\n' for row in rows.reshape(250,91)).encode()
def inventory():
 a={z['path']:z['sha256'] for q in f.glob('*-check.json') for z in load(q)['panels']}
 b={s:h for q in f.glob('*-guard.json') for s,h in load(q)}
 for i in [37,550,620,770,906]:
    p=load(f/f'section{i}.json')['path'];a[p]=b[p]
 assert len(a)==763 and len(b)==253 and b.items()<=a.items()
 return a,b
def replay(batch,j,n):
 a,b=inventory()
 paths=sorted(set(a)-set(b) if batch=='rest' else set(b))[j::n]
 t=time.monotonic()
 out=Path('review49')/f'{batch}-{j}-{n}.tsv'
 previous=[]
 assert [x.split('\t')[0] for x in previous]==paths[:len(previous)]
 with out.open('w') as log:
    for i,s in enumerate(paths[len(previous):],len(previous)+1):
        assert hashlib.sha256(Path(s).read_bytes()).hexdigest()==a[s]
        with np.load(s) as z:
            binary='review49/guard2' if '/squared/' in s else 'review49/guard1'
            data=source(z)
            got=subprocess.check_output([binary,'19','.041','8'],input=data)
            assert got==str(z['raw']).encode(),s
        print(s,a[s],hashlib.sha256(got).hexdigest(),sep='\t',file=log,flush=True)
        if i%20==0 or i<=2 or i==len(paths):print(i,len(paths),round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':replay(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]))
