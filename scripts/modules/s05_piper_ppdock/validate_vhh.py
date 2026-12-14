"""Restore H and S-S bonds from the prepared monomers, evaluate rigid clusters, refine one."""

import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

from pathlib import Path as P
import os,sys,csv,json,shutil,re,time,argparse,hashlib
from schrodinger import structure as st
from schrodinger.structutils.analyze import calculate_sasa
from schrodinger.application.prime.packages import Prime,utilities
from pp_contacts import contact,cols
from scipy.spatial.distance import cdist
import numpy as np
p=argparse.ArgumentParser(description=_env.TARGET + ' · ' + __doc__)
p.add_argument('work',type=P)
p.add_argument('--refine',type=int,default=1,help='Population rank, 0 = validate only, -1 = retrospective minimum iCA RMSD')
p.add_argument('--reuse',action='store_true',help='Reuse a matching saved Prime output')
a=p.parse_args()
os.chdir(a.work)
out=P('result')
info=json.loads(P('prep.json').read_text())
ab,ag=info['vhh'],info['ag']
def read(f):return list(st.StructureReader(str(f)))
def table(n,data,fields=None):
    with (out/(n+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fields or list(data[0]))
        w.writeheader()
        w.writerows(data)
def key(x):return x.chain+':'+str(x.resnum)+x.inscode.strip()
def ca(t):return {key(x):x.xyz for x in t.atom if x.pdbname.strip()=='CA'}
def fit(t,u,sites):
    x,y=[np.array([d[k] for k in sites]) for d in (t,u)]
    m,n=x.mean(0),y.mean(0)
    v,_,w=np.linalg.svd((x-m).T@(y-n))
    v[:,-1]*=np.sign(np.linalg.det(v@w))
    R=v@w
    return R,n-m@R,float(np.mean(np.sum(((x-m)@R-(y-n))**2,axis=1))**.5)
def restore(t,z):
    r=t.copy()
    src=ca(r)
    R,b,e=fit(src,ca(z),list(src))
    if e>.01: raise ValueError(f'Residue mapping error {e}')
    r.setXYZ(r.getXYZ()@R+b)
    return r
def pairs(t,d):
    x,y=[[i for i in t.atom if i.chain==c and i.element!='H'] for c in (ab,ag)]
    ds=cdist([i.xyz for i in x],[i.xyz for i in y])
    return {(key(x[i]),key(y[j])) for i,j in zip(*np.where(ds<d))}
def ss(t):
    return sorted([sorted([key(b.atom1),key(b.atom2)]) for b in t.bond if b.atom1.element==b.atom2.element=='S'])
A,B=[read(c+'.maegz')[0] for c in (ab,ag)]
native=A.merge(B)
P('observed.pdb').write_text('\n'.join(s for s in P('reference.pdb').read_text().splitlines() if s.startswith('ATOM  ') and s[16] in ' A' and s[21] in [ab,ag] and s[21]+':'+s[22:27].strip() not in info['trim'])+'\nEND\n')
raw=read('observed.pdb')[0]
native_contacts=pairs(raw,4.5)
interface=sorted(set(sum(map(list,pairs(raw,10)),[]))&set(ca(native)))
ref=ca(raw)
row=next(csv.reader(open('cdr.csv')))
cdr={k:r for r,s in zip(row[3].split(),row[4:]) for k in s.split()}
assert set(cdr.values())=={'H1','H2','H3'} and set(cdr)<=set(ca(A))
table('cdr_sites',[dict(site=k,CDR=v,scheme='Chothia') for k,v in cdr.items()])
meta=json.loads((out/'summary.json').read_text('utf8'))
poses=read(out/'piper_top_clusters.maegz')
def stats(i,t,label):
    assert ss(t)==ss(native)
    u,v=[t.extract([x.index for x in t.atom if x.chain==c]) for c in (ab,ag)]
    rows,contacts=contact(i,u,v)
    sa,sb,sc=[calculate_sasa(obj,resolution=.1,probe_radius=1.4) for obj in (u,v,t)]
    rec=pairs(t,4.5)
    r=dict(rank=i,state=label,SASA_Ab=round(sa,3),SASA_Ag=round(sb,3),SASA_complex=round(sc,3),delta_SASA_A2=round(sa+sb-sc,3),
        iCA_RMSD_A=round(fit(ca(t),ref,interface)[2],4),recovered=len(rec&native_contacts),native_pairs=len(native_contacts),
        fnat_4p5=round(len(rec&native_contacts)/len(native_contacts),4),residue_pairs=len(rec),CDR_pairs=sum(k in cdr for k,_ in rec),
        clash_pairs=sum(x['min_A']<2 for x in contacts),shortest_A=min((x['min_A'] for x in contacts),default=None),
        H_bonds=sum(x['kind']=='氢键' for x in rows),salt_atoms=sum(x['kind']=='盐桥候选' for x in rows),pi=sum('π' in x['kind'] for x in rows))
    print(r,flush=True)
    return r,rows,contacts
rigid=[];metrics=[];inter=[];rp=[]
for i,z in enumerate(poses,1):
    t=restore(A,z).merge(restore(B,z))
    rigid.append(t)
    r,rows,contacts=stats(i,t,'rigid')
    metrics.append(r);inter+=rows;rp+=contacts
table('rigid_interface_quality',metrics)
table('restored_rigid_interactions',inter,cols)
table('restored_rigid_pairs',rp)
if not a.refine:sys.exit()
i=a.refine if a.refine>0 else min(metrics,key=lambda m:m['iCA_RMSD_A'])['rank']
t=rigid[i-1]
from schrodinger.structutils.analyze import evaluate_asl
mobile=set(sum(map(list,pairs(t,5.0)),[]))
for z in t.atom:z.property['i_user_mobile']=int(key(z) in mobile)
asl='atom.i_user_mobile 1'
ids=evaluate_asl(t,asl)
assert len(ids)>0 and len(ids)<t.atom_total
print('Mobile atoms:',len(ids),flush=True)
ff=utilities.get_default_force_field_name()
params=['SELECT','asl='+asl,'ADD_MISSING_SIDE_CHAINS','no','OPLS_VERSION',ff]
job_digest=hashlib.sha256(t.getXYZ().tobytes()+repr(params).encode()).hexdigest()
cache=P('twostep'+str(i))
cache.mkdir(exist_ok=True)
os.chdir(cache)
if a.reuse:
    job=json.loads(P('prime.json').read_text())
    assert job_digest==job['sha256']
    relaxed=read('min.maegz')[0]
else:
    t.write('start.maegz')
    start=time.monotonic()
    relaxed=Prime.run_prime('ifmin','REAL_MIN',t,params)[0]
    relaxed.write('pass1.maegz')
    for z in relaxed.atom:z.property['i_user_mobile']=int(key(z) in mobile)
    assert len(evaluate_asl(relaxed,asl))==len(ids)
    relaxed=Prime.run_prime('ifmin2','REAL_MIN',relaxed,params)[0]
    assert np.max(abs(t.getXYZ()-relaxed.getXYZ()))>.01,'Prime returned unchanged coordinates'
    relaxed.write('min.maegz')
    job=dict(sha256=job_digest,mobile=sorted(mobile),mobile_atoms=len(ids),engine='Prime REAL_MIN',passes=2,params=params,seconds=round(time.monotonic()-start,2))
    P('prime.json').write_text(json.dumps(job,indent=2))
relaxed=read('min.maegz')[0]
os.chdir('..')
r,rows,contacts=stats(i,relaxed,'Prime')
table('interface_quality',metrics+[r])
table('refined_interactions',rows,cols)
table('refined_pairs',contacts)
for name,t in [('rigid',rigid[i-1]),('prime',relaxed)]:
    for ext in ('maegz','pdb'):t.write(str(out/('selected_'+name+'.'+ext)))
    # Prime may append rebuilt residues. Order PDB views by sequence without changing coordinates.
    f=out/('selected_'+name+'.pdb')
    lines=[l for l in f.read_text().splitlines() if l.startswith('ATOM  ')]
    assert len(lines)==t.atom_total
    lines.sort(key=lambda l: (l[21],int(l[22:26]),l[26]))
    f.write_text('\n'.join(l[:6]+f'{n:5}'+l[11:] for n,l in enumerate(lines,1))+'\nEND\n')
for name in ['reference.pdb','prep.json','cdr.csv',ab+'.log',ag+'.log',ab+'.maegz',ag+'.maegz']:
    (out/'reference').mkdir(exist_ok=True)
    shutil.copy(name,out/'reference')
meta.update(preparation=info,interface_sites=interface,disulfides=ss(native),CDRs=cdr,rigid_quality=metrics,prime=job,refined=r)
(out/'summary.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),'utf8')
