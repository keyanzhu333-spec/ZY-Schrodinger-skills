import numpy as np
from scipy.spatial import cKDTree
from schrodinger.structutils.interactions import hbond,pi
def res(x):return f'{x.chain.strip() or chr(95)}:{x.pdbres.strip()}{x.resnum}{x.inscode.strip()}'
def nm(x):return res(x)+'.'+(x.pdbname.strip() or x.element+str(x.index))
def dist(x,y):return float(np.linalg.norm(np.array(x)-y))
def pos(x):return (x.pdbres.strip(),x.pdbname.strip()) in [('ARG','NE'),('ARG','NH1'),('ARG','NH2'),('LYS','NZ')]
def neg(x):return (x.pdbres.strip(),x.pdbname.strip()) in [('ASP','OD1'),('ASP','OD2'),('GLU','OE1'),('GLU','OE2')]
def hyd(x):return x.element=='C' and x.pdbname.strip() not in ('C','CA') and x.pdbres.strip() in 'ILE LEU VAL MET PRO ALA PHE TYR TRP'.split()
cols=['rank','kind','atom1','atom2','distance_A']
def contact(i,r,l,cov=False):
 rows=[];pairs={}
 def add(kind,u,v,d):rows.append(dict(zip(cols,[i,kind,u,v,round(float(d),4)])))
 ra,la=([x for x in t.atom if x.element!='H'] for t in [r,l])
 tree=cKDTree([x.xyz for x in la])
 for u in ra:
  for j in tree.query_ball_point(u.xyz,4.5):
   v=la[j];d=dist(u.xyz,v.xyz)
   if d>=4.5:continue
   if (pos(u) and neg(v) or pos(v) and neg(u)) and d<=4:add('盐桥候选',nm(u),nm(v),d)
   key=(res(u),res(v))
   pair=pairs.setdefault(key,dict(rank=i,receptor=key[0],ligand=key[1],min_A=99,atom1='',atom2='',heavy_pairs=0,hydro_pairs=0))
   pair['heavy_pairs']+=1
   if d<pair['min_A']:pair.update(min_A=round(d,4),atom1=nm(u),atom2=nm(v))
   if d<=4 and hyd(u) and (hyd(v) if not cov else v.element=='C'):
    pair['hydro_pairs']+=1
    add('疏水接触候选',nm(u),nm(v),d)
 for h,x in hbond.get_hydrogen_bonds(r,st2=l):
  donor=next(iter(h.bonded_atoms))
  add('氢键',nm(donor),nm(x),dist(donor.xyz,x.xyz))
 for q in pi.find_pi_pi_interactions(r,l):
  add('π-π',res(r.atom[q.ring1.atoms[0]]),res(l.atom[q.ring2.atoms[0]]),dist(q.ring1.xyz,q.ring2.xyz))
 for t,z in [(r,l),(l,r)]:
  for raw in pi.gather_rings(t):
   ring=pi._get_centroid_from_cpp_structure_ring(raw)
   atom=t.atom[ring.atoms[0]]
   if atom.pdbres.strip() not in ['PHE','TYR','TRP','HIS','HIE','HID','HIP']:continue
   xyz=np.array([t.atom[j].xyz for j in ring.atoms])
   normal=np.linalg.svd(xyz-xyz.mean(axis=0))[2][-1]
   for x in z.atom:
    if not pos(x):continue
    diff=x.xyz-xyz.mean(axis=0)
    if np.linalg.norm(diff)<=6 and np.linalg.norm(np.cross(diff,normal))<=2:add('阳离子-π候选',res(atom),nm(x),np.linalg.norm(diff))
 return rows,sorted(pairs.values(),key=lambda x:x['min_A'])
