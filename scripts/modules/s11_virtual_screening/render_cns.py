# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy","pymol-open-source-whl"]
# ///
"""Launch inside the calculation directory via pymol -cq. CPU ray tracing."""
import os,json,math,traceback
from pathlib import Path as P
os.environ['PYOPENGL_PLATFORM']='osmesa'
import pymol
if not hasattr(pymol,'_ext_gui'):pymol.finish_launching(['pymol','-cq'])
from pymol import cmd, cgo
import numpy as np
def unit(x):
 return np.array(x)/np.linalg.norm(x)
def rgb(s):return [int(s[i:i+2],16)/255 for i in (0,2,4)]
def camera(center,z,up,width,ratio,front=55):
 z=unit(z);x=unit(np.cross(up,z));y=np.cross(z,x)
 rot=np.array([x,y,z])
 d=width/2/ratio/math.tan(math.radians(10))
 cmd.viewport(1000,int(1000/ratio))
 cmd.set_view(tuple(rot.T.flatten())+(0.,0.,-d)+tuple(center)+(max(.1,d-front),d+55.,20.))
 def project(pt):
  u,v,_=rot@(np.asarray(pt)-center)
  return [.5+u/width,.5+v/width*ratio]
 return project
def save(name,ratio=1):
 cmd.scene(name,'store')
 size=int(os.environ.get('VS_PIXELS','3100'))
 cmd.png(name+'.png',width=size,height=round(size/ratio),dpi=600,ray=1,quiet=1)
def balls(obj):
 cmd.show('sticks',obj);cmd.show('spheres',obj)
 cmd.set('stick_radius',.14,obj);cmd.set('sphere_scale',.19,obj)
 cmd.color('goldhit',obj+' and elem C')
 cmd.color('redox',obj+' and elem O');cmd.color('bluen',obj+' and elem N')
def features(f):
 center=np.array(f['center']);label=f['type'];co=rgb(colors[label])
 obj='ball_'+f['Feature_label']
 cmd.set_color('sitecol_'+label,co);cmd.pseudoatom(obj,pos=list(center),vdw=1.13 if label=='R' else 1.,color='sitecol_'+label)
 cmd.show_as('spheres',obj);cmd.set('sphere_transparency',.58,obj);cmd.set('sphere_scale',1,obj)
 g=[cgo.COLOR,*co,cgo.SPHERE,*center,.145]
 for pt in f['projections']:
  vec=unit(pt-center)
  g.extend([cgo.CYLINDER,*(center+vec*.15),*(pt-vec*.35),.045,*co,*co,cgo.CONE,*(pt-vec*.35),*pt,.13,0.,*co,*co,1.,1.])
 if label=='R' and f['projections']:
  z=unit(f['projections'][0]-center);x=unit(np.cross(z,np.eye(3)[np.argmin(abs(z))]));y=np.cross(z,x)
  pts=[center+1.58*(x*np.cos(t)+y*np.sin(t)) for t in np.linspace(0,2*np.pi,81)]
  for a,b in zip(pts,pts[1:]):g.extend([cgo.CYLINDER,*a,*b,.045,*co,*co])
 cmd.load_cgo(list(map(float,g)),'site_'+f['Feature_label'])
def render():
 cmd.reinitialize();cmd.set('auto_zoom',0)
 for k,v in dict(orthoscopic=1,field_of_view=20,antialias=2,ray_shadows=0,ray_opaque_background=1,depth_cue=0,ray_trace_fog=0,specular=.22,ambient=.49,direct=.45,reflect=.35,cartoon_fancy_helices=1,cartoon_smooth_loops=1,cartoon_flat_sheets=1,surface_quality=1,transparency_mode=0,ray_trace_mode=0,stick_quality=22,sphere_quality=3,max_threads=6).items():cmd.set(k,v)
 cmd.bg_color('white')
 for n,h in dict(goldhit='E88718',redox='DA3848',bluen='3365C2',deep='176186',sheet='3F9B9C',loop='8AA7BA',shell='A9C5D7',slateC='557884',hb='097995',refgray='8A97AB',slatehit='186798',dry='E5BB83',wet='79ACCA',neutral='CCD4DD').items():cmd.set_color(n,rgb(h))
 for fn,obj in [('rec.pdb','prot'),('hit.sdf','hit'),('aligned.sdf','aligned'),('crystal.sdf','ref_xtal'),('chem.sdf','chem_overlay')]:
  assert P(fn).is_file()
  cmd.load(fn,obj)
  assert cmd.count_atoms(obj)>0
 cmd.remove('hydro or (prot and alt B+C+D)');cmd.alter('prot',"alt='';segi=''");cmd.sort();cmd.hide('everything');cmd.disable('all')
 assert cmd.count_atoms('prot and name CA')>0
 if cmd.count_atoms('prot and name CA')==cmd.count_atoms('prot'):cmd.set('cartoon_trace_atoms',1)
 cmd.set('transparency_mode',0);cmd.enable('aligned');cmd.enable('ref_xtal');balls('aligned');cmd.color('slatehit','aligned and elem C')
 cmd.set('stick_radius',.109,'aligned');cmd.set('sphere_scale',.18,'aligned')
 cmd.show('sticks','ref_xtal');cmd.color('refgray','ref_xtal');cmd.set('stick_radius',.085,'ref_xtal')
 cmd.show('surface','ref_xtal');cmd.set('surface_color','white','ref_xtal');cmd.set('transparency',.86,'ref_xtal')
 for f in data['features']:features(f)
 sites=np.array([f['center'] for f in data['features']])
 center=cmd.get_coords('ref_xtal').mean(0)
 pr=camera(center,[1,.42,-.67],[0,1,0],13.8,1.35)
 meta['sites']={f['Feature_label']:pr(f['center']) for f in data['features']}
 save('pharmacophore',1.35)
 cmd.disable('all');cmd.set('transparency_mode',0);cmd.enable('prot');cmd.enable('hit')
 cmd.dss('prot');cmd.show('cartoon','prot');cmd.color('loop','prot')
 cmd.color('deep','prot and ss H');cmd.color('sheet','prot and ss S')
 cmd.show('surface','prot');cmd.set('surface_color','shell','prot');cmd.set('transparency',.86,'prot')
 balls('hit');cmd.set('sphere_scale',.42,'hit');cmd.set('stick_radius',.29,'hit')
 p=cmd.get_coords('prot');h=cmd.get_coords('hit')
 lig=h.mean(0);z=unit([1,-.45,-.12]);up=[0,1,0]
 x=unit(np.cross(up,z));y=np.cross(z,x)
 mat=np.array([x,y,z]);points=p@mat.T
 center=(points.max(0)+points.min(0))/2@mat
 span=max(np.ptp(points,axis=0)[:2])+6
 pr=camera(center,z,up,span,1)
 meta['hit']=pr(lig)
 # Separate display objects preserve the independent style of the global view in saved sessions.
 cmd.create('global_protein','prot');cmd.create('global_hit','hit')
 cmd.set('surface_color','shell','global_protein');cmd.set('transparency',.86,'global_protein')
 cmd.set('sphere_scale',.42,'global_hit');cmd.set('stick_radius',.29,'global_hit')
 cmd.disable('prot');cmd.disable('hit');pr=camera(center,z,up,span,1)
 save('whole')
 cmd.disable('global_protein');cmd.disable('global_hit');cmd.enable('prot');cmd.enable('hit')
 cmd.hide('surface','prot');cmd.set('cartoon_transparency',.955,'prot')
 balls('hit')
 cmd.select('pocket65','byres (prot within 6.5 of hit)')
 cmd.select('near4','byres (prot within 4 of hit)')
 cmd.show('sticks','near4 and (sidechain or name CA)')
 # Suppress foreground side chains that project across the ligand. All coordinates remain in prot.
 cam=unit([1,.25,0])
 for atom in cmd.get_model('near4 and name CA').atom:
  if any(b['chain']==atom.chain and str(b['number'])==atom.resi for b in data['hbonds']):continue
  s='near4 and chain '+atom.chain+' and resi '+atom.resi
  pts=cmd.get_coords(s+' and (sidechain or name CA)')
  delta=pts[:,None,:]-h[None,:,:]
  zdist=delta@cam
  if np.any((zdist>0)&(np.linalg.norm(delta-zdist[:,:,None]*cam,axis=2)<.63)):
   cmd.hide('sticks',s)
 cmd.set('stick_radius',.116,'prot');cmd.set('valence',0,'prot')
 cmd.color('slateC','near4 and elem C');cmd.color('redox','near4 and elem O');cmd.color('bluen','near4 and elem N')
 for i,hb in enumerate(data['hbonds']):
  sel='prot and chain '+hb['chain']+' and resi '+str(hb['number'])
  cmd.show('sticks',sel)
  points=[]
  for j,k in enumerate(['protein','ligand']):
   name='end_'+str(i)+'_'+str(j);cmd.pseudoatom(name,pos=hb[k]);cmd.hide('everything',name);points.append(name)
  cmd.distance('polar_'+str(i+1),*points)
 cmd.hide('labels');cmd.set('dash_color','hb');cmd.set('dash_radius',.055);cmd.set('dash_gap',.18);cmd.set('dash_length',.21)
 pr=camera(lig,[1,.25,0],up,15.4,1,11.)
 meta['hb']=[pr((np.array(hb['protein'])+hb['ligand'])/2) for hb in data['hbonds']]
 meta['res']={}
 for a in cmd.get_model('near4 and name CA and rep sticks').atom:
  sel='near4 and resi '+a.resi+' and chain '+a.chain
  points=cmd.get_coords(sel+' and sidechain')
  pos=a.coord if points is None else points.mean(0)
  meta['res'][a.resn.title()+a.resi]=pr(pos)
 save('contacts')
 cmd.disable('polar_*');cmd.disable('end_*');cmd.hide('sticks','prot');cmd.hide('cartoon')
 cmd.create('cutaway','pocket65');cmd.disable('prot');cmd.hide('everything','cutaway')
 front=[str(a.index) for a in cmd.get_model('cutaway').atom if np.dot(np.asarray(a.coord)-lig,unit([1,-.7,-.35]))>0.95]
 if front:cmd.remove('cutaway and index '+'+'.join(front))
 cmd.set('surface_color',-1,'cutaway');cmd.color('neutral','cutaway')
 cmd.color('dry','cutaway and resn ALA+VAL+ILE+LEU+MET+PHE+TRP+PRO')
 cmd.color('wet','cutaway and resn ASN+GLN+SER+THR+TYR+HIS+GLU+ASP+LYS+ARG')
 cmd.show('surface','cutaway');cmd.set('transparency',.10,'cutaway')
 pr=camera(lig,[1,-.7,-.35],up,15,1.25,18)
 save('cavity',1.25)
 cmd.scene('pharmacophore','recall',animate=0);cmd.set('transparency_mode',0)
 cmd.save('virtual_screening_cns.pse')
 P('projection.json').write_text(json.dumps(meta,indent=2))
colors={'A':'E85D75','D':'3B9AB2','H':'4DAA57','R':'E28E2C'}
meta={}
try:
 data=json.loads(P('scene.json').read_text('utf8'))
 render()
except BaseException:
 traceback.print_exc()
 cmd.quit(1)
else:cmd.quit()
