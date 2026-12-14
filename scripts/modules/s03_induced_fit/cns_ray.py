"""Software ray tracer. Launch from an isolated ASCII work directory with pymol -cq."""
import os, math, json, traceback
from pathlib import Path
os.environ['PYOPENGL_PLATFORM']='osmesa'
import pymol
pymol.pymol_argv=['pymol','-cq']
pymol.finish_launching()
from pymol import cmd
from pymol.cgo import CYLINDER
import numpy as np

def unit(x):return x/max(1.e-10,np.linalg.norm(x))
def coords(s):return np.array([a.coord for a in cmd.get_model(s).atom])
def rgb(h):return [int(h[n:n+2],16)/255 for n in (0,2,4)]
def key(a):return a.chain.strip()+':'+a.resn.strip()+a.resi
def indices(obj,atoms):return obj+' and index '+'+'.join(str(a.index) for a in atoms)
def desc(k):return k.split(':')[-1].title()
def mol(file,name):
    if not Path(file).is_file():raise FileNotFoundError(file)
    cmd.load(file,name)
    if not cmd.count_atoms('all') or not cmd.count_atoms(name):raise ValueError(file)
def setup():
    cmd.reinitialize()
    cmd.bg_color('white')
    for k,v in dict(ray_opaque_background=1,depth_cue=0,ray_trace_fog=0,orthoscopic=1,
        ray_trace_mode=1,ray_trace_gain=.06,ray_trace_color='grey30',ambient=.38,direct=.55,
        reflect=.30,spec_reflect=.22,spec_power=65,antialias=2,ray_shadows=1,
        cartoon_fancy_helices=1,cartoon_flat_sheets=1,cartoon_smooth_loops=1,cartoon_sampling=14,
        dash_gap=.26,dash_length=.20,dash_radius=.055,dash_color='teal',
        max_threads=8,field_of_view=20,valence=0,stick_quality=22,retain_order=1,
        surface_quality=1,auto_zoom=0,ray_trace_frames=0,ray_transparency_shadows=0).items():cmd.set(k,v)
    for k,h in dict(steel='7A97B8',fog='E4E9EE',carbon='E28E2C',oxy='D63B36',nit='2B6CB0',sul='D69E2E',
                    hal='2F855A',deep='355C7D',polar_teal='0F766E',ice='90BFC6',before='A0AFBC',shell='358989').items():
        cmd.set_color(k,rgb(h))
    cmd.set('dash_color','polar_teal')

def sticks(obj,color,r,element=True):
    cmd.show('sticks',obj)
    cmd.set('stick_radius',r,obj)
    cmd.color(color,obj)
    if element:
        for e,c in [('O','oxy'),('N','nit'),('S','sul'),('F+Cl+Br+I','hal')]:
            cmd.color(c,obj+' and elem '+e)

def camera(P,L,S,links,selected):
    """Test orthographic views using a low-resolution depth mask of atoms and bonds."""
    center=L.mean(0)
    normal=unit(center-P.mean(0))
    near=P[np.linalg.norm(P-center,axis=1)<18]
    lm=cmd.get_model('Top1')
    points=list(L)
    for b in lm.bond:
        a,c=L[b.index]
        points.extend(a+(c-a)*t for t in [.25,.5,.75])
    points=np.array(points)-center
    aromatic=[np.array([a.coord for a in selected if key(a)==k and a.name not in ('CA','CB')]) for k in sorted(set(key(a) for a in selected if a.resn in ('TRP','PHE','TYR','HIS')))]
    aromatic=[v-v.mean(0) for v in aromatic if len(v)>=4]
    pairs=np.array([(j,k) for j,a in enumerate(selected) for k,b in enumerate(selected[:j]) if key(a)!=key(b)])
    # Penalize collapsed rings even when the complete ligand is extended.
    adjacent=[set() for _ in L]
    for bond in lm.bond:
        a,b=bond.index
        adjacent[a].add(b);adjacent[b].add(a)
    core=set(range(len(L)))
    while core:
        prune={a for a in core if len(adjacent[a]&core)<2}
        if not prune:break
        core-=prune
    ring=L[sorted(core)] if len(core)>=4 else None
    if ring is not None:ring=ring-ring.mean(0)
    motion=[]
    if 'Initial' in cmd.get_names('objects'):
        origin={(key(a),a.name):np.array(a.coord) for a in cmd.get_model('Initial').atom}
        motion=[np.array(a.coord)-origin[key(a),a.name] for a in selected if (key(a),a.name) in origin and a.resn not in ('PHE','TYR') and np.linalg.norm(a.coord-origin[key(a),a.name])>.8]
    best=-1e9
    for j in range(720):
        z=1-2*(j+.5)/720
        t=2.399963*j
        axis=np.array([np.sqrt(1-z*z)*math.cos(t),np.sqrt(1-z*z)*math.sin(t),z])
        if axis@normal<-.35:continue
        vx=unit(np.cross(axis,[0,1,0]))
        vy=np.cross(axis,vx)
        M=np.array([vx,vy,axis]).T
        q=points@M
        # Project the stick mask at ~4 pixels per angstrom and keep its front depth.
        pix=np.rint(q[:,:2]*4).astype(int)
        unique,ix=np.unique(pix,axis=0,return_index=True)
        xyz=q[ix]
        def visibility(atoms,rad):
            d=(atoms-center)@M
            dp=d[:,None,:]-xyz[None,:,:]
            return 1-(((dp[:,:,0]**2+dp[:,:,1]**2)<rad**2)&(dp[:,:,2]>0)).any(0).mean()
        open_area=visibility(near,1.3)
        clear=visibility(S,.65)
        planar=np.linalg.svd((L-center)@M[:,:2],compute_uv=False)
        flat=planar.prod()/max(1,np.linalg.svd(L-center,compute_uv=False)[:2].prod())
        legibility=sum(1-(unit(np.subtract(a,b))@axis)**2 for a,b in links)/max(1,len(links))
        sp=(S-center)@M[:,:2]
        shadow=np.linalg.norm(sp[:,None,:]-q[None,:,:2],axis=2).min(1)
        coverage=np.minimum(shadow/1.1,1).mean()
        crowd=np.minimum(np.linalg.norm(sp[pairs[:,0]]-sp[pairs[:,1]],axis=1)/1.3,1) if len(pairs) else np.ones(1)
        rings=np.mean([np.linalg.svd(v@M[:,:2],compute_uv=False).prod()/np.linalg.svd(v,compute_uv=False)[:2].prod() for v in aromatic]) if aromatic else 0
        score=1.07*open_area+2*clear+.5*axis@normal+2.85*flat+2.2*legibility+.6*len(ix)/len(points) +10*coverage-.28*(1-crowd).sum()+1.7*rings
        if len(links):
            contact=np.array([np.subtract(a,b)@M[:,:2] for a,b in links])
            score+=2.7*min(np.linalg.norm(u)/np.linalg.norm(np.subtract(a,b)) for u,(a,b) in zip(contact,links))
        score-=.36*np.maximum(0,.85-shadow).sum()
        if links and np.linalg.norm(np.subtract(*links[0]))<2.15:
            anchor_k=key(next(a for a in selected if a.coord==links[0][0]))
            chain=[a.coord for a in selected if key(a)==anchor_k]
            score+=.36*np.ptp(np.array(chain)@M[:,:2],axis=0).sum()
        if ring is not None:
            score+=1.35*np.linalg.svd(ring@M[:,:2],compute_uv=False).prod()/max(.01,np.linalg.svd(ring,compute_uv=False)[:2].prod())
        if motion:score+=1.3*np.mean([1-(unit(v)@axis)**2 for v in motion])
        if score>best:
            best=score
            v=np.linalg.svd((L-center)@M[:,:2],full_matrices=False)[2][0]
            x=M[:,:2]@v
            if normal@x<0:x=-x
            y=np.cross(axis,x)
            R=np.array([.966*x-.259*y,.259*x+.966*y,axis])
            R[0]=unit(R[0]);R[1]=unit(R[1])
            stats=dict(visibility=float(clear),open_fraction=float(open_area),score=float(score))
    return R,stats

def view(xyz,R,margin,scale=1,mid=None):
    w,h=2352,1848
    cmd.viewport(w,h)
    q=xyz@R.T
    if mid is None:mid=((q.min(0)+q.max(0))/2)@R
    span=(np.abs((xyz-mid)@R.T).max(0)+margin)*2
    height=max(span[0]*h/w,span[1])*scale
    d=height/2/math.tan(math.radians(10))
    cmd.set_view([*R.T.flatten(),0,0,-d,*mid,max(.1,d-span[2]/2-10),d+span[2]/2+10,20])
    v=list(cmd.get_view())
    if not cmd.get_setting_int('orthoscopic') or v[17]<=0:raise RuntimeError('Orthographic projection required')
    def project(x):
        screen=(np.asarray(x)-v[12:15])@np.array(v[:9]).reshape(3,3)+v[9:12]
        return (.5+screen[...,:2]*[h/w,-1]/(-2*v[11]*math.tan(math.radians(10)))).tolist()
    return project,v,height

def save(name):
    print('ray',name,flush=True)
    cmd.scene(name,'store')
    cmd.ray(2352,1848)
    cmd.png(name+'.png',dpi=600,ray=0)
    if not Path(name+'.png').exists():raise RuntimeError(name)

def run():
    setup()
    cfg=json.loads(Path('cfg.json').read_text())
    i=cfg['i']
    mol('rec.pdb','Receptor')
    mol('lig.pdb','Top1')
    hasref=Path('crystal.pdb').exists()
    if hasref:mol('crystal.pdb','Crystal')
    if i==1:mol('initial.pdb','Initial')
    cmd.remove('hydro or (not alt ""+A)')
    # An isolated alt A flag interrupts cartoon segments in PyMOL even after
    # all other conformers are excluded. Normalize only in the display copy.
    cmd.alter('all','alt=""')
    cmd.remove('Receptor and not polymer.protein')
    if cmd.count_atoms('Receptor and name CA')==cmd.count_atoms('Receptor'):
        cmd.set('cartoon_trace_atoms',1)
    cmd.hide('everything')
    cmd.dss('Receptor')
    cmd.color('steel','Receptor')
    cmd.show('cartoon','Receptor')
    cmd.create('Envelope','Receptor')
    cmd.hide('everything','Envelope')
    cmd.color('fog','Envelope')
    cmd.set('transparency',.84,'Envelope')
    cmd.show('surface','Envelope')
    if i==1:
        cmd.select('PrimeShell','byres (Receptor within 5 of Top1)')
        cmd.color('shell','PrimeShell')
    sticks('Top1','carbon',.22)
    if hasref:sticks('Crystal','ice',.143,False)
    P,L=coords('Receptor'),coords('Top1')
    center=L.mean(0)
    protein=cmd.get_model('Receptor').atom
    ligand=cmd.get_model('Top1').atom
    pocket={}
    for a in protein:
        if np.linalg.norm(L-a.coord,axis=1).min()<4.501:pocket[key(a)]=1
    contacts=cfg['contacts']
    targets=[]
    edges=[]
    backbone={}
    def add(k):
        k=k.replace('_:',':')
        if k in pocket and k not in targets:targets.append(k)
    for z in contacts:
        if z['kind'] not in ('氢键','共价键'):continue
        k=z['residue'].replace('_:',':')
        prot=[a for a in protein if key(a)==k and a.name==z['protein']]
        pairs=[(a,b) for a in prot for b in ligand if abs(np.linalg.norm(np.subtract(a.coord,b.coord))-float(z['distance_A']))<.003]
        if not pairs:raise ValueError('Unmatched contact '+repr(z))
        a,b=min(pairs,key=lambda ab: (ab[1].name!=z['ligand'],abs(np.linalg.norm(np.subtract(ab[0].coord,ab[1].coord))-float(z['distance_A']))))
        if a.name in ('N','O','C','OXT'):backbone.setdefault(k,[]).append(a.name)
        add(k)
        edges.append((a,b,z))
    shifts={z['residue']:float(z['symmetry_min_A']) for z in cfg['shifts'] if z['symmetry_min_A']}
    for k in sorted(shifts,key=shifts.get,reverse=True)[:3]:add(k)
    for z in sorted(contacts,key=lambda z:float(z['distance_A'])):
        if len(targets)>=(5 if i==1 else 6):break
        if z['kind'].startswith('疏水'):add(z['residue'])
    for k in sorted(pocket,key=lambda k:min(np.linalg.norm(L-a.coord,axis=1).min() for a in protein if key(a)==k)):
        if len(targets)>=(3 if i==2 else 5):break
        if any(a.name=='CB' for a in protein if key(a)==k):add(k)
    if not targets: raise ValueError('No protein contact within 4.5 A')
    def include(a):
        k=key(a)
        return k in targets and ((i==2 and a.resn=='ALA' and a.name in ('N','C')) or a.name not in ('N','O','C','OXT') or a.name in backbone.get(k,[]) or (a.name=='C' and 'O' in backbone.get(k,[])))
    selected=[a for a in protein if include(a)]
    S=np.array([a.coord for a in selected])
    R,stats=camera(P,L,S,[(a.coord,b.coord) for a,b,z in edges],selected)
    info=dict(pymol_version=cmd.get_version()[0],camera=stats,residues=targets,labels=[],links=[])
    # Fade the near wall along the view axis while retaining the entire fold.
    pr=(P-center)@R.T
    wall=[a for a,q in zip(protein,pr) if q[2]>0 and np.linalg.norm(q[:2])<6.5]
    if wall:cmd.set('cartoon_transparency',.76,'byres ('+indices('Receptor',wall)+')')
    cmd.show('spheres','Top1')
    cmd.set('sphere_scale',.304,'Top1')
    # Roll the whole assembly to use the available landscape area.
    def roll(t):
        c,s=math.cos(t),math.sin(t)
        return np.array([[c,-s,0],[s,c,0],[0,0,1]])@R
    def cost(r):
        dx,dy,dz=np.ptp(P@r.T,axis=0)
        return max(dx*.786,dy)-.18*((center-P.mean(0))@r[0])
    whole=min([roll(t) for t in np.linspace(-math.pi,math.pi,120)],key=cost)
    project,info['global_view'],info['whole_height']=view(np.vstack((P,L)),whole,4.3)
    info['box']=project(L)
    save('Whole')
    cmd.hide('everything','Receptor or Envelope')
    cmd.set('sphere_scale',.165,'Top1')
    cmd.create('Sidechains',indices('Receptor',selected))
    sticks('Sidechains','deep',.14)
    focus=[S,L]
    if hasref:focus.append(coords('Crystal'))
    if i==1:
        before=[a for a in cmd.get_model('Initial').atom if include(a)]
        cmd.create('BeforeFit',indices('Initial',before))
        sticks('BeforeFit','before',.114,False)
        cmd.set('stick_transparency',.32,'BeforeFit')
        focus.append(coords('BeforeFit'))
    for j,(a,b,z) in enumerate(edges):
        if z['kind']=='共价键':
            col=rgb('BB3573')
            cmd.load_cgo([CYLINDER,*a.coord,*b.coord,.205,*col,*col],'CovalentBond')
        else:
            cmd.distance('Polar'+str(j),indices('Sidechains',[next(r for r in cmd.get_model('Sidechains').atom if key(r)==key(a) and r.name==a.name)]),indices('Top1',[b]))
            cmd.hide('labels','Polar'+str(j))
    project,info['zoom_view'],info['zoom_height']=view(np.vstack(focus),R,1.16,1.08)
    info['ligand']=project(L)
    for k in targets:
        atoms=[a for a in selected if key(a)==k]
        if not atoms:continue
        outer=max(atoms,key=lambda a:np.linalg.norm(np.array(project(a.coord))-.5))
        title=(k.split(':')[0]+':' if sum(desc(u)==desc(k) for u in targets)>1 else '')+desc(k)
        info['labels'].append(dict(text=title,key=k,xy=project(outer.coord),shift=shifts.get(k)))
    for a,b,z in edges:
        info['links'].append(dict(res=desc(key(a)),atom=a.name,lig=b.name,cov=z['kind']=='共价键',xy=project(np.mean([a.coord,b.coord],axis=0)),length=float(z['distance_A'])))
    save('Detail')
    cmd.hide('everything','Sidechains')
    for obj in ['BeforeFit','Crystal','Polar*']:
        if cmd.get_names('objects') and any(o.startswith(obj.rstrip('*')) for o in cmd.get_names('objects')):cmd.disable(obj)
    if i==2:
        anchor=next(a for a,b,z in edges if z['kind']=='共价键')
        cmd.show('sticks',indices('Sidechains',[a for a in cmd.get_model('Sidechains').atom if key(a)==key(anchor)]))
    # Construct a closed surface on the retained rear section, avoiding floating
    # islands produced by drawing disjoint facets of the uncut receptor.
    atoms=cmd.get_model('Receptor within 6.5 of Top1').atom
    visible=[]
    for a in atoms:
        delta=(a.coord-L)@R.T
        if ((np.linalg.norm(delta[:,:2],axis=1)<2.2)&(delta[:,2]>-.2)).any():continue
        if i==2:
            if key(a)==key(anchor):continue
            off=np.array([np.subtract(a.coord,b.coord)@R.T for b in selected if key(b)==key(anchor)])
            if ((np.linalg.norm(off[:,:2],axis=1)<1.85)&(off[:,2]>-1.05)).any():continue
        if (np.subtract(a.coord,center)@R[2])<(0.0 if i==2 else 1.35):visible.append(a)
    if not visible:raise ValueError('No atoms behind ligand')
    surface_xyz=np.array([a.coord for a in visible])
    # Retain the connected surface closest to the ligand (probe diameter 2.8 Å).
    seed=np.linalg.norm(surface_xyz-center,axis=1).argmin()
    reached={int(seed)}
    queue=[int(seed)]
    while queue:
        neighbours=set(np.where(np.linalg.norm(surface_xyz-surface_xyz[queue.pop()],axis=1)<4.4)[0])-reached
        reached.update(neighbours)
        queue.extend(neighbours)
    visible=[a for j,a in enumerate(visible) if j in reached]
    cmd.create('Cavity',indices('Receptor',visible))
    cmd.hide('everything','Cavity')
    # Smooth KD colours across the molecular surface, leaving an open front cut.
    kd=dict(ILE=4.5,VAL=4.2,LEU=3.8,PHE=2.8,CYS=2.5,MET=1.9,ALA=1.8,GLY=-.4,THR=-.7,SER=-.8,TRP=-.9,TYR=-1.3,PRO=-1.6,HIS=-3.2,GLU=-3.5,GLN=-3.5,ASP=-3.5,ASN=-3.5,LYS=-3.9,ARG=-4.5)
    for res,k in kd.items():
        end=np.array(rgb('C89D7C' if k>0 else '4A7C9B'))
        cmd.set_color('kd'+res,list(end*abs(k/4.5)+np.array(rgb('F1F3F5'))*(1-abs(k/4.5))))
        cmd.color('kd'+res,'Cavity and resn '+res)
    cmd.set('surface_color',-1,'Cavity')
    cmd.set('surface_color_smoothing',1)
    cmd.set('surface_color_smoothing_threshold',.3)
    cmd.set('surface_quality',2,'Cavity')
    cmd.show('surface','Cavity')
    cmd.set('sphere_scale',.225,'Top1')
    xyz=np.array([a.coord for a in visible])
    project,info['surface_view'],info['surface_height']=view(np.vstack((xyz,L)),R,2.95)
    info['surface_ligand']=project(L)
    save('Pocket')
    cmd.group('Fold','Receptor Envelope Cavity')
    cmd.group('Pose','Top1 Crystal')
    cmd.group('Site','Sidechains BeforeFit Initial Polar* CovalentBond')
    cmd.scene('Detail','recall',animate=0)
    if i==2:
        # Keep a separately editable, chemically linked version as well as the coloured CGO.
        a,b,z=next(row for row in edges if row[2]['kind']=='共价键')
        cmd.create('LinkedProduct','Receptor or Top1')
        mapped=cmd.get_model('LinkedProduct').atom
        site=[min(mapped,key=lambda atom:np.linalg.norm(np.subtract(atom.coord,pt.coord))) for pt in (a,b)]
        cmd.bond(indices('LinkedProduct',site[:1]),indices('LinkedProduct',site[1:]),1)
        cmd.hide('everything','LinkedProduct')
        cmd.disable('LinkedProduct')
    # Scenes saved before group creation hide those new parents on recall.
    # Preserve the original views/representations and re-store enabled parents.
    for name in ('Whole','Detail','Pocket'):
        cmd.scene(name,'recall',animate=0)
        cmd.enable('Fold Pose Site')
        cmd.scene(name,'store')
    cmd.scene('Detail','recall',animate=0)
    cmd.save('scene.pse')
    Path('view.json').write_text(json.dumps(info),encoding='utf8')
try:
    run()
except BaseException:
    traceback.print_exc()
finally:
    cmd.quit()
