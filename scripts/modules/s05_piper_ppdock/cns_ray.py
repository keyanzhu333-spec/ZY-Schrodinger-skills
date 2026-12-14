"""Run under the Python environment of open-source PyMOL, from the result directory."""
import os,sys,csv,json,math,re,traceback
import numpy as np
from pathlib import Path as P
os.environ['PYOPENGL_PLATFORM']='osmesa'
import pymol
pymol.pymol_argv=['pymol','-cq']
pymol.finish_launching()
from pymol import cmd as c
def csvread(n):
    with open(n+'.csv',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def unit(x):return x/np.linalg.norm(x)
def coords(s):return c.get_coords('mol and ('+s+')')
def center(s):return coords(s).mean(0)
def sel(k):
    ch,id=k.split(':')
    return f'(mol and chain {ch} and resi {id})'
def site(k):return re.sub(':[A-Z]{3}',':',k.split('.')[0])
def atom(k):return f'({sel(site(k))} and name {k.split(".")[1]})'
def rgb(h):return np.array([int(h[i:i+2],16)/255 for i in (1,3,5)])
def paint(name,h,s):
    c.set_color(name,list(rgb(h)))
    c.color(name,s)
def side(k):
    s=sel(k)
    z=s+' and not name N+CA+C+O+CB'
    return center(z if c.count_atoms(z) else s+' and name CA')
def sticks(s):
    c.show('sticks',s)
    for el,col in [('O','tv_red'),('N','marine'),('S','yelloworange')]:
        c.color(col,f'({s}) and elem {el}')
def region(keys):return '('+' or '.join(sel(k) for k in keys)+')'
def camera(x,y):
    x=unit(x);z=unit(np.cross(x,y))
    return np.stack([x,np.cross(z,x),z],1)
def turn(mat,deg):
    f=np.deg2rad(deg)
    return mat@np.array([[np.cos(f),0,np.sin(f)],[0,1,0],[-np.sin(f),0,np.cos(f)]])
def shoot(name,mat,s,pad,aspect,anchors,box=None):
    h=int(os.getenv('RAY_H','2000'));w=round(aspect*h)
    a=coords(s)@mat
    mid=(a.max(0)+a.min(0))/2
    span=max(np.ptp(a,0)[1]+pad*2,(np.ptp(a,0)[0]+pad*2)/aspect)
    c.viewport(w,h)
    c.set('field_of_view',20)
    dist=span/(2*math.tan(math.radians(10)))
    c.set_view([*mat.ravel(),0,0,-dist,*(mat@mid),dist-55,dist+55,20])
    v=c.get_view()
    def project(p):
        X,Y,Z=(p-v[12:15])@np.reshape(v[:9],(3,3))
        return [.5+X/(span*aspect),.5+Y/span]
    data[name]=dict(view=list(v),span=float(span),aspect=aspect,labels={k:project(t) for k,t in anchors.items()})
    if name=='overall':
        data[name]['ca_pixels']={k:[project(q) for q in coords('CDR_'+k+' and name CA')] for k in anchors}
    if box:
        z=np.array(list(map(project,coords(box))))
        data[name]['box']=[*z.min(0),*z.max(0)]
    c.scene(name,'store')
    print(name,data[name],flush=True)
    if name not in os.getenv('SKIP_RAY','').split(','):
        c.png(name+'.png',width=w,height=h,dpi=600,ray=1,quiet=0)
def main():
    global data
    data={}
    pp=P('selected_prime.pdb').exists()
    file='selected_prime.pdb' if pp else 'antibody_fv_model.pdb'
    assert P(file).is_file()
    meta=json.loads(P('summary.json').read_text('utf8'))
    c.load(file,'mol')
    assert c.count_atoms('all')>c.count_atoms('name CA')>0,'Requires a full-atom model'
    c.remove('hydro or not polymer.protein')
    c.hide('everything')
    c.bg_color('white')
    for n,v in dict(ray_opaque_background=1,depth_cue=0,ray_trace_fog=0,orthoscopic=1,ray_trace_mode=1,ray_trace_gain=.06,ray_trace_color='grey30',ambient=.38,direct=.55,reflect=.28,spec_reflect=.2,antialias=2,cartoon_fancy_helices=1,cartoon_flat_sheets=1,cartoon_smooth_loops=1,transparency=.82,stick_radius=.19,surface_quality=1,ray_shadows=0,max_threads=6,ray_trace_disco_factor=1).items():
        c.set(n,v)
    c.dss('mol')
    palette=dict(H1='#5B8FD6',H2='#42949E',H3='#D9544D',L1='#926BA4',L2='#C58A31',L3='#549670')
    if pp:
        ab=meta['preparation']['vhh'];ag=meta['preparation']['ag']
        cdr=meta['CDRs']
        left='(mol and chain '+ag+')';right='(mol and chain '+ab+')'
        paint('sage','#7BAA8E',left);paint('steel','#7895B2',right)
    else:
        cdr={k:r['CDR'] for r in meta['cdr'] for k in r['sites'].split()}
        left='chain H';right='chain L'
        assert set(cdr.values())==set(palette),'Fv renderer needs chains H and L and six CDRs'
        paint('steel','#6C85A3',left);paint('silvergrey','#B8C2CC',right)
    loops={}
    for label,col in palette.items():
        ids=[k for k in cdr if cdr[k]==label]
        if not ids:continue
        s=region(ids)
        assert c.count_atoms(s+' and name CA')==len(ids)
        loops[label]=s
        c.select('CDR_'+label,s)
        paint('loop'+label,col,s)
    c.deselect()
    loop=region(cdr.keys())
    x=center(right+' and name CA')-center(left+' and name CA')
    if pp:
        pairs=csvread('refined_pairs')
        bind=region(sorted(set(site(v[k]) for v in pairs for k in ['receptor','ligand'])))
        mat=camera(x,center(bind)-center('name CA'))
        mat=mat@np.diag([1,-1,-1]) if os.getenv('FLIP') else mat
        mat=turn(mat,float(os.getenv('ANGLE','0')))
        box=bind+' and name CA'
    else:
        mat=camera(x,center(loop+' and name CA')-center('name CA'))
        topfront=mat.copy()
        a=np.radians(float(os.getenv('TILT','32')))
        mat=mat@np.array([[1,0,0],[0,np.cos(a),np.sin(a)],[0,-np.sin(a),np.cos(a)]])
        box=loop+' and name CA'
    anchors={k:center(s+' and name CA') for k,s in loops.items()}
    c.set('cartoon_loop_radius',.36)
    c.show('cartoon','mol')
    if pp:
        c.create('coat',left)
        c.hide('everything','coat')
        c.show('surface','coat')
    else:
        c.create('coat','mol')
        c.hide('everything','coat')
        c.show('surface','coat')
    c.set('transparency',.82,'coat')
    shoot('overall',mat,'mol',3,1.42 if pp else 1.14,anchors,box)
    c.hide('surface')
    c.disable('coat')
    if not pp:
        top=topfront@np.array([[1,0,0],[0,0,1],[0,-1,0]])
        top=turn(top,float(os.getenv('ANGLE','0')))
        rows=csvread('04_residue_contributions')
        scores={site(r['Residue']):float(r['AggScore']) for r in rows}
        assert all(scores[site(r['Residue'])]==float(r['AggScore']) for r in rows)
        focus=sorted({site(r['Residue']) for r in rows if r['CDR'] and r['Type']=='hyd' and float(r['AggScore'])>0},key=lambda k:(-scores[k],k))[:4]
        names={site(r['Residue']):r['Residue'].replace('HIE','HIS') for r in rows}
        anchors={names[k]:side(k) for k in focus}
        c.create('detail_ribbon','mol')
        c.hide('cartoon','mol')
        c.show('cartoon','detail_ribbon')
        c.set('cartoon_transparency',.77,'detail_ribbon and not '+loop.replace('mol and ',''))
        c.set('cartoon_loop_radius',.42)
        sticks(region(focus))
        shoot('detail',top,loop,3.9,1.25,anchors)
        c.disable('detail_ribbon')
        c.hide('everything')
        c.set('transparency',0)
        paint('basewhite','#F1F3F4','mol')
        for i,(k,v) in enumerate(scores.items()):
            q=min(1,max(0,v/max(max(scores.values()),1e-9)))
            if not q:continue
            lo,hi,t=('#F1F3F4','#F4B04B',q/.35) if q<.35 else ('#F4B04B','#D9544D',(q-.35)/.65)
            col=(1-t)*rgb(lo)+t*rgb(hi)
            c.set_color('agg'+str(i),list(col))
            c.color('agg'+str(i),sel(k))
        c.show('surface','mol')
        shoot('pocket',top,'mol',3,1.19,{names[k]:side(k) for k in focus[:3]})
        data['scoremax']=max(scores.values())
        pos={site(r['Residue']) for r in rows if r['Type']=='pos'}
        neg={site(r['Residue']) for r in rows if r['Type']=='neg'}
        paint('basewhite','#F1F3F4','mol')
        for tag,keys,hexcolor in [('posOnly',pos-neg,'#5186BC'),('negOnly',neg-pos,'#C9625D'),('shared',neg&pos,'#9579A5')]:
            if keys:paint(tag,hexcolor,region(keys))
        shoot('charge',top,'mol',3,1.19,{})
        session='antibody_fv_4hkz_cns.pse' if '4HKZ' in meta['template'] else 'antibody_fv_cns.pse'
    else:
        cand=[r for r in csvread('refined_interactions') if r['kind'] in ('氢键','盐桥候选') and float(r['distance_A'])<=4]
        choices=[];seen=set()
        for r in sorted(cand,key=lambda t:(t['kind']=='氢键',float(t['distance_A']))):
            k,l=r['atom1'],r['atom2']
            if k.startswith(ag+':'):k,l=l,k
            if site(k) not in cdr or set([site(k),site(l)])&seen:continue
            choices.append((k,l,'H' if r['kind']=='氢键' else 'S',float(r['distance_A'])))
            seen.update([site(k),site(l)])
            if len(choices)>=4:break
        if not choices:raise ValueError('No CDR polar contacts for annotated detail')
        data['contacts']=choices
        anchors={}
        c.hide('cartoon')
        c.show('cartoon','byres (mol within 5 of '+region(seen)+')')
        c.set('cartoon_transparency',.52)
        c.set_color('saltcolor',[.96,.47,.075])
        c.set('dash_width',3)
        c.set('dash_gap',.20)
        c.set('dash_length',.22)
        c.set('dash_radius',.066)
        for i,(k,l,kind,d) in enumerate(choices):
            u,v=atom(k),atom(l)
            assert c.count_atoms(u)==c.count_atoms(v)==1 and abs(c.get_distance(u,v)-d)<.01
            c.distance('polar'+str(i),u,v)
            c.set('dash_color','saltcolor' if kind=='S' else 'teal','polar'+str(i))
            anchors[k]=center(u);anchors[l]=center(v)
        c.hide('labels')
        sticks(region(seen))
        def detail_view(deg):
            theta=np.radians(deg)
            return mat@np.array([[1,0,0],[0,np.cos(theta),np.sin(theta)],[0,-np.sin(theta),np.cos(theta)]])
        def separation(view):
            v=np.array(list(anchors.values()))@view
            a,b=v[::2,:2],v[1::2,:2]
            y=np.sort((a[:,1]+b[:,1])/2)
            return min(np.diff(y),default=0)+.5*min(a[:,0]-b[:,0])+.25*min(np.linalg.norm(a-b,axis=1))
        vm=max(map(detail_view,range(-85,90,5)),key=separation)
        shoot('detail',turn(vm,float(os.getenv('DETAIL','0'))),region(seen),4.8,1.3,anchors)
        c.hide('everything')
        for n in range(len(choices)):c.disable('polar'+str(n))
        c.set('transparency',0)
        c.set('cartoon_transparency',0)
        epitope='(byres ('+left+' within 8.0 of '+loop+'))'
        c.select('epitope_8A',epitope)
        c.deselect()
        paint('apolar','#E4B477',left+' and resn ALA+ILE+LEU+VAL+PRO+MET+PHE+TRP+CYS+CYX')
        paint('polarface','#9DCAD9',left+' and not resn ALA+ILE+LEU+VAL+PRO+MET+PHE+TRP+CYS+CYX')
        c.create('local_face',epitope)
        c.hide('everything','local_face')
        c.show('surface','local_face')
        c.show('cartoon',loop)
        pocketkeys=[k for k,_,_,_ in choices]
        for r in pairs:
            k=r['atom1']
            if cdr.get(site(k))=='H2':
                pocketkeys.append(k)
                break
        sticks(region([site(k) for k in pocketkeys]))
        shoot('pocket',turn(mat,float(os.getenv('POCKET','60'))),epitope+' or '+loop,3.6,1.2,{k:center(sel(site(k))+' and name CA') for k in pocketkeys})
        session='piper_antigen_antibody_cns.pse'
    data['session']=session
    c.scene('overall','recall',animate=0)
    c.save(session)
    P('projection.json').write_text(json.dumps(data,indent=2))
try:
    main()
except BaseException:
    traceback.print_exc()
    c.quit(1)
else:c.quit(0)
