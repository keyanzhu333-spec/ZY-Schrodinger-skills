"""Assemble CNS-style panels from projections and native result tables. Run using Schrodinger run.exe."""

import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

import json,os,csv,sys,re
from pathlib import Path as P
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,colors,patches,lines,patheffects
plt.rcParams['font.family']='sans-serif'
plt.rcParams['font.sans-serif']=['Arial','DejaVu Sans','Liberation Sans']
plt.rcParams['svg.fonttype']='none'
ink='#20364A';gray='#4D6171';blue='#5B8FD6';red='#D9544D';teal='#337F84'
plt.rcParams.update({'pdf.fonttype':42,'ps.fonttype':42,'font.size':7,'text.color':ink,'axes.edgecolor':gray,'axes.labelcolor':ink,'axes.linewidth':.6,'axes.spines.top':False,'axes.spines.right':False,'xtick.color':gray,'ytick.color':gray,'xtick.major.size':2.5,'ytick.major.size':2.5,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'legend.frameon':False})
from common_env import require_matplotlib_panel_alignment
from PIL import Image
def load(n):return json.loads(P(n+'.json').read_text('utf8'))
def rows(n):
    with open(n+'.csv',encoding='utf-8-sig') as f:return list(csv.DictReader(f))
def short(k):
    t=k.split(':')[1].split('.')[0]
    return ('His' if t[:3] in ('HID','HIE') else t[:3].title())+t[3:]
def key(k):return re.sub(':[A-Z]{3}',':',k.split('.')[0])
def idx(k):return int(re.search(r'\d+',k)[0]),k[-1]
M=load('summary');D=load('projection')
pp='refined' in M
dpi=int(os.getenv('FIG_DPI',600))
pal=dict(H1=blue,H2='#42949E',H3=red,L1='#926BA4',L2='#C58A31',L3='#549670')
if pp:
    rank=M['refined']['rank']
    target='VHH D3-L11  /  lysozyme' if M['preparation']['source'].lower()=='1zvy.pdb' else 'VHH  /  antigen'
    cdr=M['CDRs']
    stem='CNS_00_PIPER抗原抗体对接多面板发表级总图'
    names=['3D_01_抗原抗体复合物整体结构图','3D_02_整体与抗原表位_CDR界面放大图','3D_03_局部抗原表位三维口袋与CDR互补表面图','04_CNS团簇富集度与能量气泡图','05_CNS抗原抗体界面接触距离矩阵热图']
else:
    target='Trastuzumab Fv' if '4HKZ' in M['template'] else 'Antibody Fv'
    stem='CNS_00_抗体Fv三维结构与可开发性斑块发表级总图'
    names=['3D_01_抗体Fv整体结构与六条CDR环三维图','3D_02_整体与CDR结合面局部放大图','3D_03_抗体表面聚集热点斑块三维口袋表面图','3D_04_抗体正负电斑块残基分布图']
    scores={r['Residue'].replace('HIE','HIS'):float(r['AggScore']) for r in rows('04_residue_contributions')}
    total=float(M['descriptors']['All_AggScore']);h3=next(float(r['AggScore']) for r in M['cdr'] if r['CDR']=='H3')
# CDR centers can fall into an empty loop. Prefer a projected CA actually visible on its ribbon.
with Image.open('overall.png') as img:
    rgb=np.asarray(img.convert('RGB'),dtype=float)/255
    h,w=rgb.shape[:2]
    for k,pts in D['overall']['ca_pixels'].items():
        goal=np.array(colors.to_rgb(pal[k]))
        def loss(pt):
            u,v=pt
            col=rgb[round((1-v)*h),round(u*w)]
            return np.linalg.norm(col-goal)+.45*np.linalg.norm(np.array(pt)-D['overall']['labels'][k])
        D['overall']['labels'][k]=min(pts,key=loss)
def canvas(w,h):
    global f,W,H
    W=w;H=h
    f=plt.figure(figsize=(w,h),dpi=110,facecolor='white')
def axes(x,y,w,h):
    return f.add_axes([x/W,y/H,w/W,h/H])
def txt(x,y,s,size=8,col=ink,bold=False,ha='left',**kw):
    return f.text(x/W,y/H,s,fontsize=size,color=col,ha=ha,va='center',weight='bold' if bold else 'normal',**kw)
def panel(x,y,letter,title):
    if letter:txt(x,y,letter,11,'#152435',True)
    txt(x+(.23 if letter else 0),y,title,8.8,ink,True)
def line(p,q,dash=False,col='#667985',width=.6):
    f.add_artist(lines.Line2D([p[0]/W,q[0]/W],[p[1]/H,q[1]/H],transform=f.transFigure,color=col,lw=width,ls=(0,(4,3)) if dash else '-',path_effects=[patheffects.withStroke(linewidth=width+.75,foreground='white')]))
def pic(n,x,y,w,h):
    asp=D[n]['aspect']
    a=min(w,asp*h);b=a/asp
    x+=(w-a)/2;y+=(h-b)/2
    ax=axes(x,y,a,b)
    with Image.open(n+'.png') as im:
        im.thumbnail((int(a*dpi),int(b*dpi)),Image.Resampling.LANCZOS)
        ax.imshow(np.asarray(im),aspect='auto',interpolation='none')
    ax.axis('off')
    return lambda u,v:(x+a*u,y+b*v)
def lead(p,q,label,color=ink,left=True,size=7):
    line(p,q,False,gray,.55)
    f.add_artist(lines.Line2D([p[0]/W],[p[1]/H],marker='o',markersize=2.7,mec='white',mew=.45,mfc=color,transform=f.transFigure))
    txt(q[0]+(-.035 if left else .035),q[1],label,size,color,True,'right' if left else 'left',bbox=dict(facecolor='white',alpha=.96,edgecolor='none',pad=.75))
def labels(n,project,items,xl,xr,bottom,top,size=7):
    for left in (True,False):
        z=sorted([(project(*D[n]['labels'][k]),name,col) for k,name,col,side in items if side==left],key=lambda i:i[0][1])
        if not z:continue
        gap=min(.36,(top-bottom)/max(1,len(z)-1))
        yp=[max(bottom,min(top,p[1])) for p,_,_ in z]
        for i in range(1,len(z)):yp[i]=max(yp[i],yp[i-1]+gap)
        yp[-1]=min(top,yp[-1])
        for i in reversed(range(len(z)-1)):yp[i]=min(yp[i],yp[i+1]-gap)
        for (p,name,col),y in zip(z,yp):lead(p,(xl if left else xr,y),name,col,left,size)
def strip(x,y,w,pairs,size=7):
    for j,(s,col) in enumerate(pairs):
        u=x+w*(j+.5)/len(pairs)
        txt(u,y,s,size,col,True,'center')
def overall(full):
    if full:
        panel(.2,H-.21,'',target+'     /     '+(f'Prime-refined cluster {rank}' if pp else 'Variable domains and CDR loops'))
        t=pic('overall',.52,.36,W-1.04,H-.76)
        items=[(k,'CDR '+k,pal[k],False if pp else k[0]=='H') for k in D['overall']['labels']]
        labels('overall',t,items,.72,W-.72,1.15,H-.57,8.2)
        strip(.5,.22,W-1,[('Antigen','#427357'),('VHH framework','#4D6D8A')] if pp else [('Heavy chain  /  VH','#4D6D8A'),('Light chain  /  VL','#697987')],8.3)
        return
    panel(.12,H-.17,'a',target+('    /    Prime-refined cluster '+str(rank) if pp else '    /    CDR architecture'))
    t=pic('overall',.03,H-2.58,2.91,2.18)
    x1,y1,x2,y2=D['overall']['box']
    a,b=t(x1-.03,y1-.04);c,d=t(x2+.03,y2+.04)
    u=pic('detail',3.29,H-2.66,3.43,2.34)
    line((c,d),u(.05,.97),True)
    line((c,b),u(.05,.03),True)
    for p,q in [((a,b),(a,d)),((a,d),(c,d)),((c,d),(c,b)),((c,b),(a,b))]:line(p,q)
    strip(.10,H-2.70,2.77,[(k,pal[k]) for k in D['overall']['labels']],7.1)
    if pp:
        items=[]
        for i,(k,l,kind,dist) in enumerate(D['contacts'],1):
            items.extend([(k,f"{i}   {cdr[key(k)]}\n{short(k)}",ink,False),(l,f"Ag {short(l)}\n{i}   {dist:.2f} Å",teal if kind=='H' else '#965016',True)])
        labels('detail',u,items,3.62,6.5,H-2.37,H-.54,6.35)
        txt(5.06,H-2.70,'H bond  /  teal      ·      Salt bridge candidate  /  orange',6.5,gray,False,'center')
    else:
        items=[(k,k[0]+':'+short(k),red if k[0]=='H' else ink,k[0]=='H') for k in D['detail']['labels']]
        labels('detail',u,items,3.60,6.47,H-2.33,H-.50,7)
        txt(4.98,H-2.70,'Paratope view     /     selected aromatic side chains',6.8,gray,False,'center')
def surface(x,y,w,h,full=False):
    if full:panel(.20,H-.21,'',target+'    /    '+('Epitope and CDRs' if pp else 'Residue AggScore'))
    t=pic('pocket',x+.13,y+.43,w-.26,h-.53)
    if pp:
        items=[(k,cdr[key(k)]+' '+short(k),ink,D['pocket']['labels'][k][0]<.5) for k in D['pocket']['labels']]
        strip(x,y+.16,w,[('Hydrophobic','#965720'),('Other residues','#34758A')],7.3)
    else:
        items=[(k,k[0]+':'+short(k)+'\n'+f'{scores[k]:.2f}',ink,k[0]=='H') for k in D['pocket']['labels']]
        ax=axes(x+.30,y+.24,w-.60,.085)
        mx=D['scoremax']
        cm=colors.LinearSegmentedColormap.from_list('agg',[(0,'#F1F3F4'),(.35,'#F4B04B'),(1,'#D9544D')])
        ax.imshow([np.linspace(0,mx,256)],aspect='auto',extent=[0,mx,0,1],cmap=cm)
        ax.set(yticks=[],xticks=[0,mx*.35,mx])
        ax.set_xticklabels(['0',f'{mx*.35:.2f}',f'{mx:.2f}'])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0)
    pad=.83 if full else .6
    labels('pocket',t,items,x+pad,x+w-pad,y+.64,y+h-.20,7.8 if full else 6.2)
def charge(x,y,w,h):
    pic('charge',x,y+.23,w,h-.22)
    strip(x,y+.13,w,[('Positive','#376BA5'),('Negative','#AC4646'),('Both','#785D91')],7.2)
def bars(x,y,w,h):
    z=M['cdr'];names=[r['CDR'] for r in z];yc=np.arange(6)
    for j,(field,title) in enumerate([('length','Length (aa)'),('AggScore','AggScore')]):
        ax=axes(x+j*w*.50,y,w*.4,h)
        ax.barh(yc,[float(r[field]) for r in z],color=[pal[k] for k in names],height=.62)
        ax.set_yticks(yc,names)
        ax.set_xlabel(title)
        ax.set_ylim(5.6,-.6)
        ax.set_xlim(0,12 if j==0 else max(38,h3*1.2))
        ax.set_axisbelow(True);ax.grid(axis='x',c='#E7ECEF',lw=.52)
        ax.tick_params(axis='y',length=0)
        if j==1:ax.text(h3-.5,2,f'{h3:.2f}',ha='right',va='center',color='white',weight='bold')
def patches_plot(x,y,w,h):
    z=rows('02_surface_patches_aggscore')
    ax=axes(x,y,w,h)
    for t,n,col,m in [('hyd','Hydrophobic','#C68128','o'),('pos','Positive','#5186BC','^'),('neg','Negative','#C9625D','s')]:
        v=[r for r in z if r['Type']==t]
        ax.scatter([float(r['Area_A2']) for r in v],[float(r['Score']) for r in v],s=20,marker=m,c=col,lw=.45,edgecolors='white',label=f'{n}  ({len(v)})')
    ax.set(xlabel='Patch area (Å²)',ylabel='Patch score')
    ax.margins(.09);ax.grid(c='#E7ECEF',lw=.5);ax.set_axisbelow(True)
    ax.legend(loc='upper left',fontsize=6.4,handletextpad=.2,borderpad=.1)
def bubble(x,y,w,h):
    ax=axes(x,y,w,h)
    for r,q in zip(M['clusters'],M['rigid_quality']):
        pt=r['energy'],r['population'];n=q['clash_pairs'];i=q['rank']
        col=teal if not n else '#CC8F37' if n==1 else '#B95247'
        ax.scatter(*pt,s=q['delta_SASA_A2']*.123,color=col,ec=ink if i==rank else 'white',lw=1.15 if i==rank else .55)
        ax.text(*pt,str(i),ha='center',va='center',weight='bold',color='white',fontsize=6.4)
    ax.margins(.12,.16)
    ax.grid(color='#E8EDF1',lw=.5);ax.set_axisbelow(True)
    ax.set(xlabel='PIPER energy score',ylabel='Cluster members')
    strip(x-.1,y+h+.12,w+.2,[('0 clashes',teal),('1 clash','#936112'),('≥2 clashes','#AD423E')],6.7)
    txt(x+w/2,y-.48,'Circle area scales with ΔSASA     ·     Numbers denote rank',6.4,gray,False,'center')
def heat(x,y,w,h):
    pairs=[r for r in rows('refined_pairs') if key(r['receptor']) in cdr]
    X=sorted({r['receptor'] for r in pairs},key=idx)
    Y=sorted({r['ligand'] for r in pairs},key=idx)
    A=np.full((len(Y),len(X)),np.nan)
    mark={}
    for r in pairs:A[Y.index(r['ligand']),X.index(r['receptor'])]=float(r['min_A'])
    for r in rows('refined_interactions'):
        if r['kind'] not in ('氢键','盐桥候选'):continue
        a,b=r['atom1'].split('.')[0],r['atom2'].split('.')[0]
        if key(b) in cdr:a,b=b,a
        if a in X and b in Y:mark.setdefault((X.index(a),Y.index(b)),set()).add('H' if r['kind']=='氢键' else 'S')
    ax=axes(x,y,w,h)
    cm=colors.LinearSegmentedColormap.from_list('contact',['#124C60','#438999','#C1DED7','#F6E1A9'])
    cm.set_bad('#EDF1F4')
    lo=min(2.5,np.nanmin(A))
    im=ax.imshow(A,cmap=cm,vmin=lo,vmax=4.5,aspect='auto')
    for (i,j),letters in mark.items():
        ax.text(i,j,''.join(sorted(letters)),ha='center',va='center',fontsize=min(6,h*60/len(Y)),weight='bold',color='white' if A[j,i]<3.45 else ink)
    ax.set_xticks(range(len(X)),list(map(short,X)),rotation=42,ha='right')
    ax.set_yticks(range(len(Y)),list(map(short,Y)))
    ax.tick_params(length=0,pad=2,labelsize=min(6.6,h*60/len(Y)))
    ax.spines[:].set_visible(False)
    for j in range(len(X)-1):ax.axvline(j+.5,lw=.5,c='white')
    for j in range(len(Y)-1):ax.axhline(j+.5,lw=.5,c='white')
    for k in ['H1','H2','H3']:
        inds=[i for i,u in enumerate(X) if cdr[key(u)]==k]
        if not inds:continue
        u=x+min(inds)*w/len(X);width=len(inds)*w/len(X)
        f.add_artist(patches.Rectangle((u/W,(y+h+.03)/H),width/W,.14/H,transform=f.transFigure,fc=pal[k],ec='white',lw=.6))
        txt(u+width/2,y+h+.10,k,6.3,'white',True,'center')
    cb=axes(x+w+.23,y+.5,.12,h-.58)
    f.colorbar(im,cax=cb,ticks=[lo,3.5,4.5])
    txt(x+w+.18,y+h+.09,'Min. (Å)',7,ink,True)
    txt(x+w+.14,y+.31,'H   H bond',6.6)
    txt(x+w+.14,y+.15,'S   Salt bridge*',6.6)
    txt(x+w+.14,y-.01,'*   Candidate',6.4,gray)
    txt(x+w+.14,y-.18,'Gray   ≥4.5 Å',6.4,gray)
def finish(name,plate=False):
    if plate:
        grid=[axes(*box) for box in [(.1,5.71,7,2.78),(.1,2.95,3.43,2.68),(3.67,2.95,3.43,2.68),(.1,.05,7,2.82)]]
        for ax in grid:ax.set_axis_off();ax.patch.set_alpha(0)
        require_matplotlib_panel_alignment(f,axes=grid,panel_ids=['a','b','c','d'],row_groups=[['b','c']],column_groups=[['a','d']],json_out='alignment.json')
    f.savefig(name+'.png',dpi=dpi,facecolor='white')
    if plate:f.savefig(name+'.pdf',dpi=dpi,facecolor='white')
    plt.close(f)
canvas(6.4,4.65);overall(True);finish(names[0])
canvas(7.2,2.94);overall(False);finish(names[1])
canvas(6.4,4.86);surface(.1,.07,6.2,4.42,True);finish(names[2])
if pp:
    canvas(5.4,3.7);panel(.18,3.48,'','PIPER clusters    /    rigid-body poses');bubble(.65,.65,4.4,2.44);finish(names[3])
    canvas(6.8,4.8);panel(.2,4.56,'','Antigen contacts with VHH loops    /    minimum heavy-atom distance');heat(.66,.58,4.88,3.50);finish(names[4])
else:
    canvas(6.4,4.83);panel(.20,4.62,'','Electrostatic patch membership    /    paratope view');charge(.2,.08,6,4.25);finish(names[3])
canvas(7.2,8.56)
overall(False)
panel(.12,5.48,'b','Epitope surface    /    8 Å neighborhood' if pp else 'Residue AggScore    /    paratope view')
surface(.10,2.94,3.42,2.4)
if pp:
    panel(3.70,5.48,'c','Rigid-body docking clusters')
    bubble(4.16,3.48,2.83,1.60)
    panel(.12,2.70,'d','Epitope contacts with VHH loops    /    minimum heavy-atom distance')
    heat(.67,.52,5.25,1.72)
else:
    panel(3.70,5.48,'c','Loop length and aggregation score')
    bars(4.02,3.49,3.28,1.70)
    txt(5.33,3.03,f'H3 accounts for {100*h3/total:.1f}% of the Fv AggScore',7,ink,True,'center')
    panel(.12,2.70,'d',f'Surface patches    /    {len(M["patches"])} patches across the Fv')
    charge(.10,.06,3.42,2.48)
    patches_plot(4.16,.51,2.83,1.94)
finish(stem,True)
if dpi==600:
    M['CNS']=dict(figures=[n+'.png' for n in names]+[stem+'.png',stem+'.pdf'],session=D['session'],dpi=dpi,projection='projection.json')
    if not pp:M['CNS'].update(H3_percent=round(100*h3/total,3),n_patch_residues=len(scores),score_max=D['scoremax'])
    P('summary.json').write_text(json.dumps(M,ensure_ascii=False,indent=2),'utf8')
