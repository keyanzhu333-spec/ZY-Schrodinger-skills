"""A 182.9 mm image plate plus quantitative panels. All coordinates in inches."""

import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

import json, sys, math
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator
from PIL import Image
plt.rcParams['font.family']='sans-serif'
plt.rcParams['font.sans-serif']=['Arial','DejaVu Sans','Liberation Sans']
plt.rcParams['svg.fonttype']='none'
plt.rcParams.update({'pdf.fonttype':42,'font.size':7.5,'axes.spines.right':False,'axes.spines.top':False,
    'axes.linewidth':.65,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':2.5,'ytick.major.size':2.5,
    'text.color':'#213C50','axes.labelcolor':'#213C50','axes.edgecolor':'#647581','xtick.color':'#364E61','ytick.color':'#364E61'})
ink='#213C50'
blue='#446B8D'
orange='#C7761B'
teal='#0F766E'
magenta='#AD2864'
gray='#637787'
ratio=1848/2352

def fmt(v,n=3):
    return f'{float(v):.{n}f}'.replace('-','−') if v not in (None,'') else 'n/a'

def audit(fig,axes,work,name):
    ids=list('abcdefghi')[:len(axes)]
    box=np.array([a.get_position().bounds for a in axes])
    if np.ptp(box[:,1])>1.e-5 or np.ptp(box[:,3])>1.e-5:raise ValueError('Mismatched panel heights')
    _env.require_matplotlib_panel_alignment(fig,axes=axes,panel_ids=ids,row_groups=[ids],json_out=work/(name+'.json'))

class Plate:
    def __init__(self,w,cfg,ht):
        self.w=w
        self.i=cfg['i']
        self.v=json.loads((w/'view.json').read_text())
        self.s=cfg['scores']
        self.q=cfg['shifts']
        self.W=7.2
        self.H=ht
        self.f=plt.figure(figsize=(self.W,ht),dpi=140)
        self.panels=[]
    def ax(self,x,y,b,h):
        return self.f.add_axes([x/self.W,1-(y+h)/self.H,b/self.W,h/self.H])
    def txt(self,x,y,s,size=8,col=ink,bold=False,ha='left',**kw):
        return self.f.text(x/self.W,1-y/self.H,s,fontsize=size,color=col,ha=ha,va='center',
                       fontweight='bold' if bold else 'normal',zorder=12,**kw)
    def line(self,x,y,u,v,c=gray,lw=.6,ls='-',level=6):
        self.f.add_artist(Line2D([x/self.W,u/self.W],[1-y/self.H,1-v/self.H],color=c,lw=lw,ls=ls,
                                        transform=self.f.transFigure,zorder=level,solid_capstyle='round'))
    def panel(self,x,y,letter,title):
        if letter:self.txt(x,y,letter,12,ink,True)
        self.txt(x+(.24 if letter else 0),y,title,9.4,ink,True)
    def pic(self,name,x,y,b,h):
        im=Image.open(self.w/(name+'.png')).convert('RGB')
        # Use the same isotropic scale in both dimensions and centre the source.
        r=im.height/im.width
        width=min(b,h/r)
        left=x+(b-width)/2
        top=y+(h-width*r)/2
        ax=self.ax(left,top,width,width*r)
        ax.imshow(np.asarray(im),interpolation='none',aspect='auto')
        ax.set_axis_off()
        return lambda q:(left+q[0]*width,top+q[1]*width*r)
    def scale(self,x,y,physical,span):
        n=max([k for k in [.25,.5,1,2,5,10,20,50,100] if k*physical/span<=.74] or [.1])
        dx=n*physical/span
        self.line(x,y,x+dx,y,ink,1.2)
        self.txt(x+dx/2,y-.095,f'{n:g} Å',7,ink,True,'center')
    def key(self,x,y,items):
        for color,label,length in items:
            self.line(x,y,x+.15,y,color,2.6)
            self.txt(x+.21,y,label,7.6,ink)
            x+=length
    def legend(self,y):
        i=self.i
        items=[('#E28E2C','Top-ranked ligand',1.39)]
        if i==0 and (self.w/'crystal.pdb').is_file():items.append(('#90BFC6','Crystal ligand',1.21))
        if i==1:items.extend([('#358989','5 Å shell',.87),('#A0AFBC','Initial',.72)])
        items.append(('#355C7D','Refined side chains' if i==1 else 'Pocket residues',1.48))
        if any(z['cov'] for z in self.v['links']):items.append((magenta,'Covalent bond',1.26))
        if any(not z['cov'] for z in self.v['links']):items.append((teal,'Hydrogen bond',1.22))
        self.key((7.2-sum(it[2] for it in items))/2,y,items)
    def headline(self):
        z=self.s[0]
        if self.i==0:
            return 'Docking score  '+fmt(z['docking_score'])+('    /    RMSD  '+fmt(z['RMSD_A'])+' Å' if z.get('RMSD_A') else '')
        if self.i==1:return 'IFDScore  '+fmt(z['IFDScore'])
        return 'cdock_affinity  '+fmt(z['cdock_affinity'])
    def whole(self):
        self.panel(.21,.25,'',['Glide docking','Induced-fit docking','Covalent docking'][self.i])
        self.txt(6.99,.25,self.headline(),9,ink,True,'right')
        self.pic('Whole',.15,.42,6.9,5.42)
        self.scale(.32,5.6,5.42,self.v['whole_height'])
        labels=[('#7A97B8','Receptor',1.14),('#E28E2C','Top-ranked ligand',1.5)]+\
                  ([('#90BFC6','Crystal ligand',1.4)] if (self.w/'crystal.pdb').exists() else [('#358989','5 Å refinement shell',2)] if self.i==1 else [])
        self.key((7.2-sum(z[2] for z in labels))/2,5.996,labels)
    def detail(self,y,letter):
        self.panel(.12,y+.17,letter,['Glide binding pose','Induced-fit side-chain rearrangement','Covalent attachment'][self.i])
        self.txt(7.04,y+.17,self.headline(),8.5,ink,True,'right')
        left=self.pic('Whole',.02,y+.36,3.15,2.65)
        right=self.pic('Detail',3.32,y+.38,3.77,2.63)
        box=np.array([left(q) for q in self.v['box']])
        x0,y0=box.min(0)-.108
        x1,y1=box.max(0)+.108
        for yy,edge in [(y0,y+.52),(y1,y+2.89)]:
            self.line(x1,yy,3.23,edge,'white',1.5)
            self.line(x1,yy,3.23,edge,'#718796',.54)
        for c,lw,ls in [('white',1.9,'-'),(ink,.95,(0,(3,2)))]:
            self.f.add_artist(FancyBboxPatch((x0/self.W,1-y1/self.H),(x1-x0)/self.W,(y1-y0)/self.H,boxstyle='round,pad=0.002,rounding_size=0.006',transform=self.f.transFigure,facecolor='none',edgecolor=c,lw=lw,ls=ls,zorder=7))
        self.scale(.19,y+2.946,3.15*ratio,self.v['whole_height'])
        labs=[]
        for z in self.v['labels']:
            x,t=right(z['xy'])
            title=z['text']
            if self.i==1 and z['shift'] is not None and (z['shift']>.8 or z['text'].startswith('Phe')):title+='\n'+fmt(z['shift'],2)+' Å'
            labs.append([x,t,title,ink])
        for z in self.v['links']:
            x,t=right(z['xy'])
            labs.append([x,t,fmt(z['length'],2)+' Å',magenta if z['cov'] else teal])
        # Search blank areas on the actual rendered bitmap. Penalize crossing bonds,
        # existing labels, other leaders and the boundary of the magnified panel.
        im=np.asarray(Image.open(self.w/'Detail.png').convert('RGB').resize((480,377)))
        mask=im.min(2)<237
        area=np.pad(mask.cumsum(0).cumsum(1),((1,0),(1,0)))
        leftedge,topedge=right((0,0))
        def screen(x,t):
            return np.clip(((x-leftedge)*377/2.63).astype(int),0,479),np.clip(((t-topedge)*377/2.63).astype(int),0,376)
        used=[]
        for x,t,title,c in sorted(labs,key=lambda z:(z[3]==ink,abs(z[0]-5.2))):
            hw=max(.185,.032*max(len(o) for o in title.splitlines()))+.045
            hh=.097 if '\n' not in title else .165
            xx,yy=np.meshgrid(np.arange(3.305+hw,7.13-hw,.033),np.arange(y+.34+hh,y+3.068-hh,.033))
            xx,yy=xx.flatten(),yy.flatten()
            fraction=np.minimum(1,1/np.maximum(1e-6,np.maximum(abs(x-xx)/hw,abs(t-yy)/hh)))
            ex=xx+(x-xx)*fraction
            ey=yy+(t-yy)*fraction
            dx,dy=ex-x,ey-t
            length=np.hypot(dx,dy)
            ix,iy=screen(xx-hw,yy-hh)
            jx,jy=screen(xx+hw,yy+hh)
            pixels=area[jy,jx]+area[iy,ix]-area[jy,ix]-area[iy,jx]
            score=3*pixels+abs(length-(.21 if c!=ink else .39))+.15*abs(dy)+.25*np.minimum(abs(dx),abs(dy))
            score+=30*(length<.115)+.15*(abs(ey-yy)/hh)**2
            for u,v,sw,sh,xa,ya,xb,yb in used:
                score+=300*((abs(xx-u)<sw+hw+.03)&(abs(yy-v)<sh+hh+.025))
                for f in np.linspace(0,1,9):
                    score+=30*((abs(xx-(xa+(xb-xa)*f))<hw)&(abs(yy-(ya+(yb-ya)*f))<hh))
                    score+=30*((abs(x+dx*f-u)<sw)&(abs(t+dy*f-v)<sh))
                cross=(xa-x)*dy-(ya-t)*dx
                cross2=(xb-x)*dy-(yb-t)*dx
                score+=10*((cross*cross2<0)&((((x-xa)*(yb-ya)-(t-ya)*(xb-xa))*((ex-xa)*(yb-ya)-(ey-ya)*(xb-xa)))<0))
            for f in np.linspace(.14,1,18):
                ii,jj=screen(x+dx*f,t+dy*f)
                score+=.92*mask[jj,ii]
            k=score.argmin()
            u,v=xx[k],yy[k]
            used.append((u,v,hw,hh,x,t,ex[k],ey[k]))
            self.line(ex[k],ey[k],x,t,'white',1.25)
            self.line(ex[k],ey[k],x,t,gray if c==ink else c,.55)
            self.txt(u,v,title,7.8,c,True,'center',bbox=dict(facecolor='white',edgecolor='none',pad=.47))
        self.legend(y+3.23)
        if self.i==2:
            z=next(z for z in self.v['links'] if z['cov'])
            self.txt(1.62,y+.47,f"{z['res']} {z['atom']}—{z['lig']}  ({fmt(z['length'],2)} Å)",8,magenta,True,'center')
    def pocket(self,x,y,b,h,letter):
        self.panel(x+.1,y+.17,letter,['Pocket hydropathy','Refined pocket hydropathy','Covalent pocket hydropathy'][self.i])
        self.pic('Pocket',x+.02,y+.29,b-.04,h-.825)
        self.scale(x+.15,y+h-.58,min(h-.825,(b-.04)*ratio),self.v['surface_height'])
        cmap=LinearSegmentedColormap.from_list('kd',['#4A7C9B','#F1F3F5','#C89D7C'])
        ax=self.ax(x+.24,y+h-.388,b-.48,.09)
        ax.imshow(np.arange(256)[None,:],cmap=cmap,aspect='auto')
        ax.set_axis_off()
        for u,label,ha in [(.24,'−4.5   Polar','left'),(b/2,'0','center'),(b-.24,'Hydrophobic   +4.5','right')]:
            self.txt(x+u,y+h-.164,label,7.45,ink,False,ha)
    def quant(self,y,letter,h):
        i=self.i
        self.panel(.12,y+.16,letter,['Glide score and individual terms','Side-chain displacement and IFD scores','Covalent pose scores and bond geometry'][i])
        axes=[]
        def axis(x,width,title):
            if i==1:
                if not axes:
                    self.ifd_grid=self.f.add_gridspec(1,5,left=.47/7.2,right=6.94/7.2,
                        bottom=1-(y+.65+h)/self.H,top=1-(y+.65)/self.H,wspace=.475/.914)
                a=self.f.add_subplot(self.ifd_grid[0,:3] if not axes else self.ifd_grid[0,len(axes)+2])
            else:a=self.ax(x,y+.65,width,h)
            axes.append(a)
            a.set_title(title,fontsize=8.1,weight='bold',pad=7,color=ink)
            a.tick_params(labelsize=7.1,pad=2)
            return a
        if i==1:
            data=sorted([z for z in self.q if z.get('symmetry_min_A')],key=lambda z:-float(z['symmetry_min_A']))
            a=axis(.47,3.46,'Side-chain RMSD (Å)')
            v=np.array([float(z['symmetry_min_A']) for z in data])
            if len(v):
                xx=np.arange(len(v))
                colors=np.where(v>.8,orange,blue)
                a.vlines(xx,0,v,color=colors,lw=1.12)
                a.scatter(xx,v,c=colors,s=16,zorder=3)
                a.axhline(.8,lw=.7,color=orange,ls=(0,(3,3)))
                step=max(1,math.ceil(len(xx)/22))
                multi=len(set(z['residue'].split(':')[0] for z in data))>1
                ticktexts=[z['residue'].title() if multi else z['residue'].split(':')[-1].title() for z in data]
                a.set_xticks(xx[::step],ticktexts[::step],rotation=58,ha='right',rotation_mode='anchor')
                a.set_ylim(0,max(.99,v.max()*1.2))
                a.set_xlim(-.64,len(v)-.42)
                a.yaxis.set_major_locator(MaxNLocator(5))
                a.text(0,v[0]+a.get_ylim()[1]*.075,fmt(v[0],2),ha='center',color=orange if v[0]>.8 else blue,weight='bold')
            else:a.text(.5,.5,'No matched side chains',ha='center',transform=a.transAxes)
            self.txt(.13,y+h+1.31,'Equivalent side-chain atoms are symmetry-corrected. The dashed line marks 0.8 Å.',7.1,gray)
            columns=[(4.58,.98,'IFDScore','IFDScore'),(5.94,.99,'Prime (kcal/mol)','Prime_Energy')]
        elif i==0:
            columns=[(.48+1.365*j,1.06,title,k) for j,(title,k) in enumerate([('Docking score','docking_score'),('vdW','evdw'),('Coulomb','ecoul'),('Lipo','lipo'),('H-bond','hbond')])]
            self.txt(.13,y+h+1.126,'Pose rank is shown vertically. vdW and Coulomb are in kcal/mol. The displayed terms do not sum to the docking score.',7.12,gray)
        else:
            z=next(z for z in self.v['links'] if z['cov'])
            columns=[(.48+2.31*j,1.82,title,k) for j,(title,k) in enumerate([('cdock_affinity','cdock_affinity'),('Docking score','docking_score'),(f"{z['res']} {z['atom']}—{z['lig']} (Å)",'bond_A')])]
            self.txt(.13,y+h+1.126,'Rows follow CovDock affinity rank. Distances are measured in each predicted covalent product.',7.14,gray)
        for j,(x,w,label,k) in enumerate(columns):
            a=axis(x,w,label)
            vals=np.array([float(z[k]) if z.get(k) else np.nan for z in self.s])
            yy=np.arange(1,len(vals)+1)
            a.set_ylim(len(vals)+.6,.35)
            a.set_yticks(yy if len(vals)<=16 else yy[::math.ceil(len(vals)/12)])
            if j==0:a.set_ylabel('Complex rank' if i==1 else 'Pose rank',fontsize=7.5)
            else:a.tick_params(labelleft=False)
            a.set_axisbelow(True)
            a.grid(axis='y',color='#DFE6EB',lw=.55)
            a.scatter(vals,yy,s=20,c=[orange]+[blue]*(len(vals)-1),zorder=3)
            a.margins(x=.2)
            a.xaxis.set_major_locator(MaxNLocator(2 if w<1.2 else 3,steps=[1,2,2.5,5,10]))
            if i==1 and len(vals)>1 and np.isfinite(vals).all() and np.ptp(vals)>0:
                a.set_xticks([min(vals),max(vals)],[fmt(u,1) for u in (min(vals),max(vals))])
                a.tick_params(axis='x',labelsize=6.8)
            else:a.ticklabel_format(axis='x',useOffset=False)
            if not np.any(np.isfinite(vals)):a.text(.5,.5,'Unavailable',ha='center',transform=a.transAxes)
        audit(self.f,axes,self.w,'quant_alignment_'+str(round(h*100)))
    def save(self,name,pdf=False):
        self.f.savefig(self.w/(name+'.png'),dpi=600,facecolor='white')
        if pdf:
            self.f.savefig(self.w/(name+'.pdf'),dpi=600,facecolor='white')
            self.f.savefig(self.w/(name+'.svg'),dpi=600,facecolor='white')
        plt.close(self.f)

def compose(w,cfg):
    p=Plate(w,cfg,6.24);p.whole();p.save('whole_panel')
    p=Plate(w,cfg,3.47);p.detail(0,'');p.save('zoom_panel')
    p=Plate(w,cfg,6.36);p.pocket(0,0,7.2,6.36,'');p.save('surface_panel')
    p=Plate(w,cfg,3.63);p.quant(0,'',2.12);p.save('stats_panel')
    p=Plate(w,cfg,9.71)
    p.detail(0,'a')
    p.pocket(.02,3.49,3.52,3.48,'b')
    p.panel(3.76,3.66,'c','Schrödinger interaction diagram')
    p.pic('lid',3.76,3.838,3.32,3.033)
    # The structural hero spans the page. Check the paired middle panel slots
    # (different source aspect ratios are letterboxed), then quantitative axes.
    slots=[p.ax(x,3.49,3.52,3.48) for x in [.02,3.66]]
    for slot in slots:slot.set_axis_off()
    audit(p.f,slots,w,'structure_alignment')
    for slot in slots:slot.remove()
    p.quant(7.035,'d',1.17 if cfg['i']==1 else 1.37)
    p.save('plate',True)
