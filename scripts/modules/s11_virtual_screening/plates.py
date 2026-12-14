"""Publication plates. Run with Schrödinger run.exe from any directory."""

import sys as _sys
from pathlib import Path as _Path
_module_dir = _Path(__file__).resolve().parent
_sys.path[:0] = [str(_module_dir), str(_module_dir.parents[1])]
import common_env as _env

import sys,os,json,math,statistics,logging
# fontTools strips optional font metadata when embedding glyph subsets.
logging.getLogger('fontTools.subset').setLevel(logging.ERROR)
from pathlib import Path as P
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt,patches as pat,path as mp,colors as mc
from matplotlib.ticker import MaxNLocator
from matplotlib import patheffects as pe
from PIL import Image
import numpy as np
sys.dont_write_bytecode=True
from common_env import require_matplotlib_panel_alignment
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','DejaVu Sans'],'font.size':8,'svg.fonttype':'none','pdf.fonttype':42,'ps.fonttype':42,'axes.linewidth':.65,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#738695','axes.labelcolor':'#20374a','xtick.color':'#445768','ytick.color':'#445768','xtick.labelsize':7,'ytick.labelsize':7,'xtick.major.size':2,'ytick.major.size':2,'text.color':'#172D40'})
out=P(sys.argv[2]).resolve();os.chdir(sys.argv[1])
data=json.loads((out/'summary.json').read_text('utf8'));S=data['funnel'];T=data['hits'];R=data['all_scores'];top=T[0]['name']
DPI=int(os.getenv('VS_DPI','600'))
ink='#172D40';muted='#466173';gold='#BA4E11';teal='#18747F';blue='#496D9F';colors=['#B4C0D8','#6B8EBA','#3C7A89','#35848A','#D96B27']
funnelname='01_CNS多层虚拟筛选漏斗与双路线共识图'
basename='CNS_00_虚拟筛选多层漏斗_3D药效团与命中构象发表级总图'
phname='3D_01_三维电子药效团特征球与命中分子叠合图'
whname='3D_02_Top1命中分子整体复合物结构图'
coname='3D_03_Top1命中分子整体与局部互作放大图'
cavname='3D_04_Top1命中分子局部三维口袋表面图'
def blank(fig,rect):
 ax=fig.add_axes(rect);ax.set(xlim=(0,1),ylim=(0,1));ax.set_axis_off();return ax
def tx(ax,x,y,txt,fs=8,c=ink,b=False,ha='left',**kw):
 return ax.text(x,y,txt,fontsize=fs,color=c,weight='bold' if b else 'normal',va='center',ha=ha,**kw)
def title(ax,panel,s,fs=10):
 if panel:tx(ax,0,.96,panel,fs+3,ink,True)
 tx(ax,.058 if panel else 0,.96,s,fs,ink,True)
def save(fig,name,axes=None,pdf=False):
 fig.canvas.draw()
 if axes:
  ids=list('abcde')[:len(axes)]
  require_matplotlib_panel_alignment(fig,axes=axes,panel_ids=ids,row_groups=[ids[3:]] if len(ids)==5 else [ids],column_groups=[ids[1:3]] if len(ids)==5 else None,json_out=P(axes[0].get_label()+'_alignment.json'))
 if pdf:
  fig.savefig(out/(name+'.pdf'),dpi=DPI,facecolor='white')
  fig.savefig(out/(name+'.svg'),dpi=DPI,facecolor='white')
 fig.savefig(out/(name+'.png'),dpi=DPI,facecolor='white')
 plt.close(fig)
def rounded(ax,verts,col,r=.018,alpha=1):
 path=[];codes=[]
 for i,v in enumerate(verts):
  b=np.array(v);a=np.array(verts[i-1]);c=np.array(verts[(i+1)%len(verts)])
  path.extend([b+(a-b)*r/np.linalg.norm(a-b),b,b+(c-b)*r/np.linalg.norm(c-b)])
  codes.extend([mp.Path.LINETO if i else mp.Path.MOVETO,mp.Path.CURVE3,mp.Path.CURVE3])
 path.append(path[0]);codes.append(mp.Path.CLOSEPOLY)
 ax.add_patch(pat.PathPatch(mp.Path(path,codes),fc=col,ec='none',alpha=alpha))
def funnel(ax,compact=False):
 title(ax,'a','Five-stage selection',10 if compact else 11)
 cx=.265;w=[.258,.232,.206,.18,.155,.13]
 heads=['LigPrep','Glide HTVS','Glide SP','MM-GBSA','Consensus']
 f=7.7 if compact else 8.7
 rules=['Fragment window','High throughput','Standard precision','Prime rescoring','Full Phase match']
 for i,s in enumerate(S):
  n=s['retained'];y=.816-i*.169;h=.064;col=colors[i]
  if i<4:
   r=w[i+1]
   rounded(ax,[(cx-r,y-h-.053),(cx+r,y-h-.053),(cx+r,y-h+.01),(cx-r,y-h+.01)],col,.005,.20)
  rounded(ax,[(cx-w[i],y+h),(cx+w[i],y+h),(cx+w[i+1],y-h),(cx-w[i+1],y-h)],col)
  fg=ink if i==0 else 'white'
  tx(ax,cx,y+.026,heads[i],f,fg,True,'center')
  tx(ax,cx,y-.027,f"N = {n}",f*1.48,fg,True,'center')
  ax.plot([cx+w[i]+.003,.54],[y,y],color='#91A7B8',lw=.7,ls=(0,(2,2)));ax.scatter(.54,y,s=10,color=col)
  tx(ax,.562,y+.038,rules[i],f,ink,True)
  if i==0:
   spec=f"{s['entered']} inputs  /  {data['screen_window'][0]:g}–{data['screen_window'][1]:g} Da";met=f"Median  {s['median']:.1f} Da"
  elif i<4:
   spec=f"{s['scored']} scored  /  best half";met=f"{s['median']:.2f} median  ·  {s['minimum']:.2f} best"
  else:spec=f"{s['scored']} eligible  /  top {n}";met=f"Phase median  {s['median']:.2f}"
  tx(ax,.562,y-.004,spec,f-.45,muted);tx(ax,.562,y-.044,met.replace('-','−'),f-.7,muted)
  tx(ax,cx,y-.086,f"{n/s['entered']*100:.1f}% kept",f-1,ink,True,'center',bbox=dict(boxstyle='round,pad=.13',fc='white',ec='#CDD8DE',lw=.5))
 tx(ax,.01,.009,'Stage widths are schematic. Prime scores in kcal/mol.',f-1,muted)
def distribution(ax):
 groups=[[r['HTVS'] for r in R if r['HTVS']!=None],[r['SP'] for r in R if r['SP']!=None],[r['SP'] for r in T]]
 for j,vals in enumerate(groups):
  y=3-j;c=[blue,teal,gold][j]
  ax.scatter(vals,y+(.06+.28*((np.arange(len(vals))*.61803399)%1)),s=13,c=c,edgecolors='white',lw=.3,alpha=.9,zorder=3)
  ax.boxplot(vals,positions=[y-.12],widths=.27,vert=False,patch_artist=True,manage_ticks=False,showfliers=False,boxprops=dict(facecolor=c+'30',edgecolor=c),medianprops=dict(color=ink,lw=1.25),capprops=dict(color=c),whiskerprops=dict(color=c))
 ax.set_yticks([3,2,1],[f'{s}  ({len(g)})' for s,g in zip(['HTVS','SP','Final SP'],groups)])
 ax.set_ylim(.52,3.52);ax.set_xlabel('Glide docking score    /    lower is better',fontsize=8)
 ax.grid(axis='x',color='#E4E9EE',lw=.55);ax.set_axisbelow(True)
def scatter(fig,box,compact=False):
 x0,y0,w,h=box
 ax=fig.add_axes([x0+.145*w,y0+.22*h,.79*w,.695*h])
 rows=[r for r in R if r['SP']!=None and r['Shape']!=None]
 groups=[[r[k] for r in rows] for k in ['SP','Shape']]
 mx,my=map(np.median,groups);rx,ry=map(np.ptp,groups)
 left=min(groups[0])-.09*rx;right=max(groups[0])+.08*rx
 bottom=min(groups[1])-.1*ry;upper=max(groups[1])+.34*ry
 ax.fill_between([left,mx],my,upper,color='#FFF2DF')
 ax.axvline(mx,color='#9AABB4',ls='--',lw=.65);ax.axhline(my,color='#9AABB4',ls='--',lw=.65)
 ax.set(xlim=(left,right),ylim=(bottom,upper))
 ax.set_xlabel('Glide SP score',fontsize=7.6,labelpad=2);ax.set_ylabel('Shape similarity',fontsize=7.6,labelpad=2)
 ax.set_yticks([v for v in MaxNLocator(5,steps=[1,2,5,10]).tick_values(bottom,upper) if bottom<v<=min(1,upper)]);ax.xaxis.set_major_locator(MaxNLocator(5))
 m=[r for r in rows if r['MMGBSA']!=None];gray=[r for r in rows if r['MMGBSA']==None]
 ax.scatter([r['SP'] for r in gray],[r['Shape'] for r in gray],s=18,c='#B6C3CC',edgecolors='white',lw=.4)
 sc=ax.scatter([r['SP'] for r in m],[r['Shape'] for r in m],s=37,c=[r['MMGBSA'] for r in m],cmap=mc.LinearSegmentedColormap.from_list('sea',['#123E61','#29838C','#A2D5C5']),edgecolors='white',lw=.65,zorder=3)
 for i,r in enumerate(sorted(T,key=lambda a:a['SP'])):
  x,y=r['SP'],r['Shape']
  ax.scatter([x],[y],s=69,ec=gold,lw=1.1,fc='none',zorder=4)
  ax.annotate(str(r['rank'])+'  '+r['name'],(x,y),xytext=([.014,.60,.69][i],[.91,.92,.66][i]),textcoords='axes fraction',va='center',ha='left',color=gold,weight='bold',fontsize=6.7 if compact else 7.5,arrowprops=dict(arrowstyle='-',lw=.65,color=gold,shrinkB=4),bbox=dict(boxstyle='round,pad=.1',fc='white',alpha=.92,lw=0),zorder=5)
 cb=fig.colorbar(sc,cax=fig.add_axes([x0+w*.975,y0+h*.22,w*.024,h*.695]))
 cb.locator=MaxNLocator(4);cb.update_ticks();cb.outline.set_visible(False);cb.ax.tick_params(labelsize=6.7,length=1)
 cb.set_label('MM-GBSA (kcal/mol)',fontsize=7.4,labelpad=3)
 return ax
def quant():
 fig=plt.figure(figsize=(10.3,5.5))
 a=blank(fig,[.02,.03,.478,.95]);a.set_label('funnel')
 b=blank(fig,[.53,.03,.44,.95]);funnel(a)
 title(b,'b','Docking score distributions',11)
 distribution(fig.add_axes([.607,.656,.345,.225]))
 tx(b,0,.496,'Cross-route agreement',10,ink,True)
 scatter(fig,[.533,.055,.38,.427])
 tx(b,0,.013,'Dashed medians  ·  grey, no Prime score  ·  rings, consensus top 3',7.45,muted)
 save(fig,funnelname,[a,b],True)
quant()


M=json.loads(P('projection.json').read_text())
reference='JZ4' if data['reference'].lower().startswith('jz4') else data['reference']
def place(ax,name,x,y,w,h):
 img=Image.open(name+'.png').convert('RGB')
 bbox=ax.get_window_extent()
 k=min(w*bbox.width/img.width,h*bbox.height/img.height)
 iw,ih=k*img.width/bbox.width,k*img.height/bbox.height
 x+=(w-iw)/2;y+=(h-ih)/2
 ax.imshow(img,extent=(x,x+iw,y,y+ih),aspect='auto',interpolation='antialiased',zorder=0)
 return lambda pt:(x+pt[0]*iw,y+pt[1]*ih)
def lead(ax,pos,end,s,color,fs,ha='center',box=True):
 ax.annotate(s,xy=pos,xytext=end,fontsize=fs,color=color,weight='bold',va='center',ha=ha,arrowprops=dict(arrowstyle='-',lw=.73,color=color,shrinkB=1.9),bbox=dict(boxstyle='round,pad=.18',fc='white',alpha=.94,ec='none') if box else None,zorder=5)
def pharm(ax,compact=False):
 title(ax,'c' if compact else '',('e-Pharmacophore   /   '+top),9.5 if compact else 12)
 pt=place(ax,'pharmacophore',-.015,.098,1.03,.82)
 f=7.1 if compact else 10
 labs={'A':('Acceptor','#B13553',.915 if compact else .78,.77),'D':('Donor','#197493',.15,.805),'R':('Aromatic','#AC5A08',.915 if compact else .81,.291),'H':('Hydrophobe','#297334',.096 if compact else .197,.283)}
 for site in data['features']:
  code=site['Feature_label'];family,col,x,y=labs[site['type']];val=site['Score'].replace('-','−')
  lead(ax,pt(M['sites'][code]),(x,y),f'{code}   {family}\n{val}',col,f)
 tx(ax,.5,.056,f'Blue, Phase pose   ·   grey, {reference} crystal   ·   feature scores in kcal/mol',6.9 if compact else 8.7,muted,False,'center')
def frame(ax,pr,half):
 x,y=pr(M['hit']);a,b=pr([M['hit'][0]-half,M['hit'][1]-half]);c,d=pr([M['hit'][0]+half,M['hit'][1]+half])
 ax.add_patch(pat.Rectangle((a,b),c-a,d-b,lw=1.1,fc='none',ec=gold,zorder=3,path_effects=[pe.withStroke(linewidth=2.2,foreground='white')]))
 return c,b,d
def pair(ax,compact=False):
 title(ax,'d' if compact else '',data['target']+'   /   '+top+' in the binding pocket',9.5 if compact else 12)
 gl=place(ax,'whole',0,.073,.466,.82);zo=place(ax,'contacts',.5,.073,.5,.82)
 c,b,d=frame(ax,gl,.124)
 for y,t in [(b,0),(d,1)]:
  x,v=zo([0,t]);ax.plot([c,x],[y,v],lw=.72,color=gold,ls=(0,(3,2)),path_effects=[pe.withStroke(linewidth=1.75,foreground='white')])
 f=7 if compact else 9.3
 for i,hb in enumerate(data['hbonds']):
  label=hb['res']+'   '+f"{hb['distance']:.2f} Å"
  xy=zo(M['hb'][i])
  lead(ax,xy,zo([.25 if M['hb'][i][0]<.55 else .76,.912 if i==0 else .805]),label,teal,f)
 residues=sorted(((r,p) for r,p in M['res'].items() if r not in [h['res'] for h in data['hbonds']]),key=lambda t:t[1][1])
 for name,(x,y) in residues:
  if name.startswith('Phe') and y>.72:pos=[.145,.719]
  elif y<.35:pos=[max(.138,min(.86,x)),max(.075,y-.145)]
  elif x<.25:pos=[.1,.565 if y>.58 else .275]
  elif x>.8 and y<.5:pos=[.859,.532]
  else:continue
  if name.startswith('Val'):continue
  lead(ax,zo([x,y]),zo(pos),name,ink,f-.3)
 tx(ax,.5,.033,'Orange, SP pose   ·   teal dashes, hydrogen bonds   ·   donor–acceptor distances',6.9 if compact else 8.7,muted,False,'center')
def single():
 fig=plt.figure(figsize=(5.35,4.25));ax=blank(fig,[.029,.012,.942,.978]);pharm(ax);save(fig,phname)
 fig=plt.figure(figsize=(5.45,5.35));ax=blank(fig,[.03,.02,.94,.96]);title(ax,'',data['target']+'   /   '+top+' complex',12)
 pr=place(ax,'whole',0,.041,1,.88);c,b,d=frame(ax,pr,.105)
 lead(ax,(c,b),(.76,.174),top,gold,10.3)
 tx(ax,.5,.034,'Glide SP pose   ·   receptor cartoon and molecular surface',8.8,muted,False,'center')
 save(fig,whname)
 fig=plt.figure(figsize=(8.55,4.38));ax=blank(fig,[.018,.02,.964,.96]);pair(ax)
 def image_extent(obj):
  (x,y),(u,v)=ax.transData.transform([[obj.get_extent()[0],obj.get_extent()[2]],[obj.get_extent()[1],obj.get_extent()[3]]])
  return [x/fig.bbox.width,y/fig.bbox.height,(u-x)/fig.bbox.width,(v-y)/fig.bbox.height]
 left,right=[blank(fig,image_extent(obj)) for obj in ax.images];left.set_label('complex')
 save(fig,coname,[left,right])
 fig=plt.figure(figsize=(5.25,4.74));ax=blank(fig,[.025,.011,.95,.978]);title(ax,'',top+'   /   6.5 Å pocket cutaway',11.6)
 place(ax,'cavity',0,.075,1,.82)
 for x,col,s in [(.06,'#E5BB83','Hydrophobic'),(.39,'#79ACCA','Polar or charged'),(.785,'#CCD4DD','Other')]:
  ax.scatter([x],[.038],s=73,c=col,marker='s');tx(ax,x+.036,.038,s,8.8,muted)
 save(fig,cavname)
def plate():
 fig=plt.figure(figsize=(9.3,8.65))
 a=blank(fig,[.022,.398,.464,.587]);a.set_label('plate');funnel(a,True)
 b=blank(fig,[.512,.705,.464,.28]);tx(b,0,.916,'b',13,ink,True);tx(b,.058,.916,'SP and shape agreement',10,ink,True);scatter(fig,[.518,.695,.398,.256],True)
 c=blank(fig,[.512,.398,.464,.285]);pharm(c,True)
 d=blank(fig,[.022,.016,.604,.353]);pair(d,True)
 e=blank(fig,[.65,.016,.326,.353]);title(e,'e','Ligand interactions',9.5)
 place(e,'lid',0,.083,1,.804);tx(e,.5,.033,'Schrödinger LID   /   Glide SP',7,muted,False,'center')
 assert abs(a.get_position().y1-b.get_position().y1)<1e-6 and abs(a.get_position().y0-c.get_position().y0)<1e-6
 fig.add_artist(plt.Line2D([.022,.976],[.385,.385],lw=.6,color='#CCD8E1',transform=fig.transFigure))
 save(fig,basename,[a,b,c,d,e],True)
single();plate()
