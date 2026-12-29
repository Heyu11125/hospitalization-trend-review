from pathlib import Path
from decimal import Decimal,ROUND_HALF_UP
import os,csv,re
os.environ.setdefault("MPLCONFIGDIR",str(Path(__file__).resolve().parent/'.mpl'))
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.ticker import MaxNLocator
import pandas as pd,numpy as np
from PIL import Image
mpl.rcParams.update({'font.family':'Arial','font.size':7.5,'axes.titlesize':8,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.55,'legend.frameon':False,'pdf.fonttype':42,'lines.linewidth':1,'lines.markersize':4,'axes.formatter.useoffset':False,'figure.constrained_layout.h_pad':.07,'figure.constrained_layout.w_pad':.06})
order='seen unseen later_seen later_unseen HHS2022 CH21all HHS_flu_2022'.split()
names=['DE 2024, development','DE 2024, held out','DE later, development','DE later, held out','US COVID-19','Swiss COVID-19','US influenza']
show=[2,4,5]
ink,muted,sea,plum,ash,white='#18232C','#566570','#007C77','#704698','#DBE0E3','#FFFFFF'
blue,orange,light,grey='#165686','#C15720','#72AAB6','#84878D'
corrections={'withdrawn':(sea,''),'missed':(plum,'///'),'new':(ash,'...')}
rules={'R':(grey,'s',':','Random allocation (R)'),'D':(light,'^','--','Decline-first with random order (D)'),'P':(blue,'o','-','Decline-first (P)'),'C':(orange,'D','-','Closest-first (C)'),'M':(plum,'+',':','Fitted score')}
q=[25,50,75]
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle,FancyArrowPatch
from matplotlib.ticker import FuncFormatter
mpl.rcParams.update({'font.size':7,'xtick.major.pad':2,'ytick.major.pad':2,'axes.labelpad':2,'xtick.major.size':2.4,'ytick.major.size':2.4,'text.color':ink,'axes.edgecolor':muted,'axes.labelcolor':ink,'hatch.linewidth':.45})
def fixed(x,d):
 v=Decimal(str(x)).quantize(Decimal(1).scaleb(-d),rounding=ROUND_HALF_UP)
 return format(v if v else abs(v),',f').replace('-','−')
def num(x,d=1):
 if pd.isna(x):return '–'
 v=fixed(x,d)
 return v.rstrip('0').rstrip('.') if d else v
def tick(x,pos):return num(x,8)
def sub(d,i):return d[d['sample']==order[i]]
class Chart:
    def __init__(self,get,h,w=173.8):
        self.top=5 if get.__self__.args.synthetic else 0
        h+=self.top
        self.w,self.h=w,h
        self.f=plt.figure(figsize=(w/25.4,h/25.4),dpi=160)
    def ax(self,x,y,w,h,**kw):
        a=self.f.add_axes([x/self.w,1-(self.top+y+h)/self.h,w/self.w,h/self.h],**kw)
        a.tick_params(which='minor',bottom=False,top=False,left=False,right=False)
        for axis in (a.xaxis,a.yaxis):axis.set_major_formatter(FuncFormatter(tick))
        a.set_axisbelow(True)
        return a
    def t(self,x,y,s,sz=6.55,c=ink,b=False,ha='left',va='center',**kw):
        return self.f.text(x/self.w,1-(self.top+y)/self.h,s,fontsize=max(7,sz),fontweight='bold' if b else 'normal',ha=ha,va=va,color=c,**kw)
    def title(self,x,y,letter,desc):
        self.t(x,y,letter,8,'#000000',True)
        self.t(x+4.9,y,desc,7,ink,True)
    def line(self,x0,y0,x1,y1,c=ink,lw=.6,ls='-'):
        self.f.add_artist(Line2D([x0/self.w,x1/self.w],[1-(self.top+y0)/self.h,1-(self.top+y1)/self.h],color=c,lw=lw,ls=ls,transform=self.f.transFigure))
    def sym(self,x,y,name,c,m='s',size=4.6,outline=False,sz=6.45):
        self.f.add_artist(Line2D([x/self.w],[1-(self.top+y)/self.h],ls='none',marker=m,markersize=size,markeredgewidth=.6,
             markeredgecolor=c,markerfacecolor=white if outline else c,transform=self.f.transFigure))
        self.t(x+2.15,y,name,sz)

class Inputs:
 def __init__(self,args):
  self.args=args;self.log=[];self.qa=[];self.source={}
 def get(self,p,n,cols,**where):
  path=self.args.panel if n=='panel' else Path(__file__).with_name('parameters.csv') if n=='parameters' else (self.args.new if n.startswith('plot_') else self.args.tables)/(n+'.csv')
  if n=='S24_maps':path=path.with_suffix('.csv.gz')
  raw=pd.read_csv(path,dtype=str)
  self.source[n]=raw
  d=raw.copy()
  for k in d:
   if k in ['region','reference','stratum','budget'] and not (k=='budget' and n.startswith('plot_')):continue
   try:d[k]=d[k].astype('int64') if d[k].str.fullmatch(r'-?\d+').fillna(False).all() else d[k].astype(float)
   except ValueError:pass
  if n=='S35_policy':d.budget=d.budget.str.replace(r'\.0$','',regex=True)
  for k in cols.split()+list(where):
   if k not in raw:raise ValueError((n,k))

  for k,v in where.items():d=d[d[k].isin(v if isinstance(v,list) else [v])]
  if d.empty:raise ValueError((n,where))
  for idx,r in d.iterrows():
   cond='record='+str(idx+1)+' '+','.join(f'{k}={r[k]}' for k in 'sample group budget rule k week_end'.split() if k in d)
   for k in dict.fromkeys(cols.split()+list(where)):
    s=raw.at[idx,k]
    value=num(s,6 if n=='plot_net_corrections' else 1) if pd.notna(s) and k not in ['year','region','stratum','reference'] and pd.api.types.is_numeric_dtype(d[k]) else s
    if (self.fig,n,k) in {('FigS3','sensitivity','gain'),('FigS3','policy_grid','near_flag'),('FigS7','week_endings','gain'),('FigS7','week_endings','near_flag')} and pd.notna(s):
     value=fixed(s,1)
    self.log.append([self.fig,p,value,path.name,cond,k,s])
  return d
 def literal(self,table,idx,col,places=1):
  return num(self.source[table].at[idx,col],places)
 def derived(self,p,text,n,cond,cols,raw):
  self.log.append([self.fig,p,text,n if n.endswith('.gz') else n+'.csv',cond,cols,raw])
 def save(self,f):
  if self.args.synthetic:f.suptitle('SYNTHETIC',y=1-2.5/(f.get_figheight()*25.4),va='center',fontsize=9,color='#953030',weight='bold')
  f.canvas.draw();f.canvas.draw()
  if abs(f.get_figwidth()*25.4-173.8)>1e-6:raise ValueError('width')
  f.set_layout_engine('none')
  skip=set()
  for a in f.axes:
   for axis in (a.xaxis,a.yaxis):
    active=set(axis._update_ticks())
    for tick in axis.get_major_ticks():
     if tick not in active:skip.update([tick.label1,tick.label2])
  boxes=[];labels=[]
  for axis_index,a in enumerate(f.axes):
   if not a.axison:continue
   for dim,axis in [('x',a.xaxis),('y',a.yaxis)]:
    for tick in axis._update_ticks():
     t=tick.label1
     if t.get_visible() and re.search('[0-9]',t.get_text()):
      self.log.append([self.fig,'axes '+str(axis_index+1),t.get_text(),'tick_positions.csv',self.fig+' axes '+str(axis_index+1),dim,tick.get_loc()])
  for t in f.findobj(Text):
   if any(not a.axison and t in a.get_xticklabels()+a.get_yticklabels() for a in f.axes) or t in skip or not t.get_visible() or not t.get_text().strip() or (t.axes and not t.axes.axison and t not in t.axes.texts and t not in [t.axes.title,t.axes._left_title]):continue
   b=Text.get_window_extent(t,f.canvas.get_renderer())
   if b.width==0 or b.height==0:continue
   if t.get_fontsize()<6:raise ValueError('font')
   if re.search(r'(?i)\b(reviews?|capacity|universal|proximity|apparent decline)\b',t.get_text()):raise ValueError(t.get_text())
   if not f.bbox.contains(*b.p0) or not f.bbox.contains(*b.p1):self.qa.append((self.fig,'outside',t.get_text()))
   for u,v in boxes:
    if b.overlaps(v):self.qa.append((self.fig,'overlap',t.get_text(),u))
   boxes.append((t.get_text(),b));labels.append(t)
  from linecheck import stroke_hits
  for label,pixels in stroke_hits(f,labels):
   self.qa.append((self.fig,'stroke through text',label,pixels))
  path=self.args.out/self.fig
  f.savefig(str(path)+'.pdf',metadata={'CreationDate':None})
  f.savefig(str(path)+'.png',dpi=600,pil_kwargs={'compress_level':2})
  with Image.open(str(path)+'.png') as im:
   im.thumbnail((1400,1900));im.convert('L').save(str(path)+'_gray.png')
  plt.close(f);print(self.fig,len(boxes),'texts',flush=True)
def ycats(a,n):
 a.set_yticks(range(n),names[:n]);a.set_ylim(n-.5,-.5);a.tick_params(axis='y',length=0)
 a.spines.left.set_visible(False);a.xaxis.set_major_locator(MaxNLocator(5));a.grid(axis='x',color=ash,lw=.4)
def forest(a,n=7):
 ycats(a,n);a.axvline(0,color=muted,lw=.6)
def dot(a,y,x,lo,hi,j):
 c=[ink,muted][j]
 if np.isfinite([lo,hi]).all():a.plot([lo,hi],[y,y],c=c,lw=.8,marker='|',ms=3.4,mew=.65)
 a.plot(x,y,'oD'[j],c=c,mfc='white' if j else c,ms=3.6)
def curve(a,x,y,k,dots=False):
 c,m,l,t=rules[k];size=dict(R=2.2,D=3,P=3.7,C=3.2,M=5)[k]
 a.plot(x,y,c=c,ls=':' if dots else l,lw=.55 if k=='R' else .78 if dots or k=='D' else 1.1,label=t)
 for big in [False,True]:
  z=(np.isin(x,q) & (not dots))==big
  if z.any():a.plot(np.asarray(x)[z],np.asarray(y)[z],ls='',marker=m,c=c,ms=size+(1.8 if big or dots else 0),mfc=white if k=='D' else c,mew=.6)
def rulekey(g,x,y,k,dots=False):
 c,m,l,t=rules[k];g.line(x,y,x+7,y,c,.8,':' if dots else l);g.sym(x+3.5,y,'',c,m,3 if k=='R' else 4,k=='D');g.t(x+9,y,t)
def bandkey(g,x,y,k,t):
 c,h=corrections[k]
 g.f.add_artist(Rectangle((x/g.w,1-(g.top+y+1.15)/g.h),4/g.w,2.3/g.h,transform=g.f.transFigure,fc=c,hatch=h,ec=muted if k=='new' else white,lw=.35))
 g.t(x+5,y,t)
def shared(axes,zero=False):
 lo=min(a.get_ylim()[0] for a in axes);hi=max(a.get_ylim()[1] for a in axes)
 if zero:lo=min(0,lo)
 for a in axes:a.set_ylim(lo,hi);a.yaxis.set_major_locator(MaxNLocator(4))
