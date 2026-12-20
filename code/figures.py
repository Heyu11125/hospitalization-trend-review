"""Draw vector figures from the tabular results. Plots require Arial or Liberation Sans."""
from pathlib import Path
import os,json
os.environ.setdefault('MPLBACKEND','Agg')
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Rectangle,Polygon,PathPatch,FancyArrowPatch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap,Normalize,TwoSlopeNorm,to_rgb
from matplotlib.path import Path as MplPath
import scienceplots
root=Path(__file__).resolve().parents[1]
out=root/'figures'
out.mkdir(exist_ok=True)
def tab(n):
    return pd.read_csv(root/'tables'/(n+'.csv'),dtype={'region':str})
def filter_tag(f,k):
    return f[f['sample']==k]
order=['seen','unseen','later_seen','later_unseen','HHS2022','CH21all']
labels=['Germany 2024, development','Germany 2024, held out','Germany 2025–26, development','Germany 2025–26, held out','United States 2022','Switzerland 2021']
short=['Germany 2024','Germany 2024','Germany 2025–26','Germany 2025–26','United States 2022','Switzerland 2021']
sub=['Development states','Held-out states','Development states','Held-out states','50 states','26 cantons']
ns=[360,120,1164,388,2600,1300]
key=['DE 2024, development','DE 2024, held out','DE 2025–26, development','DE 2025–26, held out','US 2022','Switzerland 2021']
ink='#18232C'; muted='#455665'; axis='#465462'; pale='#E7EDF0'; grid='#CED8DD'
blue='#165686'; sea='#007C77'; orange='#C15720'; gold='#D99627'; rust='#AA411A'
plum='#704698'; sky='#70B9CD'; ash='#8E9DA8'; cloud='#F3F6F7'; white='#FFFFFF'
plt.style.use(['science','nature','no-latex'])
face=next((s for s in ['Arial','Liberation Sans','DejaVu Sans'] if any(f.name==s for f in fm.fontManager.ttflist)),'DejaVu Sans')
mpl.rcParams.update({'font.family':'sans-serif','font.sans-serif':[face],'font.size':6.6,'axes.labelsize':6.7,
 'axes.linewidth':.5,'axes.edgecolor':axis,'axes.labelcolor':ink,'axes.labelpad':3,'axes.titlesize':7,'text.color':ink,
 'xtick.color':axis,'ytick.color':axis,'xtick.labelsize':6.15,'ytick.labelsize':6.15,
 'xtick.direction':'out','ytick.direction':'out','xtick.top':False,'ytick.right':False,
 'xtick.minor.visible':False,'ytick.minor.visible':False,'xtick.major.pad':2.2,'ytick.major.pad':2.2,
 'xtick.major.size':2.35,'ytick.major.size':2.35,'xtick.major.width':.45,'ytick.major.width':.45,
 'axes.spines.right':False,'axes.spines.top':False,'legend.frameon':False,'legend.fontsize':6.25,
 'lines.linewidth':.8,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'paired-releases',
 'savefig.bbox':None,'savefig.pad_inches':0,'text.usetex':False,'axes.unicode_minus':True,'figure.facecolor':'white'})
def shade(col,w):
    return tuple(np.array(to_rgb(col))*w+(1-w))
def data(n):
    return tab(n).set_index('sample').loc[order].reset_index()
def main_data():
    return tab('primary').query('L==4').set_index('sample').loc[order].reset_index()
def alloc():
    return tab('allocation').query('L==4 and budget=="observed"').set_index('sample').loc[order].reset_index()
def axes_fmt(ax,ygrid=True,xgrid=False,spines='lb'):
    for k,v in [('left','l'),('bottom','b'),('right','r'),('top','t')]:ax.spines[k].set_visible(v in spines)
    ax.set_axisbelow(True)
    if ygrid:ax.grid(axis='y',lw=.32,color=grid)
    if xgrid:ax.grid(axis='x',lw=.32,color=grid)
    return ax
def whisk(ax,x,y,low,high,color=ink,mark='o',size=3.4,vert=False,empty=False,lw=.75):
    err=np.array([[max(0,x-low)],[max(0,high-x)]]) if not vert else np.array([[max(0,y-low)],[max(0,high-y)]])
    return ax.errorbar(x,y,**({'yerr':err} if vert else {'xerr':err}),fmt=mark,ms=size,elinewidth=lw,
                      capsize=1.7,mew=.65,mec=color,mfc=white if empty else color,color=color,lw=lw,zorder=5)
def txt(ax,x,y,t,c=ink,sz=6.45,b=False,ha='center',va='center',**kw):
    return ax.text(x,y,t,fontsize=sz,color=c,fontweight='bold' if b else 'normal',ha=ha,va=va,**kw)
def ycats(ax,labels):
    ax.set_ylim(len(labels)-.47,-.53)
    ax.set_yticks(np.arange(len(labels)),labels)
    ax.tick_params(axis='y',length=0,pad=3.5)
def num(v,d=1):return f'{v:.{d}f}'.replace('-','−')
def single(ax,x,y,c,mark='o',size=3.7,edge=white,**kw):
    ax.plot(x,y,marker=mark,ls='none',ms=size,mec=edge,mew=.5,mfc=c,color=c,**kw)
class Chart:
    def __init__(self,h,w=183):
        self.w,self.h=w,h
        self.f=plt.figure(figsize=(w/25.4,h/25.4),dpi=160)
    def ax(self,x,y,w,h,**kw):
        a=self.f.add_axes([x/self.w,1-(y+h)/self.h,w/self.w,h/self.h],**kw)
        a.tick_params(which='minor',bottom=False,top=False,left=False,right=False)
        return a
    def t(self,x,y,s,sz=6.55,c=ink,b=False,ha='left',va='center',**kw):
        return self.f.text(x/self.w,1-y/self.h,s,fontsize=sz,fontweight='bold' if b else 'normal',ha=ha,va=va,color=c,**kw)
    def title(self,x,y,letter,desc):
        self.t(x,y,letter,8,'#000000',True)
        self.t(x+4.9,y,desc,7,ink,True)
    def line(self,x0,y0,x1,y1,c=ink,lw=.6,ls='-'):
        self.f.add_artist(Line2D([x0/self.w,x1/self.w],[1-y0/self.h,1-y1/self.h],color=c,lw=lw,ls=ls,transform=self.f.transFigure))
    def sym(self,x,y,name,c,m='s',size=4.6,outline=False,sz=6.45):
        self.f.add_artist(Line2D([x/self.w],[1-y/self.h],ls='none',marker=m,markersize=size,markeredgewidth=.6,
             markeredgecolor=c,markerfacecolor=white if outline else c,transform=self.f.transFigure))
        self.t(x+2.15,y,name,sz)
    def save(self,name):
        self.f.canvas.draw()
        for t in self.f.findobj(mpl.text.Text):
            if not t.get_visible() or not t.get_text().strip():continue
            bbox=t.get_window_extent()
            if bbox.x0<-1 or bbox.y0<-1 or bbox.x1>self.f.bbox.width+1 or bbox.y1>self.f.bbox.height+1:
                print(name,'edge',repr(t.get_text()),bbox.bounds)
        self.f.savefig(out/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'Matplotlib','Title':name})
        self.f.savefig(out/(name+'.svg'),metadata={'Date':None,'Title':name})
        self.f.savefig(out/(name+'.png'),dpi=600,facecolor='white')
        dest=os.environ.get('PLOT_PREVIEW','')
        if dest:self.f.savefig(Path(dest)/(name+'.png'),dpi=192,facecolor='white')
        plt.close(self.f)
        print(name,'written',flush=True)

def figure1():
    g=Chart(113)
    df=pd.read_csv(root/'data/panel.csv',dtype={'region':str})
    r=df[(df.region=='03')&(df.week_end=='2025-01-19')].iloc[0]
    daily=tab('daily')
    g.title(1,2.6,'a','Two fixed weeks in Lower Saxony')
    g.title(105.3,2.6,'b','A change on either side of the threshold')
    ax=g.ax(2,7.3,98.5,43.5)
    ax.axis('off')
    ax.set(xlim=(-14.3,42.5),ylim=(-.45,5.8))
    ax.hlines(3.26,-13.5,40,color=axis,lw=.5)
    for xx,lab,col,yp in [(-13.49,'Previous week',blue,4.4),(-6.49,'Current week',sea,5.32)]:
        for j in range(7):
            ax.add_patch(Rectangle((xx+j,3.38),.93,.52,fc=col,ec='none'))
        ax.plot([xx+3.4,xx+3.4,xx+6.55],[3.91,yp,yp],lw=.55,color=col)
        txt(ax,xx+7.1,yp,lab+('   6–12 Jan' if col==blue else '   13–19 Jan'),col,6.4,True,'left')
    for x,y,lab,col,ha in [(1,2.41,'20 Jan  ·  Day 0',ink,'right'),(4,1.57,'23 Jan  ·  Day 3',ink,'left'),
                            (33,4.5,'21 Feb',blue,'center'),(40,5.32,'28 Feb',sea,'center')]:
        ax.plot([x,x],[3.26,y+(.23 if y<3 else -.26)],color=col,lw=.55)
        single(ax,x,3.26,col,'s' if x>10 else 'o',4.1,zorder=4)
        txt(ax,x+(-.35 if x==1 else .35 if x==4 else 0),y,lab,col,6.5,True,ha)
    for x,y,col in [(1,0,ink),(4,0,ink),(33,0,blue),(40,0,sea)]:
        ax.plot([x,x],[3.22,2.8],lw=.48,c=col)
    ax.plot([33,33,40,40],[2.58,2.32,2.32,2.58],lw=.5,c=muted)
    txt(ax,36.5,1.87,'40 days each',muted,6.2,True)

    txt(ax,-13.3,.48,'Current / previous',muted,6.4,ha='left')
    for x,lab,val in [(12,'Day 0',(r.X0,r.Z0)),(23,'Day 3',(r.X3,r.Z3)),(36.5,'Reference',(r.XR,r.ZR))]:
        txt(ax,x,.89,lab,muted,6.1)
        txt(ax,x,.09,f'{val[0]} / {val[1]}',ink,6.7,True)
    ax=g.ax(116,10.1,64.4,32.6)
    axes_fmt(ax,False,False)
    xx=np.linspace(105,113,30)
    ax.set(xlim=(105,113),ylim=(94.2,102.6),xticks=[106,108,110,112],yticks=[95,97,99,101])
    ax.set_xlabel('Previous week count')
    ax.set_ylabel('Current week count')
    ax.fill_between(xx,.9*xx,94.2,color=shade(sea,.09),lw=0)
    ax.plot(xx,.9*xx,color=sea,lw=.7,ls=(0,(3,1.8)))
    txt(ax,111.3,95.45,'Decline',sea,6.6,True)
    txt(ax,106.65,101.74,'No decline',muted,6.55,True)
    ax.add_patch(FancyArrowPatch((r.Z0,r.X3),(r.Z3,r.X3),arrowstyle='-|>',mutation_scale=6,shrinkA=2,shrinkB=2,linewidth=.78,color=ink))
    single(ax,r.Z0,r.X3,white,'o',4.4,edge=plum,zorder=5)
    single(ax,r.Z3,r.X3,ink,'o',4.6,zorder=5)
    single(ax,r.ZR,r.XR,blue,'D',4.4,zorder=5)
    txt(ax,105.3,98.37,'Current only',plum,6.2,ha='left')
    txt(ax,108.25,96.23,'Both',ink,6.2,True,ha='left')
    txt(ax,111.68,101.5,'Reference',blue,6.2,True,ha='right')
    g.title(1,58,'c','Disagreement after the first complete release')
    g.sym(104,58,'Daily estimate',blue,'o',3.5)
    g.sym(139,58,'95% block interval',shade(blue,.22),'s',4.5)
    xx=np.arange(8)
    for i,k in enumerate(order):
        x=11.4+28.75*i
        g.t(x+12.3,64.7,short[i],6.5,ink,True,'center')
        g.t(x+12.3,68.35,sub[i],6.05,muted,False,'center')
        ax=g.ax(x,72.2,25,28.5)
        axes_fmt(ax,True,False,'lb' if i==0 else 'b')
        h=filter_tag(daily,k)
        assert h.k.tolist()==list(xx)
        ax.set(xlim=(-.26,7.26),ylim=(0,34),xticks=[0,1,3,5,7],yticks=[0,10,20,30])
        if i:
            ax.set_yticklabels([])
            ax.tick_params(axis='y',length=0)
        else:ax.set_ylabel('Disagreement (%)')
        ax.axvline(3,lw=.52,ls=(0,(2,2)),c=muted)
        ax.fill_between(xx,h.risk_lo,h.risk_hi,fc=shade(blue,.2),ec='none',zorder=1)
        ax.plot(xx,h.risk,c=blue,lw=.88,zorder=3,marker='o',ms=2.45,mfc=blue,mec=white,mew=.35)
        single(ax,3,h.risk.iloc[3],blue,'o',4.35,white,zorder=4)
    g.t(95,109.6,'Days since both weekly counts first became available',6.75,ink,False,'center')
    g.save('Fig1')

def figure2():
    sea='#12628C'  # Distinguish by hue, position and marker shape.
    orange='#B54C10'
    p=main_data()
    tran=tab('transitions')
    rev=tab('revisions').query("events=='all'").set_index('sample')
    g=Chart(161)
    g.title(1,2.7,'a','Changes in corrected classifications')
    g.sym(81,2.7,'False decline withdrawn',sea,'o',4)
    g.sym(128,2.7,'Missed decline recovered',orange,'^',4)
    show=[2,4,5]
    def trans(v):return np.arcsinh(np.asarray(v)/.038)
    ticks=[-1,-.2,-.05,0,.05,.2,1]
    g.t(2.1,33,'Signed distance from the threshold',6.6,ha='center',rotation=90)
    for i,j in enumerate(show):
        s=filter_tag(tran,order[j])
        s=s[s.gain==1].copy()
        d=s.dropna(subset=['relative0','relative3'])
        xpos=15.8+56.1*i
        ax=g.ax(xpos,15.2,51,36.7)
        axes_fmt(ax,False,False,'l' if i==0 else '')
        g.t(xpos+25.5,9.6,[short[2]+', development',short[4],short[5]][i],6.85,ink,True,'center')
        for val in trans(ticks):
            ax.axhline(val,c=axis if val==0 else grid,lw=.6 if val==0 else .3,ls=(0,(3,2)) if val==0 else '-',zorder=0)
        ax.set(xlim=(-.09,1.09),ylim=(-4.24,4.24),xticks=[0,1],xticklabels=['Day 0','Day 3'])
        ax.set_yticks(trans(ticks),[num(k,2).rstrip('0').rstrip('.') if k!=0 else '0' for k in ticks] if i==0 else ['']*len(ticks))
        ax.tick_params(axis='both',length=0)
        for k,col,marker in [('correct_fp',sea,'o'),('correct_fn',orange,'^')]:
            q=d[d.transition==k]
            if not len(q):continue
            vals=trans(q[['relative0','relative3']].to_numpy())
            ax.plot([0,1],vals.T,color=col,lw=.32,alpha=.18 if len(q)>40 else .72,zorder=1)
            ym=trans(q[['relative0','relative3']].median().to_numpy())
            ax.plot([0,1],ym,lw=.98,c=col,zorder=4)
            single(ax,[0,1],ym,col,marker,4.35,zorder=6)
        g.t(xpos+25.5,59.6,(f'{len(d):,} corrections' if len(d)==len(s) else f'{len(d):,} of {len(s):,} corrections shown'),6.1,muted,False,'center')
    g.title(1,67,'b','Revision to the current week')
    g.title(109,67,'c','Reduction in disagreement')
    g.t(50.3,73.4,'Share of region-weeks',6.3,ink,False,'center')
    for x,name,col in [(76,'Lower',orange),(89,'Same',muted),(102,'Higher',sea)]:
        g.t(x,73.4,name,6.25,col,True,'center')
    ax=g.ax(31.5,78.2,38.1,29.5)
    axes_fmt(ax,False,False,'b')
    ycats(ax,key)
    ax.set_xlim(0,100)
    ax.set_xticks([0,25,50,75,100])
    ax.set_xlabel('Region-weeks (%)')
    for i,k in enumerate(order):
        z=rev.loc[k]
        x=0
        for c,col,xc in [('lower_x',orange,76),('same_x',grid,89),('higher_x',sea,102)]:
            v=z[c]/z.n*100
            ax.barh(i,v,left=x,color=col,height=.68,linewidth=0)
            g.t(xc,78.2+(i+.53)*29.5/6,f'{int(z[c]):,}',6.4,ink if col==grid else col,False,'center')
            x+=v
    ax=g.ax(113.5,78.2,64.5,29.5)
    axes_fmt(ax,False,True,'b')
    ycats(ax,['']*6)
    ax.set_xlim(0,25)
    ax.set_xticks([0,5,10,15,20,25])
    ax.set_xlabel('Day 0 minus day 3 (percentage points)')
    ax.axvline(0,color=axis,lw=.6)
    for i,r in p.iterrows():
        whisk(ax,r.gain,i,r.gain_lo,r.gain_hi,blue,size=3.5)
        txt(ax,r.gain_hi+.7,i,num(r.gain,2),ink,6.25,ha='left')
    # Matched weekly streams. Heights are counts. Mirrored bars distinguish the two directions.
    g.title(1,121,'d','US corrections in the same 50 states and 52 weeks')
    g.sym(93,121,'False declines withdrawn',sea,'s',4)
    g.sym(138,121,'Missed declines recovered',orange,'s',4)
    weekly=tab('S30_weekly')
    for j,(nm,cap) in enumerate([('covid','COVID-19'),('influenza','Influenza')]):
        h=weekly[weekly.stream==nm]
        base=16.2+86.2*j
        ax=g.ax(base,130.3,76.8,20.5)
        axes_fmt(ax,True,False,'l')
        assert len(h)==52
        x=np.arange(52)
        ax.bar(x,h.withdrawn,width=.83,lw=0,color=sea)
        ax.bar(x,-h.fixed_misses,width=.83,lw=0,color=orange)
        ax.axhline(0,lw=.5,c=ink)
        ax.set(xlim=(-.7,51.7),ylim=(-12.1,12.1))
        ax.set_yticks([-10,0,10],['10','0','10'])
        ax.set_xticks([0,13,26,39,51],['2 Jan','3 Apr','3 Jul','2 Oct','25 Dec'])
        ax.tick_params(axis='x',labelsize=5.85)
        if j==0:ax.set_ylabel('Count')
        g.t(base+38.4,126.9,cap,6.85,ink,True,'center')
    g.t(96,159,'Target week ending in 2022',6.4,ink,False,'center')
    g.save('Fig2')

def figureS10():
    # Aligned dates row by row. No smoothing between states or weeks.
    tr=tab('transitions')
    f=tr[tr['sample'].isin(['seen','later_seen']) & tr.iso_week.between(16,45)].copy()
    f['year']=f.week_end.str[:4].astype(int)
    f['outcome']=f.transition.map({'stable_correct':0,'correct_fp':1,'correct_fn':1,'stable_fp':2,'stable_fn':2,'new_fp':3,'new_fn':3})
    names='SH HH NI HB NW HE RP BW BY SL BE BB MV SN ST TH'.split()
    cols=[pale,sea,blue,orange]
    g=Chart(101.5)
    g.title(1,2.5,'a','Matched calendar weeks in 12 German states')
    for x,c,lab in zip([68,99,123,153],cols,['Correct twice','Corrected','Wrong twice','New error']):
        g.sym(x,2.6,lab,c)
    for j,year in enumerate([2024,2025,2026]):
        x=8.7+58.6*j
        h=f[f.year==year]
        a=h.pivot(index='region',columns='iso_week',values='outcome')
        assert a.shape==(12,30) and a.notna().all().all()
        ax=g.ax(x,12.4,55.1,22.1)
        axes_fmt(ax,False,False,'')
        for (i,w),c in np.ndenumerate(a.to_numpy()):
            ax.add_patch(Rectangle((w+15.53,i-.47),.94,.94,ec='none',fc=cols[int(c)]))
        ax.set(xlim=(15.5,45.5),ylim=(11.5,-.5))
        ax.set_xticks([16,20,25,30,35,40,45])
        ax.set_yticks(range(12),[names[int(s)-1] for s in a.index] if j==0 else ['']*12)
        ax.tick_params(length=0,pad=1.6,labelsize=5.35,axis='y')
        ax.tick_params(axis='x',length=1.6,width=.35)
        g.t(x+27.55,8.9,f'{year}   ·   {sum(h.gain==1)} corrected, {sum(h.gain==-1)} new',6.7,ink,True,'center')
    g.t(94.5,42.4,'ISO week of the year',6.6,ink,False,'center')
    g.title(1,50,'b','Errors in development states')
    g.title(58.5,50,'c','Previous week count')
    g.title(115.7,50,'d','Change between full periods')
    g.sym(12,55.4,'Day 0',orange,'o',3.8)
    g.sym(32,55.4,'Day 3',blue,'s',3.7,True)
    sc=tab('season').query('n==360').sort_values('year')
    ax=g.ax(11,61,40,28.5)
    axes_fmt(ax)
    for i,(col,c,m) in enumerate([('day0',orange,'o'),('day3',blue,'s')]):
        ax.plot(range(3),sc[col],color=c,marker=m,lw=.9,ms=3.9,mew=.8,
                markerfacecolor=white if i else c,ls='--' if i else '-')
        for j,v in enumerate(sc[col]):
            txt(ax,j,v+10 if not i else v-10,str(v),c,6.2,True)
    ax.set(xlim=(-.37,2.37),ylim=(0,118),xticks=[0,1,2],xticklabels=sc.year.astype(str),yticks=[0,25,50,75,100])
    ax.set_ylabel('Errors per 360 comparisons')
    ax.set_xlabel('Weeks 16–45')
    ax=g.ax(69.2,61,40,28.5)
    axes_fmt(ax)
    g.t(89.1,55.4,'Development states, 2025–26',6.4,muted,False,'center')
    h=tab('size').query('sample=="later_seen"').iloc[:5]
    for i,(_,r) in enumerate(h.iterrows()):
        ax.vlines(i,0,r.gain,lw=.95,color=shade(blue,.36))
        whisk(ax,i,r.gain,r.gain_lo,r.gain_hi,blue,'o',3.9,True)
    ax.set(xlim=(-.45,4.45),ylim=(-.4,24),xticks=range(5),xticklabels=['0','1–9','10–29','30–49','≥50'],yticks=np.arange(0,25,6))
    ax.tick_params(axis='x',labelsize=5.85)
    ax.set_ylabel('Reduction (pp)')
    ax.set_xlabel('Previous count on day 0')
    # Arithmetic waterfall: linked bars show how the first estimate becomes the second.
    p=main_data().set_index('sample')
    terms=tab('period').query('sample=="seen"').set_index('term')
    start,end=p.at['seen','gain'],p.at['later_seen','gain']
    shifts=terms.loc[['opportunity','fraction','new_errors'],'pp'].values
    assert abs(start-end-shifts.sum())<1e-8
    g.t(152.3,55.4,'Development states, all test weeks',6.4,muted,False,'center')
    ax=g.ax(126.3,61,54.7,28.5)
    axes_fmt(ax)
    ax.set(xlim=(-.55,4.55),ylim=(0,20),yticks=[0,5,10,15,20])
    ax.set_ylabel('Reduction (pp)')
    ax.set_xticks(range(5),['2024','Initial false\ndeclines','Fraction\ncorrected','New\nerrors','2025–26'])
    ax.tick_params(axis='x',labelsize=5.9)
    now=start
    for i,step in enumerate([start,*list(-shifts),end]):
        base=0 if i in (0,4) else now
        top=base+step
        col=blue if i in (0,4) else (orange if step<0 else sea)
        ax.bar(i,step,bottom=base,width=.65,fc=col,ec=col,lw=.4,zorder=2)
        if i<4:ax.plot([i+.325,i+.675],[top]*2,color=muted,lw=.55,ls=(0,(2,1.4)))
        s=('+' if 0<i<4 and step>0 else '')+num(step,2)
        if i==1:txt(ax,i,base+.85,s,col,6.1,True)
        else:txt(ax,i,max(base,top)+1.4,s,col,6.1,True)
        now=top
    g.save('FigS10')

def ribbon(ax,l,u,r,v,h,color):
    dx=(r-l)*.48
    codes=[MplPath.MOVETO,MplPath.CURVE4,MplPath.CURVE4,MplPath.CURVE4,MplPath.LINETO,
           MplPath.CURVE4,MplPath.CURVE4,MplPath.CURVE4,MplPath.CLOSEPOLY]
    pts=[(l,u),(l+dx,u),(r-dx,v),(r,v),(r,v+h),(r-dx,v+h),(l+dx,u+h),(l,u+h),(l,u)]
    ax.add_patch(PathPatch(MplPath(pts,codes),facecolor=color,edgecolor='none'))
def figure4():
    g=Chart(118)
    g.title(1,2.8,'a','Outcomes of 288 initial US COVID-19 errors')
    g.title(96,2.8,'b','US COVID-19 errors by review rule')
    us=main_data().query('sample=="HHS2022"').iloc[0]
    a=alloc()
    u=a.query('sample=="HHS2022"').iloc[0]
    ax=g.ax(1,12,89,39)
    ax.set(xlim=(0,100),ylim=(331,-5))
    ax.axis('off')
    l,r=27,71
    g.t(25.2,8.4,'Day 0',6.6,muted,True,'center')
    g.t(64,8.4,'Day 3',6.6,muted,True,'center')
    remfp,remfn=us.fp0-us.correct_fp,us.fn0-us.correct_fn
    assert (us.fp0,us.fn0,remfp,remfn)==(101,187,7,14)
    for start,end,n,col in [(0,0,us.correct_fp,shade(sea,.54)),(94,113,remfp,shade(blue,.70)),
                            (139,120,remfn,shade(blue,.70)),(153,153,us.correct_fn,shade(orange,.54))]:
        ribbon(ax,l,start,r,end,n,col)
    for side,y,n,col,lab in [('L',0,101,sea,'False declines'),('L',139,187,orange,'Missed declines'),
                             ('R',0,94,sea,'Withdrawn'),('R',113,21,blue,'Still wrong'),('R',153,173,orange,'Recovered')]:
        leftside=side=='L'
        ax.add_patch(Rectangle((l-1.55 if leftside else r,y),1.55,n,fc=col,ec='none'))
        anchor=l-3.2 if leftside else r+3.2
        ha='right' if leftside else 'left'
        txt(ax,anchor,y+n*.5-14,lab,ink,6.3,ha=ha)
        txt(ax,anchor,y+n*.5+15,str(n),col,7,True,ha)
    g.t(46.5,54.5,'Ten new errors brought the day 3 total to 31.',6.3,muted,ha='center')
    g.sym(119.5,8.5,'False decline',sea)
    g.sym(150,8.5,'Missed decline',orange)
    ax=g.ax(118,13.5,61,35.7)
    names=['No review','Random','Declines first','Closest first','All reviewed']
    fp=[us.fp0,u.random_fp,u.flag_fp,u.near_fp,us.fp3]
    fn=[us.fn0,u.random_fn,u.flag_fn,u.near_fn,us.fn3]
    ycats(ax,names)
    axes_fmt(ax,False,True,'b')
    ax.set_xlim(0,329)
    ax.set_xticks([0,100,200,300])
    ax.set_xlabel('Errors in 2,600 state-weeks')
    for i,(x,y) in enumerate(zip(fp,fn)):
        ax.barh(i,x,color=sea,linewidth=0,height=.59)
        ax.barh(i,y,left=x,color=orange,linewidth=0,height=.59)
        for width,ctr in [(x,x/2),(y,x+y/2)]:
            if width>=39:txt(ax,ctr,i,num(width,1 if i==1 else 0),white,6)
        txt(ax,x+y+6,i,num(x+y,1 if i==1 else 0),ink,6.3,True,'left')
    for j,(x,letter,which,head,col) in enumerate([(34,'c','flag_all','Declines minus all',blue),(85.1,'d','flag_random','Declines minus random',sea),
                                                (136.2,'e','near_flag','Closest minus declines',plum)]):
        ax=g.ax(x,72.4,44,31.6)
        g.title(x-3.6,64,letter,head)
        g.t(x+19.5,68.3,'Different workloads' if j==0 else 'Same weekly quota',6.15,muted,False,'center')
        ycats(ax,['US COVID-19' if k=='US 2022' else k for k in key] if j==0 else ['']*6)
        axes_fmt(ax,False,False,'b')
        ax.set_xticks([-10,-5,0,5,10])
        ax.set_xlim(-10.5,10.5)
        ax.axvline(0,lw=.55,c=axis,ls='--')
        for i,z in a.iterrows():
            ax.axhline(i,lw=.3,c=pale,zorder=0)
            whisk(ax,z[which],i,z[which+'_lo'],z[which+'_hi'],col,['s','o','D'][j],3.25)
    g.t(107.3,113,'Difference in disagreement (percentage points)',6.8,ink,False,'center')
    g.save('Fig4')

rule_colors={'now':'#C8D3DD','day3':'#448AB7','day7':'#234C77','declines':'#5ABBAC','ratio0':'#F3C36B','ratio3':'#C86638','closest':'#8663AE'}
def figure5():
    frames=pd.read_csv(root/'tables/S24_maps.csv.gz')
    frame=frames[frames.menu=='plus_closest']
    g=Chart(141.5)
    # Legend order is also the deterministic tie order used in loss_maps.py.
    legend=[(3,'now','Day 0'),(22,'day3','Day 3'),(41,'day7','Day 7'),
            (60,'declines','Declines only'),(90,'ratio0','Rolling day 0'),
            (121,'ratio3','Rolling day 3'),(152,'closest','Closest first')]
    assert [k for _,k,_ in legend]==list(rule_colors)
    for x,rule,label in legend:
        g.sym(x,3.2,label,rule_colors[rule],'s',5.1)
    for j,(tag,which) in enumerate(zip(order[2:],['Germany 2025–26, development','Germany 2025–26, held out','US COVID-19, 2022','Switzerland, 2021'])):
        panel=filter_tag(frame,tag)
        assert len(panel)==81**2 and set(panel.best)<=set(rule_colors)
        col=j%2
        row=j//2
        x,y=16.4+86.1*col,15.5+51.7*row
        g.title(x-9.5,y-5.5,'abcd'[j],which)
        g.t(x+72.2,y-5.5,f'n = {int(panel.n.iloc[0]):,}',6.55,muted,False,'right')
        ax=g.ax(x,y,72,39.5)
        axes_fmt(ax,False,False,'lb')
        codes=list(rule_colors)
        # Use exact straight-edge clipping of the loss planes inside the cost rectangle.
        # Draw shapes on a log x axis by sampling the line segments before conversion.
        comp=tab('S24_components').query('menu=="plus_closest" and sample==@tag').set_index('rule')
        mat=comp.loc[codes,['FP','FN','total_days']].to_numpy()
        for i,rule in enumerate(codes):
            pts=[(.25,0),(4,0),(4,.04),(.25,.04)]
            for k in range(len(codes)):
                if k==i:continue
                a,b,c=mat[i]-mat[k]
                q=[]
                for v,u in zip(pts[-1:]+pts[:-1],pts):
                    p1=a+v[0]*b+v[1]*c
                    p2=a+u[0]*b+u[1]*c
                    if (p1>0)!=(p2>0):
                        d=p1/(p1-p2)
                        q.append((v[0]+d*(u[0]-v[0]),v[1]+d*(u[1]-v[1])))
                    if p2<=0:q.append(u)
                pts=q
                if not pts:break
            if len(pts)<3:continue
            path=[]
            for v,u in zip(pts,pts[1:]+pts[:1]):
                path.extend(np.linspace(v,u,96,endpoint=False))
            ax.add_patch(Polygon(path,closed=True,facecolor=rule_colors[rule],edgecolor=white,lw=.36,zorder=1))
        ax.set_xscale('log',base=2)
        ax.set(xlim=(.25,4),ylim=(0,.04))
        ax.set_xticks([.25,.5,1,2,4],['0.25','0.5','1','2','4'])
        ax.set_yticks([0,.01,.02,.03,.04],['0','0.01','0.02','0.03','0.04'])
        ax.minorticks_off()
        # Every second grid point in both coordinates carries an uncertainty marker.
        idx=np.arange(len(panel))
        v=panel[(idx%2==0)&((idx//81)%2==0)&(panel.includes_zero==1)]
        ax.scatter(v.miss_cost,v.day_cost,s=.96,c=ink,alpha=.65,marker='o',linewidths=0,zorder=2)
        single(ax,1,.02,white,'D',5.5,ink,zorder=4)
    g.t(1.8,60.8,'Delay cost per region-day (false-decline units)',6.75,ink,False,'center',rotation=90)
    g.t(95,114.6,'Cost of a missed decline relative to a false decline',6.8,ha='center')
    g.sym(15.6,122.2,'95% interval for the loss difference includes zero',ink,'o',1.7,False,6.25)
    g.sym(110.1,122.2,'Equal error costs and daily cost of 0.02',ink,'D',4.2,True,6.25)
    g.t(2,129,'Largest share of the 6,561 cost settings by panel',6.4,ink,True)
    for j,k in enumerate(order[2:]):
        s=filter_tag(frame,k).best.value_counts()
        desc={'ratio0':'Rolling day 0','declines':'Declines only','day3':'Day 3','day7':'Day 7','now':'Day 0','ratio3':'Rolling day 3','closest':'Closest first'}[s.index[0]]
        g.t(2+j*45.3,135.5,'abcd'[j]+'   '+desc+'   '+num(100*s.iloc[0]/6561,1)+'%',6.45,ink)
    g.save('Fig5')

def figureS3():
    curve=tab('capacity')
    a=alloc()
    g=Chart(113)
    for x,c,m,lab in [(17,sea,'o','Initial decline first'),(60,plum,'D','Closest to threshold first'),(112,muted,'s','Random selection')]:
        g.sym(x,3.2,lab,c,m,3.65,lab.startswith('Random'))
    g.line(150,3.2,156,3.2,muted,.7,'--')
    g.t(158,3.2,'All reviewed',6.45)
    g.t(2.1,57.5,'Disagreement with the 40-day reference (%)',6.9,ha='center',rotation=90)
    # Row 1 compares 2024 development, later development and US. Row 2 shows paired held-out geography and Switzerland.
    for index,j in enumerate([0,2,4,1,3,5]):
        col=index%3
        row=index//3
        h=filter_tag(curve,order[j])
        x,y=12.5+58*col,16.3+51.3*row
        g.title(x-4.9,y-6.8,'abcdef'[index],labels[j])
        g.t(x+44.8,y-2.4,f'n = {ns[j]:,}',6.1,muted,ha='right')
        ax=g.ax(x,y,49.5,33.7)
        axes_fmt(ax)
        ax.set(xlim=(-1.8,101.8),xticks=[0,25,50,75,100])
        yhi=[30,15,15,20,12,30][index]
        ystep=[5,3,3,4,3,5][index]
        ax.set(ylim=(0,yhi),yticks=np.arange(0,yhi+.5,ystep))
        floor=100*a.loc[j,'all']/ns[j]
        ax.axhline(floor,color=muted,lw=.65,ls=(0,(3.8,2)))
        for method,colr,m in [('random',muted,'s'),('flag',sea,'o'),('near',plum,'D')]:
            ax.plot(h.capacity,h[method],lw=.85 if method!='random' else .65,color=colr,marker=m,
                    ms=3.05 if m!='D' else 2.8,mew=.48,mec=colr if method=='random' else white,
                    mfc=white if method=='random' else colr,markevery=2,clip_on=False,zorder=3)
    g.t(95.5,110.6,'Target share of region-weeks reviewed (%)',6.9,ha='center')
    g.save('FigS3')

def matrix(ax,arr,rlabs,clabs,cmap,norm,sz=6.4,decimals=1,split=0):
    axes_fmt(ax,False,False,'')
    r,c=arr.shape
    ax.set(xlim=(-.5,c-.5),ylim=(r-.5,-.5))
    ax.set_xticks(np.arange(c),clabs)
    ax.set_yticks(np.arange(r),rlabs)
    ax.tick_params(length=0,pad=3)
    for (j,i),v in np.ndenumerate(arr):
        co=cmap(norm(v))
        # Compute label contrast in linear-light coordinates.
        light=sum(w*(q/12.92 if q<=.04045 else ((q+.055)/1.055)**2.4) for w,q in zip([.2126,.7152,.0722],co[:3]))
        fg=ink if light>.215 else white
        ax.add_patch(Rectangle((i-.492,j-.483),.984,.966,color=co,lw=0))
        txt(ax,i,j,num(v,decimals),fg,sz)
    if split:
        for i in range(split,c,split):ax.axvline(i-.5,color=white,lw=1)
def color_key(g,x,y,w,colors,center,labels):
    for i in range(60):
        g.line(x+w*i/60,y,x+w*(i+1.05)/60,y,colors(i/59),1)
    for t,lab in zip([x,x+w*center,x+w],labels):g.t(t,y+2.6,lab,5.6,muted,False,'center')
def figureS1():
    p=main_data()
    z=data('weekday')
    e=tab('week_endings')
    g=Chart(126,180)
    g.title(.8,2.8,'a','Contributions of the two weekly counts')
    g.title(97,2.8,'b','Timing of the two readings')
    g.sym(32.7,8.1,'Current week',sea,'o',3.8)
    g.sym(64,8.1,'Previous week',orange,'s',3.5,True)
    g.sym(112,8.1,'First to day 3',blue,'o',3.8)
    g.sym(142,8.1,'Tuesday to Friday',plum,'D',3.4,True)
    for j,(x,w) in enumerate([(31.7,61),(104,72)]):
        ax=g.ax(x,12.1,w,32.8)
        axes_fmt(ax,False,True,'b')
        ycats(ax,key if j==0 else ['']*6)
        if j==0:ax.set(xlim=(-7,25),xticks=range(-5,26,5))
        else:ax.set(xlim=(0,23),xticks=range(0,23,5))
        ax.axvline(0,lw=.55,c=axis)
        for i,r in (p if j==0 else z).iterrows():
            series=[('current',sea,'o'),('previous',orange,'s')] if j==0 else [('original',blue,'o'),('aligned',plum,'D')]
            for side,(metric,col,m) in enumerate(series):
                whisk(ax,r[metric],i+(2*side-1)*.16,r[metric+'_lo'],r[metric+'_hi'],col,m,3.1,False,side==1)
        ax.set_xlabel(['Contribution to reduction (pp)','Reduction on matched records (pp)'][j])
    g.title(.8,59,'c','Three-day reduction by week ending (pp)')
    g.title(104.4,59,'d','Closest minus declines by week ending (pp)')
    cmap=LinearSegmentedColormap.from_list('gain',['#F3F8F8','#80C6BD','#005D60'])
    cmdiv=LinearSegmentedColormap.from_list('difference',['#5A3486','#F5F5F5','#006E69'])
    for j,(x,width,met,col,lim) in enumerate([(31.7,67.4,'gain',cmap,[0,25]),(109,67.4,'near_flag',cmdiv,[-6,6])]):
        ax=g.ax(x,65,width,35.2)
        arr=np.array([filter_tag(e,tag)[met].values for tag in order])
        matrix(ax,arr,key if j==0 else ['']*6,'Mon Tue Wed Thu Fri Sat Sun'.split(),col,Normalize(*lim),6.05,1)
        ax.set_xlabel('Last day of the target week')
    color_key(g,46,114,37,cmap,.5,['0','12.5','25'])
    color_key(g,124,114,37,cmdiv,.5,['−6','0','6'])
    g.t(64.5,121.7,'Higher values indicate fewer disagreements on day 3',6.15,muted,ha='center')
    g.t(142.5,121.7,'Negative values favor the closest records',6.15,muted,ha='center')
    g.save('FigS1')

def figureS2():
    g=Chart(102,180)
    cm0=LinearSegmentedColormap.from_list('gain',['#F5F9FA','#9AD1CF','#006564','#0E4160'])
    cm1=LinearSegmentedColormap.from_list('gap',['#613885','#F4F4F6','#006C65'])
    f=tab('sensitivity').query('reference!="same"').copy()
    f['age']=f.reference.astype(int)
    p=tab('policy_grid')
    for i,(tbl,col,label,colors,limits) in enumerate([(f,'gain','Day 0 minus day 3 disagreement (pp)',cm0,[0,18]),
                          (p,'near_flag','Closest minus declines at the same number of reviews (pp)',cm1,[-4,4])]):
        y=3+i*50.4
        g.title(1,y,'ab'[i],label)
        color_key(g,140,y-.55,32,colors,.5,['0','9','18'] if not i else ['−4','0','4'])
        g.t(1,y+7.3,'Cohort',6.5,muted,True)
        g.t(37,y+7.3,'n',6.5,muted,False,'right',fontstyle='italic')
        ax=g.ax(39,y+10.4,139,30.3)
        arr=np.stack([filter_tag(tbl,s).sort_values(['age','threshold'])[col].values for s in order])
        matrix(ax,arr,['']*6,['5%','10%','15%']*3,colors,Normalize(*limits),6.1,2,3)
        ax.set_xlabel('')
        for j,k in enumerate(order):
            n=filter_tag(tbl,k).iloc[0].n
            g.t(1,y+10.4+(j+.5)*30.3/6,key[j],6.2,ink)
            g.t(37,y+10.4+(j+.5)*30.3/6,f'{n:,}',6.1,muted,ha='right')
        for j,d in enumerate([28,40,60]):
            g.t(39+139/3*(j+.5),y+7.35,f'{d}-day reference',6.5,ink,True,'center')
    g.t(108.5,100,'Decline threshold',6.55,ha='center')
    g.save('FigS2')

def figureS4():
    g=Chart(115.5,180)
    a=alloc()
    d=tab('directions')
    e=tab('exchange')
    cost=tab('cost')
    g.title(1,2.7,'a','Net corrections per 100 reviews')
    g.sym(36.3,9,'Initial decline',sea,'o',3.8)
    g.sym(67.3,9,'Other',orange,'^',3.8,True)
    ax=g.ax(31.5,14.1,55,33.2)
    axes_fmt(ax,False,True,'b')
    ycats(ax,key)
    ax.set(xlim=(-5,44),xticks=[0,10,20,30,40])
    ax.axvline(0,c=axis,lw=.5)
    ax.set_xlabel('Net corrections per 100 reviews')
    for i,tag in enumerate(order):
        for j,m in enumerate(['decline','other']):
            v=filter_tag(d,tag).query('initial==@m').iloc[0]
            whisk(ax,v.yield_per_100,i+(j*2-1)*.16,v.yield_per_100_lo,v.yield_per_100_hi,[sea,orange][j],['o','^'][j],3.65,False,j==1)
    g.title(96.5,2.7,'b','Reassignment of 713 US reviews')
    g.sym(108,9,'Kept',blue)
    g.sym(126,9,'Removed',sea)
    g.sym(150,9,'Added',orange)
    u=filter_tag(e,'HHS2022').set_index('kind')
    ax=g.ax(108,14,67.6,33.3)
    axes_fmt(ax,False,True,'b')
    ax.set(xlim=(0,730),ylim=(1.8,-.6),xticks=[0,200,400,600,713])
    ax.set_yticks([0,1.2],['Declines','Closest'])
    ax.tick_params(axis='y',length=0)
    ax.set_xlabel('State-weeks selected')
    for j,which in enumerate(['lost_reviews','gained_reviews']):
        total=0
        for group,c in [('common_reviews',blue),(which,[sea,orange][j])]:
            row=u.loc[group]
            ax.barh(j*1.2,row.slots,left=total,height=.63,fc=c,lw=0)
            txt(ax,total+row.slots/2,j*1.2,f'{row.slots:.0f}',white,6.55,True)
            txt(ax,total+row.slots/2,j*1.2+.486,f'{row.net:.0f} net corrections',ink,6.05)
            total+=row.slots
        assert total==713
    g.title(1,62,'c','US error costs')
    g.title(93.5,62,'d','Sensitivity to the ranking score')
    ax=g.ax(13.8,68.3,67.5,35.4)
    axes_fmt(ax)
    c=filter_tag(cost,'HHS2022')
    ax.set(xlim=(0,5.2),ylim=(-5,4.2),xticks=[0,1,2,3,4,5],yticks=[-4,-2,0,2,4])
    t=a.query('sample=="HHS2022"').iloc[0]
    ratio=(t.flag_fn-t.near_fn)/(t.near_fp-t.flag_fp)
    ax.axhline(0,lw=.65,c=ink)
    ax.axvline(ratio,c=axis,lw=.58,ls='--')
    ax.plot(c.fp_cost,c.near_flag,lw=1,c=plum,marker='D',ms=3.6,mec=white,mew=.4)
    txt(ax,ratio-.12,3.28,f'Equal loss at {ratio:.2f}',ink,6.3,ha='right')
    txt(ax,3.32,-3.64,'Closest favored',plum,6.2,ha='left')
    txt(ax,.18,1.7,'Declines favored',sea,6.2,ha='left')
    ax.set_xlabel('Cost of a false decline relative to a miss')
    ax.set_ylabel('Loss difference per 100')
    ax=g.ax(123,70,53,33.7)
    axes_fmt(ax,False,True,'b')
    ycats(ax,key)
    ax.set(xlim=(-4,5),xticks=[-4,-2,0,2,4])
    ax.axvline(0,color=axis,lw=.6)
    other=tab('other_rankings')
    for j,(lab,sc,col,m,x0) in enumerate([('Symmetric','relative_symmetric',plum,'D',98),('Previous','relative_previous',blue,'o',130),('Absolute','absolute',orange,'^',157)]):
        g.sym(x0,66.8,lab,col,m,3.25,False,6.1)
        for i,k in enumerate(order):
            v=filter_tag(other,k).query('method==@sc').iloc[0]
            single(ax,v.minus_flag,i+(j-1)*.195,col,m,3.85,edge=white,zorder=4)
    ax.set_xlabel('Closest minus declines (pp)')
    g.save('FigS4')

def figureS5():
    g=Chart(125,180)
    f=tab('models')
    hub=tab('S25_hub').query('subset=="all"')
    ratios=tab('S29_results').query('subset=="matched" and method=="rolling" and k==3')
    g.title(1,2.6,'a','Later German development states')
    g.title(94,2.6,'b','Later German held-out states')
    for x,c,t in [(20,sea,'False decline'),(58,orange,'Missed decline')]:g.sym(x,8.1,t,c,'s',4.2)
    g.t(108,8.1,'Labels give counts by error type',6.3,muted)
    for j,tag in enumerate(['later_seen','later_unseen']):
        h=filter_tag(f,tag)
        ax=g.ax(23.7+j*91.8,13.5,61.7,39.8)
        axes_fmt(ax,False,True,'b')
        ax.set(xlim=(-16,40),ylim=(5.07,-.63),xticks=[-10,0,10,20,30,40],xticklabels=['10','0','10','20','30','40'])
        ax.set_yticks(np.arange(5),['Unadjusted','Fixed ratio','Rolling ratio','baselinenowcast','Delphi-RF'])
        ax.tick_params(axis='y',length=0)
        ax.set_xlabel('Errors per 100 state-weeks')
        ax.axvline(0,lw=.6,c=ink)
        for i,method in enumerate(['raw','fixed','rolling','base','delphi']):
            for side,k in enumerate([0,3]):
                r=h[(h.day==k)&(h.method==method)].iloc[0]
                y=i+(side*2-1)*.18
                for v,col,sign in [(r.fp,sea,-1),(r.fn,orange,1)]:
                    w=sign*v*100/r.n
                    ax.barh(y,w,height=.29,fc=col if k==0 else shade(col,.48),ec=col,lw=.28)
                    txt(ax,w+sign*1.04,y,str(int(v)),ink,5.65,ha='right' if sign<0 else 'left')
        txt(ax,24.2,1.37,'Day 0  (upper)',ink,6.05,ha='left')
        txt(ax,24.2,1.85,'Day 3  (lower)',ink,6.05,ha='left')
        ax.barh(1.37,4.6,left=18.3,height=.29,fc=blue,ec=blue,lw=.28)
        ax.barh(1.85,4.6,left=18.3,height=.29,fc=shade(blue,.48),ec=blue,lw=.28)
    g.title(1,68.5,'c','Earlier German ensemble comparison')
    g.title(89,68.5,'d','Day 3 rolling ratio versus unadjusted counts')
    g.t(14.5,74,'1,680 state-weeks across 105 matched Sundays',6.25,muted)
    g.sym(105,74,'False decline',sea,'o',3.6)
    g.sym(132,74,'Missed decline',orange,'^',3.8)
    ax=g.ax(11.5,79,62.1,30)
    axes_fmt(ax)
    ax.set(xlim=(-.5,3.5),ylim=(0,51),yticks=[0,10,20,30,40,50])
    ax.set_xticks(range(4),['Day 0','Same day\nas ensemble','Day 3','Median\nensemble'])
    ax.set_ylabel('Disagreement (%)')
    for i,(_,r) in enumerate(hub.iterrows()):
        col=blue if i<3 else plum
        ax.bar(i,r.risk,color=shade(col,.22),width=.64,linewidth=0)
        whisk(ax,i,r.risk,r.risk_lo,r.risk_hi,col,'o',3.4,True)
        txt(ax,i,r.risk_hi+2.5,num(r.risk,1),col,6.2,True)
    ax=g.ax(112,79,64.8,30)
    ycats(ax,['DE dev.\n1,164','DE held out\n388','US\n1,050','Switzerland\n494'])
    axes_fmt(ax,False,True,'b')
    ax.set(xlim=(-6,6),xticks=[-6,-4,-2,0,2,4,6])
    ax.axvline(0,color=axis,lw=.6)
    for j,tag in enumerate(order[2:]):
        r=filter_tag(ratios,tag).iloc[0]
        for m,v,col,mk in [(0,r.fp_change,sea,'o'),(1,r.fn_change,orange,'^')]:
            y=j+(m*2-1)*.12
            v=100*v/r.n
            ax.plot([0,v],[y,y],c=col,lw=.9)
            single(ax,v,y,col,mk,4.3)
    ax.set_xlabel('Change in errors per 100 region-weeks')
    g.save('FigS5')

def figureS6():
    h=tab('S22_series').query('sample=="later_seen"').copy()
    h['date']=pd.to_datetime(h.week_end)
    split=tab('S26_split').query('minimum==12').set_index('metric')
    g=Chart(129,180)
    g.title(1,2.8,'a','Weekly classification changes in the 12 later German development states')
    g.sym(109,2.8,'Corrected',sea)
    g.sym(133,2.8,'New error',orange)
    g.sym(157,2.8,'Net',ink,'o',3.2)
    dates=pd.to_datetime(['2025-01-05','2025-04-06','2025-07-06','2025-10-05','2026-01-04','2026-04-05','2026-07-05','2026-10-04'])
    idx=[h.index.get_loc(h.index[h.date==d][0]) for d in dates]
    xx=np.arange(len(h))
    for i,(key0,yl) in enumerate([('gain','State-weeks'),('relative_change','Revision (%)'),('unchanged','Unchanged (%)'),('small','Low count (%)')]):
        ax=g.ax(15.6,8.6+i*30.4,161.4,20)
        axes_fmt(ax)
        ax.set(xlim=(-.7,96.7),xticks=idx)
        ax.set_ylabel(yl)
        if i<3:ax.tick_params(labelbottom=False)
        else:ax.set_xticklabels(['Jan 2025','Apr','Jul','Oct','Jan 2026','Apr','Jul','Oct'])
        ax.axvline(idx[4]-.5,c=grid,lw=.45)
        when=split.loc[key0,'first_after']
        cut=int(split.loc[key0,'n_pre'])
        ax.axvline(cut-.5,c=plum,lw=.62,ls=(0,(3,2)))
        if i==0:
            ax.set(ylim=(-1.2,4.5),yticks=[-1,0,2,4])
            ax.axhline(0,c=axis,lw=.45)
            ax.bar(xx,h.corrected,color=sea,width=.78,lw=0)
            ax.bar(xx,-h.new_errors,color=orange,width=.78,lw=0)
            ax.plot(xx,h.net,lw=0,marker='o',ms=2.25,mfc=ink,mec=white,mew=.28,zorder=5)
        else:
            title=['','Mean absolute revision of the current count','Neither weekly count changed on net','Previous count below ten at first reading'][i]
            g.title(1,2.8+i*30.4,'abcd'[i],title)
            col=[ink,blue,sea,blue][i]
            if i==1:
                ax.set_yscale('asinh',linear_width=8)
                ax.set(ylim=(-1,550))
                ax.set_yticks([0,10,50,200,500],['0','10','50','200','500'])
                ax.minorticks_off()
            else:ax.set(ylim=(-3,104),yticks=[0,50,100])
            ax.fill_between(xx,0,h[key0],ec='none',fc=shade(col,.15))
            ax.plot(xx,h[key0],lw=.75,c=col)
            for lo,hi,val in [(-.5,cut-.5,'early'),(cut-.5,96.5,'late')]:
                ax.hlines(split.at[key0,val],lo,hi,color=ink,ls=(0,(4.5,1.6)),lw=.63,zorder=3)
        ax.text(cut-.5,1.035,when,ha='center',va='bottom',color=plum,fontsize=5.8,transform=ax.get_xaxis_transform())
    g.t(96,126.7,'Target week ending on Sunday',6.65,ha='center')
    g.save('FigS6')

def figureS7():
    z=tab('S21_anchors')
    p=main_data()
    g=Chart(111,180)
    g.title(1,2.7,'a','Agreement across outcomes in the later German development states')
    g.sym(99,8.3,'Day 0',muted,'s',3.3,True)
    g.sym(118,8.3,'Day 3',blue,'o',3.6)
    g.sym(139,8.3,'Always no decline',orange,'^',3.5)
    h=filter_tag(z,'later_seen')
    r=p.iloc[2]
    records=[(100-r.day0_pct,100-r.day3_pct,100*(1-r.declines/r.n),r.n)]+[(x.agreement_0,x.agreement_3,100*x.always_negative_agree/x.n,x.n) for x in h.itertuples()]
    ax=g.ax(43,12.6,131.7,26.6)
    axes_fmt(ax,False,True,'b')
    ycats(ax,['Same weeks, age 40','Next week vs current','Week +2 vs week +1','Adult intensive care census'])
    ax.set(xlim=(35,101),xticks=[40,50,60,70,80,90,100])
    ax.set_xlabel('Agreement with each comparison outcome (%)')
    for i,(a,b,c,n) in enumerate(records):
        ax.plot([a,b],[i,i],lw=.83,color=blue)
        single(ax,a,i,white,'s',4.25,edge=muted,zorder=3)
        single(ax,b,i,blue,'o',4.7,zorder=3)
        single(ax,c,i,orange,'^',4.3,zorder=2)
        txt(ax,b+1.6 if i!=2 else b-1.05,i if i!=2 else i-.27,num(b),blue,6.1,True,ha='left' if i!=2 else 'right')
    for j,(met,title) in enumerate([('agreement_change','Change in agreement'),('ppv_change','Change in positive predictive value')]):
        x=32.3+j*78
        g.title(1 if not j else 96,54,'bc'[j],title)
        ax=g.ax(x,66.2,66,33.3)
        axes_fmt(ax,False,True,'b')
        ycats(ax,key if j==0 else ['']*6)
        ax.set(xlim=((-6,17) if j==0 else (-9,10)),xticks=[-5,0,5,10,15] if j==0 else [-8,-4,0,4,8])
        ax.set_xlabel('Day 3 minus day 0 (pp)')
        ax.axvline(0,color=ink,lw=.55,ls='--')
        for i,tag in enumerate(order):
            for side,(k,col,m) in enumerate([('next_week',blue,'o'),('disjoint_week',plum,'D'),('adult_ICU_census',sea,'s')]):
                g1=z[(z['sample']==tag)&(z.endpoint==k)]
                if g1.empty:continue
                d=g1.iloc[0]
                whisk(ax,d[met],i+.23*(side-1),d[met+'_lo'],d[met+'_hi'],col,m,2.9,False,side==1,lw=.6)
    for x,c,lab,m in [(32.8,blue,'Next week vs current','o'),(76.2,plum,'Week +2 vs week +1','D'),(118.4,sea,'Adult intensive care census','s')]:
        g.sym(x,60.9,lab,c,m,3.15,m=='D')
    g.save('FigS7')

def figureS8():
    g=Chart(102,180)
    logs=tab('S23_log_ratio')
    dist=tab('S23_distances')
    boundary=data('S23_boundary')
    g.title(1,2.8,'a','Absolute error in the log ratio of weekly counts')
    g.sym(103,2.8,'Mean with 95% interval',blue,'o',3.6)
    g.sym(150,2.8,'Median',plum,'D',3.5,True)
    g.t(2,28,'Absolute error',6.7,ha='center',rotation=90)
    g.title(1,53,'b','Distance of corrected false declines from the threshold at 40 days')
    g.sym(99,53,'At most 0.05',orange)
    g.sym(134,53,'More than 0.05',sea)
    for i,tag in enumerate(order):
        xx=11.5+i*28.1
        h=filter_tag(logs,tag)
        ax=g.ax(xx,15.7,24.8,25.8)
        axes_fmt(ax,True,False,'lb' if i==0 else 'b')
        g.t(xx+12.4,8.45,short[i],6.4,ink,True,'center')
        grp=['dev.','held out','dev.','held out','',''][i]
        g.t(xx+12.4,12.1,(grp+'   ' if grp else '')+'n = '+f'{h.n.iat[0]:,}',6.05,muted,False,'center')
        for y,co,m in [('mean',blue,'o'),('median',plum,'D')]:
            ax.plot(h.day,h[y],color=co,lw=.76,ls='-' if co==blue else '--',marker=m,mfc=white if m=='D' else co,mec=co,mew=.5,ms=2.8)
            if y=='mean':ax.fill_between(h.day,h.mean_lo,h.mean_hi,fc=shade(blue,.2),ec='none',zorder=0)
        ax.set(xlim=(-.3,7.3),xticks=[0,1,3,7],ylim=(-.014,.55),yticks=[0,.1,.2,.3,.4,.5])
        if i:ax.tick_params(labelleft=False,left=False)
        v=filter_tag(dist,tag).distance.to_numpy()
        bins=np.array([0,.05,.10,.15,.20,.25,.30,.35,.40])
        ct=np.bincount(np.searchsorted(bins[1:],np.round(v,10),side='left'),minlength=9)
        row=boundary.iloc[i]
        assert sum(ct)==row.ratio_known and ct[0]==row.near
        g.t(xx+12.4,60.1,f'{ct[0]} of {len(v)} within 0.05',6.2,muted,False,'center')
        ax=g.ax(xx,64,24.8,24.2)
        axes_fmt(ax,True,False,'lb' if i==0 else 'b')
        ax.bar(np.arange(9)+.5,100*ct/len(v),width=.9,color=[orange]+[sea]*8,lw=0)
        ax.set(xlim=(0,9),ylim=(0,55),yticks=[0,25,50])
        ax.set_xticks([0,4,8.3],['0','0.2','>0.4'])
        if i:ax.tick_params(labelleft=False,left=False)
    g.t(94,49,'Days since first availability',6.4,ha='center')
    g.t(2,76.2,'Share (%)',6.7,ha='center',rotation=90)
    g.t(94,97.4,'Reference ratio minus 0.90',6.7,ha='center')
    g.save('FigS8')


def figureS9():
    g=Chart(99,180)
    g.title(1,2.1,'a','Fate of each initial US error')
    g.sym(70,2.1,'False decline',sea,'s',3.7)
    g.sym(98,2.1,'Missed decline',orange,'o',4.1)
    g.sym(128,2.1,'Still wrong on day 3',muted,'o',4,True)
    u=tab('S30_paired').iloc[:2]
    for j,(name,r) in enumerate(zip(['COVID-19','Influenza'],u.itertuples())):
        p=3+j*90
        g.t(p,8,name,7,b=True)
        g.t(p+82,8,f'{int(r.total_false+r.total_misses)} initial errors',6.6,muted,ha='right')
        for row,(n,correct,c,m,txt) in enumerate([(int(r.total_false),int(r.corrected-r.fixed_miss),sea,'s','withdrawn'),(int(r.total_misses),int(r.fixed_miss),orange,'o','recovered')]):
            y=p
            ax=g.ax(p,12+19*row,54,16.5)
            ax.set(xlim=(-.65,24.65),ylim=(7.64,-.65))
            ax.axis('off')
            for start,end,fc in [(0,correct,c),(correct,n,white)]:
                a=np.arange(start,end)
                ax.scatter(a%25,a//25,s=10.2 if m=='s' else 12.6,marker=m,facecolor=fc,edgecolor=c,linewidths=.52)
            g.t(p+57,16+19*row,f'{correct} of {n}',7.0,c,True)
            g.t(p+57,20.2+19*row,f'{txt} ({100*correct/n:.1f}%)',6.15,muted)
    g.title(1,52,'b','Share of misses')
    g.title(99,52,'c','Paired difference')
    g.sym(45,52,'COVID-19',blue,'o',4.2)
    g.sym(70,52,'Influenza',plum,'D',3.8)
    u=tab('S30_paired')
    v=tab('S30_composition').query('L==4').set_index('metric')
    ax=g.ax(38,58,55,30)
    bx=g.ax(106,58,55,30)
    for a in [ax,bx]:
        axes_fmt(a,False,True,'b')
        a.set_ylim(2.5,-.5)
        a.tick_params(axis='y',length=0)
        a.axhspan(1.5,2.49,color=cloud,ec='none',zorder=-3)
    ax.set_xlim(20,80);ax.set_xticks([20,35,50,65,80])
    ax.set_yticks([0,1,2],['Initial errors','Corrections','Corrections with\nequal initial mix'])
    bx.set_xlim(-10,42);bx.set_xticks([-10,0,10,20,30,40])
    bx.set_yticks([])
    bx.axvline(0,lw=.65,color=muted,ls=(0,(2,2)))
    for i,col in enumerate(['misses_among_initial_errors','misses_among_corrections','balanced']):
        for j,(c,m,offset,k) in enumerate([(blue,'o',-.15,'balanced_covid'),(plum,'D',.15,'balanced_flu'),(ink,'s',0,'balanced_gap')]):
            p=col if i<2 else 'percent'
            r=u.iloc[j] if i<2 else v.loc[k]
            a=bx if j==2 else ax
            a.plot([r[p+'_lo'],r[p+'_hi']],[i+offset]*2,lw=.85,c=c)
            single(a,r[p],i+offset,c,mark=m,size=4.0)
            if j==2:g.t(176.8,63+10*i,num(r[p],2),6.5,ink,True,ha='right')
    g.t(65.5,96.4,'Missed declines (%)',6.6,ha='center')
    g.t(137.5,96.4,'COVID-19 minus influenza (percentage points)',6.6,ha='center')
    g.save('FigS9')

def figure3():
    """Pair the two streams. Keep changes in window distinct from changes in origin."""
    g=Chart(171)
    g.title(1,3,'a','US admissions by day of first reading')
    g.title(94,3,'b','US admissions by week ending')
    g.sym(23,10,'COVID-19',blue,'o',4.2)
    g.sym(54,10,'Influenza',plum,'D',4.0)
    g.t(140.5,10,'51 matched weeks per ending',6.4,muted,ha='center')
    shift=tab('S32_shift').query('L==4')
    endings=tab('S32_endings').query('L==4 and draws=="original" and h==10')
    assert len(shift)==10 and len(endings)==7
    week=range(7)
    for k in range(2):
        ax=g.ax(14.5+k*88.9,15,74.8,35.5)
        axes_fmt(ax,True,False,'l')
        ax.set_ylim(-1.6,14)
        ax.set_yticks([0,3,6,9,12])
        ax.axhline(0,lw=.65,c=ink)
        ax.set_ylabel('Net reduction (pp)')
        ax.tick_params(axis='x',length=0)
        for j,(s,t,m,c) in enumerate([('HHS2022','covid_net','o',blue),('HHS_flu_2022','flu_net','D',plum)]):
            frame=filter_tag(shift,s).sort_values('start') if not k else endings
            col='net' if not k else t
            xx=np.arange(len(frame))+(j-.5)*.22
            if k==0:ax.plot(xx,frame[col],lw=.65,color=shade(c,.72),ls='-' if j==0 else '--')
            for pos,(_,r) in zip(xx,frame.iterrows()):whisk(ax,pos,r[col],r[col+'_lo'],r[col+'_hi'],c,m,3.7,True)
        if k==0:
            ax.set_xlim(-.45,4.45)
            ax.set_xticks(range(5),['0 to 3','1 to 4','2 to 5','3 to 6','4 to 7'])
            ax.set_xlabel('Days since both weeks first became available')
        else:
            ax.set_xlim(-.46,6.46)
            ax.set_xticks(week,endings.weekday)
            ax.set_xlabel('Last day of the reporting week')
    g.title(1,68,'c','Misses recovered among all corrections')
    g.title(94,68,'d','Difference in the share of recovered misses')
    g.t(139.8,74,'COVID-19 minus influenza',6.35,muted,ha='center')
    g.sym(23,74,'COVID-19',blue,'o',4.2)
    g.sym(54,74,'Influenza',plum,'D',4)
    a=g.ax(15,79.5,74.3,36.4)
    b=g.ax(105,79.5,63.8,36.4)
    for ax in [a,b]:
        axes_fmt(ax,False,True,'b')
        ycats(ax,endings.weekday)
        ax.axhspan(4.5,6.52,color=cloud,ec='none',zorder=-2)
    a.set(xlim=(18,79),xticks=[20,30,40,50,60,70],xlabel='Share of corrections (%)')
    b.set(xlim=(-20,42),xticks=[-20,-10,0,10,20,30,40],xlabel='Paired difference (pp)')
    b.axvline(0,color=ink,lw=.7,ls='--')
    for i,r in enumerate(endings.itertuples()):
        a.plot([r.flu_share,r.covid_share],[i,i],lw=1.2,color=grid,zorder=2)
        single(a,r.flu_share,i,plum,'D',4,zorder=4)
        single(a,r.covid_share,i,blue,'o',4.15,zorder=5)
        whisk(b,r.gap_share,i,r.gap_share_lo,r.gap_share_hi,blue,'s',3.25)
        g.t(182,79.5+(i+.53)*36.4/7,num(r.gap_share,2),6.45,ink,True,'right')
    # A common scale for the two disjoint groups of German states.
    annual=tab('season').sort_values('year')
    for j,(n,c,m,desc) in enumerate([(360,sea,'o','German development states'),(120,blue,'s','German held-out states')]):
        x=1+93*j
        g.title(x,132,'ef'[j],desc)
        g.t(x+87.5,132,f'{n} comparisons per year',6.05,muted,ha='right')
        g.t(x+87.5,138,'Gain (pp)',6.05,muted,ha='right')
        h=annual[annual.n.eq(n)]
        assert h.year.tolist()==[2024,2025,2026] and (h.gain_B==2000).all()
        assert np.allclose(100*(h.day0-h.day3)/n,h.gain)
        ax=g.ax(x+13,137.5,60,22.2)
        axes_fmt(ax,False,True,'b')
        ycats(ax,h.year.astype(str))
        ax.set_xlim(-.6,24)
        ax.set_xticks([0,4,8,12,16,20,24])
        ax.set_xlabel('Reduction in disagreement (percentage points)')
        ax.axvline(0,lw=.6,color=axis)
        for i,row in enumerate(h.itertuples()):
            ax.plot([0,row.gain],[i,i],c=shade(c,.19),lw=3.4,zorder=1,solid_capstyle='butt')
            whisk(ax,row.gain,i,row.gain_lo,row.gain_hi,c,m,4.4,False,j==1,.92)
            g.t(x+87.5,137.5+(i+.53)*7.4,num(row.gain,2),7,c,True,'right')
    g.save('Fig3')

def figureS11():
    g=Chart(122,180)
    g.title(1,3,'a','Daily admissions relative to the counts at age 40')
    s=tab('S34_profile').query('support=="complete3" and age>=3')
    for j,(tag,title,c) in enumerate([('HHS2022','US COVID-19',blue),('HHS_flu_2022','US influenza',plum),('CH21all','Swiss COVID-19',sea)]):
        v=filter_tag(s,tag)
        g.t(39+56.5*j,10,title,6.8,ink,True,'center')
        ax=g.ax(14.8+56.5*j,15,48.2,29)
        axes_fmt(ax,True,False,'l')
        ax.set_xlim(1.3,41.3)
        ax.set_xticks([3,7,14,21,28,40])
        ax.set_yticks([[0,1,2,3],[-.2,0,.2,.4],[-50,-40,-30,-20,-10,0]][j])
        ax.set_ylim([(-.35,3.3),(-.25,.5),(-54,4)][j])
        ax.axhline(0,color=ink,lw=.55,ls='--')
        ax.plot(v.age,v.offset,'-o',c=c,ms=2.65,lw=.95,mew=.3,mec=white)
        if not j:ax.set_ylabel('Deviation (%)')
        ax.set_xlabel('Days since admission')
    g.title(1,62,'b','Current seven-day total relative to age 40')
    g.title(94,62,'c','Day 3 corrections retained at each check')
    daily=tab('S33_daily')
    ref=tab('S33_references')
    ax=g.ax(12.4,76,71,34)
    axes_fmt(ax,True,False,'l')
    ax.set(xlim=(-.2,7.2),xticks=range(8),ylim=(-48,8),yticks=[-40,-30,-20,-10,0],xlabel='Days since the first complete pair',ylabel='Deviation (%)')
    ax.axhline(0,lw=.55,c=ink,ls='--')
    for i,(tag,lab,c,m) in enumerate([('later_seen','DE later dev.',orange,'s'),('HHS2022','US',blue,'o'),('CH21all','Swiss',sea,'^')]):
        g.sym([13,46,65][i],69,lab,c,m,4.1)
        v=filter_tag(daily,tag)
        ax.plot(v.k,v.current,c=c,marker=m,ls=['-','--','-.'][i],ms=3.5,mec=white,mew=.35)
    z=ref.pivot(index='sample',columns='reference',values='retention_all').loc[order,['60','90','120','180','last']].to_numpy()
    ax=g.ax(111,73.6,68,37)
    ax.set(xlim=(-.5,4.5),ylim=(5.5,-.5))
    for i in range(6):
        for j in range(5):
            ax.add_patch(Rectangle((j-.49,i-.47),.98,.94,fc=shade(blue,.08+min(.5,(100-z[i,j])*.16)),ec='none'))
            txt(ax,j,i,num(z[i,j],1),ink,6.45)
    ax.set_yticks(range(6),['DE 24 dev.','DE 24 held','DE later dev.','DE later held','US','Swiss'])
    ax.set_xticks(range(5),['60','90','120','180','Cutoff'])
    ax.tick_params(length=0,labelsize=6.3)
    ax.set_xlabel('Reference age in days or archive cutoff')
    for spine in ax.spines.values():spine.set_visible(False)
    g.save('FigS11')

def figureS12():
    g=Chart(129,180)
    g.title(1,3,'a','Calibration of the probability of a correction')
    g.t(178,3,'Dashed line indicates perfect calibration',6.2,muted,ha='right')
    v=tab('S35_calibration').query('metric=="correction"')
    u=tab('S35_policy').query('L==4')
    x=[25,50,75]
    for i,(s,title,c) in enumerate([('later_seen','Germany, later development',sea),('HHS2022','United States, COVID-19',blue),('CH21all','Switzerland',plum)]):
        off=56.6*i
        g.t(39.2+off,10,title,6.9,ink,True,'center')
        a=g.ax(15.5+off,15,47.5,33.4)
        axes_fmt(a)
        a.set(xlim=(-.03,1.03),ylim=(-.04,1.03),xticks=np.arange(0,1.01,.25),yticks=np.arange(0,1.01,.25))
        a.plot([0,1],[0,1],ls='--',c=muted,lw=.65)
        a.set_xticklabels(['0','0.25','0.50','0.75','1'])
        a.set_yticklabels(['0','0.25','0.50','0.75','1'])
        a.set_xlabel('Mean predicted probability')
        if not i:a.set_ylabel('Observed fraction')
        for row in filter_tag(v,s).itertuples():
            whisk(a,row.predicted,row.observed,row.observed_lo,row.observed_hi,c,'o',2.7+row.n**.25*.42,True)
        a=g.ax(15.5+off,76,47.5,32.5)
        axes_fmt(a)
        a.set(xlim=(18,82),ylim=(0,29),xticks=x,yticks=[0,5,10,15,20,25])
        a.set_xlabel('Review slots (%)')
        if not i:a.set_ylabel('Disagreement (%)')
        out=filter_tag(u,s).set_index('budget')
        for j,(name,col,mark,lab) in enumerate([('random',muted,'s','Random'),('declines',sea,'o','Declines first'),('closest',plum,'D','Closest first'),('model_errors',orange,'^','Fitted score')]):
            if not i:g.sym([16.1,47,84,120][j],69,lab,col,mark,4.2)
            pts=out.loc[list(map(str,x))]
            yy=100*pts[name]/pts.n
            a.plot(x,yy,color=col,ls=[':',(0,(3,2)),'-.','-'][j],lw=[.85,.8,.8,1.1][j],ms=3.5,marker=mark,mew=.45,mec=white)
        q=out.loc['observed']
        g.t(39+off,123,'Initial declines    '+str(int(q.slots))+' of '+f'{int(q.n):,}',6.4,ink,True,'center')
    g.title(1,62,'b','Disagreements at three fixed review capacities')
    g.save('FigS12')

def figureS13():
    g=Chart(131,180)
    a=tab('S38_windows')
    g.title(1,3,'a','Rolling reductions in disagreement over the 97 later German weeks')
    for j,(s,title) in enumerate([('later_seen','Development states'),('later_unseen','Geographically held-out states')]):
        ax=g.ax(13.6+85*j,15,73,35.8)
        g.t(50+85*j,9.7,title,6.7,ink,True,'center')
        axes_fmt(ax,True,False,'l')
        ax.set(ylim=(-3,20),yticks=[0,5,10,15,20])
        ix=sorted(filter_tag(a,s).end.unique())
        ticks=[0,20,39,58,77]
        ax.set_xticks(ticks,[pd.to_datetime(ix[k]).strftime('%b %Y') for k in ticks])
        ax.set_xlim(-1,78)
        ax.axhline(0,c=ink,lw=.6)
        if not j:ax.set_ylabel('Reduction (pp)')
        for l,c,sty in [(20,blue,'-'),(30,orange,'--')]:
            u=a[(a.window==l)&(a['sample']==s)]
            xx=[ix.index(z) for z in u.end]
            ax.fill_between(xx,u.gain_lo.to_numpy(),u.gain_hi.to_numpy(),color=c,alpha=.12,lw=0)
            ax.plot(xx,u.gain,c=c,ls=sty,lw=.9)
    for j,(c,lab) in enumerate([(blue,'20 weeks'),(orange,'30 weeks')]):
        p=13.5+j*35
        g.line(p,61,p+8,61,c,.95,'--' if j else '-')
        g.t(p+10,61,lab,6.25)
    g.t(169.5,61,'Window ending month',6.4,muted,ha='right')
    g.title(1,71,'b','Net corrections by distance at first reading')
    g.title(94,71,'c','Net corrections in exchanged slots')
    z=tab('S34_initial_distance').query('group=="all"')
    u=tab('S34_swaps')
    ylabels=['DE 24 dev.','DE 24 held','DE later dev.','DE later held','US COVID-19','Swiss','US influenza']
    for j in range(2):
        ax=g.ax(20.5+91*j,84,65.8,35.4)
        axes_fmt(ax,False,True,'b')
        ax.axvline(0,color=axis,lw=.65)
        ycats(ax,ylabels)
        ax.set_xlabel('Net corrections per 100 reviews')
        ax.set_xlim((-6,66) if j==0 else (-6,51))
        ax.set_xticks([0,10,20,30,40,50,60] if j==0 else [0,10,20,30,40,50])
        for i,tag in enumerate(order+['HHS_flu_2022']):
            if j==0:
                for h,(pos,r) in enumerate(filter_tag(z,tag).sort_values('lower').iterrows()):
                    if pd.notna(r.yield_pp):single(ax,r.yield_pp,i+(h-1)*.21,[blue,plum,orange][h],['o','s','^'][h],4)
            else:
                sub=filter_tag(u,tag).set_index('group')
                x1,x2=sub.loc['in','yield_pp'],sub.loc['out','yield_pp']
                ax.plot([x1,x2],[i,i],lw=1.35,color=grid)
                single(ax,x1,i,blue,'o',4.15)
                single(ax,x2,i,orange,'D',4.05)
    for x,lab,c,m in [(14,'≤0.05',blue,'o'),(37,'>0.05 to 0.15',plum,'s'),(70,'>0.15',orange,'^'),(110,'Gained',blue,'o'),(143,'Displaced',orange,'D')]:
        g.sym(x,77.5,lab,c,m,4.1)
    g.save('FigS13')

if __name__=='__main__':
    import sys
    funcs=[z for z in sorted(globals()) if z.startswith('figure') and callable(globals()[z])]
    for z in funcs:
        if len(sys.argv)==1 or z[6:] in sys.argv[1:]:globals()[z]()
