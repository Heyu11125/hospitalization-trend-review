from v53_style import *
def draw(get):
 g=Chart(get,118)
 g.title(1,2.7,'a','Changes in corrected classifications · Corrected reports only')
 g.sym(89,2.7,'False decline withdrawn',sea,'o');g.sym(130,2.7,'Missed decline recovered',plum,'^')
 trans=lambda v:np.arcsinh(np.asarray(v)/.038)
 ticks=[-1,-.2,-.05,0,.05,.2,1]
 for j,i in enumerate(show):
  x=14+j*54;g.t(x+24,9,names[i],b=True,ha='center')
  a=g.ax(x,13,49,38);u=get('a','transitions','gain relative0 relative3',sample=order[i],gain=1)
  v=u.dropna(subset=['relative0','relative3'])
  for val in trans(ticks):a.axhline(val,c=muted if not val else ash,lw=.45,ls='--' if not val else '-',zorder=0)
  for h,k in enumerate(['correct_fp','correct_fn']):
   d=v[v.transition==k][['relative0','relative3']]
   if not len(d):continue
   col=corrections[['withdrawn','missed'][h]][0]
   a.plot([0,1],trans(d.values.T),color=col,alpha=.18 if len(d)>40 else .72,lw=.32,ls=['-','--'][h])
   a.plot([0,1],trans(d.median()),['o-','^--'][h],color=col,lw=1.25,mec=white,mew=.35)
   if h:a.scatter([0,1],trans(d.median()),marker='^',s=35,facecolor=col,edgecolor=white,lw=.35,hatch='////',zorder=5)
  a.set(xlim=(-.09,1.09),ylim=(-4.24,4.24));a.set_xticks([0,1],['Day 0','Day 3'])
  a.set_yticks(trans(ticks),[num(k,2) for k in ticks]);a.tick_params(length=0,labelleft=not j);a.spines.left.set_visible(not j)
  if not j:a.set_ylabel('Signed distance from the threshold')
  s=f'{len(v):,} corrections' if len(v)==len(u) else f'{len(v):,} of {len(u):,} corrections shown'
  g.t(x+24,59,s,ha='center');get.__self__.derived('a',s,'transitions',order[i]+' gain=1 complete / total','relative0 relative3 gain',f'{len(v)}/{len(u)}')
 g.title(1,65,'b','Revision to the current week');g.t(72,71,'Share of region-weeks',ha='center')
 a=g.ax(31,75,82,33);ycats(a,6);a.set(xlim=(0,100),xticks=[0,25,50,75,100],xlabel='Region-weeks (%)')
 d=get('b','revisions','lower_x same_x higher_x n',events='all')
 for j,t in enumerate(['Lower','Same','Higher']):g.t(125+19*j,71,t,b=True,ha='center')
 for i in range(6):
  r,=sub(d,i).itertuples();x=0
  for j,v in enumerate([r.lower_x,r.same_x,r.higher_x]):
   w=100*v/r.n if r.n else 0
   a.barh(i,w,left=x,color=[plum,ash,sea][j],edgecolor=muted if j==1 else white,lw=.5,hatch=['///','',''][j],height=.68)
   x+=w;g.t(125+19*j,75+(i+.5)*5.5,num(v),ha='center')
 return g.f
