from v53_style import *
def draw(get):
 g=Chart(get,81)
 d=get('a','S30_weekly','week_end withdrawn fixed_misses')
 r,=get('a','primary','regions weeks',sample='HHS2022',L=4).itertuples()
 g.t(1,3,f'US corrections in the same {r.regions:,} states and {r.weeks:,} weeks',b=True)
 bandkey(g,80,3,'withdrawn','False declines withdrawn');bandkey(g,125,3,'missed','Missed declines recovered')
 peak=max(1,d.withdrawn.max(),d.fixed_misses.max());step=int(np.ceil(peak/2))
 for j,k in enumerate(['covid','influenza']):
  u=d[d.stream==k].sort_values('week_end');x=np.arange(len(u));left=12+82*j
  if u.week_end.nunique()!=len(u) or len(u)!=r.weeks:raise ValueError('weekly support')
  g.t(left+37,10,names[4+2*j],b=True,ha='center')
  a=g.ax(left,14,74,56);a.grid(axis='y',lw=.4,color=ash)
  for col,v in [('withdrawn',u.withdrawn),('missed',-u.fixed_misses)]:
   c,h=corrections[col];a.bar(x,v,width=.83,color=c,hatch=h,edgecolor=white,lw=0)
  a.axhline(0,c=ink,lw=.6);a.set(xlim=(-.7,len(x)-.3),ylim=(-2.2*step,2.2*step))
  ticks=np.arange(-2,3)*step;a.set_yticks(ticks,[num(abs(t)) for t in ticks])
  ix=np.minimum(len(u)-1,np.rint(np.linspace(0,len(u),5)).astype(int))
  dates=[pd.Timestamp(u.week_end.iloc[t]) for t in ix]
  a.set_xticks(ix,[v.strftime('%d %b').lstrip('0') for v in dates])
  for v in dates:get.__self__.derived('a',v.strftime('%d %b %Y').lstrip('0'),'S30_weekly',k,'week_end',str(v.date()))
  if not j:
   g.t(3,28,'Withdrawn false declines',rotation=90,ha='center')
   g.t(3,56,'Recovered misses,\nabsolute count',rotation=90,ha='center')
 g.t(90,78,'Target week ending in '+str(dates[0].year),ha='center')
 return g.f
