from v53_style import *
def draw(get):
 g=Chart(get,104);g.title(1,3,'a','Rechecking each group')
 g.sym(85,3,'Initial declines',ink,'o');g.sym(125,3,'Other reports',muted,'D',outline=True)
 a=g.ax(32,8,137,42);forest(a)
 d=get('a','plot_net_corrections','net_per_100 lo hi',panel='a')
 for i in range(7):
  for j,k in enumerate(['declines','others']):
   r,=sub(d,i).query('group==@k').itertuples()
   dot(a,i+(j-.5)*.38,r.net_per_100,r.lo,r.hi,j)
 a.set_xlabel('Net corrections per 100 rechecks')
 d=get('b','plot_net_corrections','budget exchanged fix_fn fix_fp new net',panel='b',sample=order[4],budget=25)
 if d.exchanged.nunique()!=1 or not np.allclose(d.fix_fn+d.fix_fp-d.new,d.net):raise ValueError('exchanged slots')
 g.title(1,64,'b',f'US COVID-19 at {num(d.budget.iloc[0])}%')
 for x,k,t in [(39,'missed','Recovered misses'),(81,'withdrawn','Withdrawn false declines'),(135,'new','New errors')]:bandkey(g,x,64,k,t)
 b=g.ax(24,70,93,24);b.axvline(0,c=muted,lw=.6)
 for j,k in enumerate(['in','out']):
  r,=d[d.group==k].itertuples()
  for kind,v,x in [('missed',r.fix_fn,0),('withdrawn',r.fix_fp,r.fix_fn),('new',-r.new,0)]:
   c,h=corrections[kind];b.barh(j,v,left=x,height=.55,color=c,hatch=h,edgecolor=muted if kind=='new' else white,lw=.4)
  s=get.__self__.literal('plot_net_corrections',r.Index,'exchanged',6)+' slots · '+get.__self__.literal('plot_net_corrections',r.Index,'net',6)+' net corrections'
  g.t(120,76+12*j,s)
  get.__self__.derived('b',s,'plot_net_corrections','panel=b group='+k,'exchanged net',str((r.exchanged,r.net)))
 # Reserve 5% of the displayed width beyond the positive stacked endpoint.
 left=b.get_xlim()[0]
 right=max(0.,(d.fix_fn+d.fix_fp).max())
 b.set_xlim(left,left+(right-left)/.95 if right>left else left+1)
 b.xaxis.set_major_locator(MaxNLocator(nbins=6,integer=True,min_n_ticks=1))
 b.set_yticks([0,1],['Added by C','Dropped from P']);b.set_ylim(1.5,-.5);b.set_xlabel('Expected count')
 return g.f
