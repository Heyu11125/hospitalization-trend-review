from v53_style import *
def draw(get):
 g=Chart(get,159)
 w=get('a','S38_windows','window end gain gain_lo gain_hi').sort_values('end')
 span=pd.to_datetime(w.end);weeks=(span.max()-span.min()).days//7+int(w.window.min())
 g.title(1,3,'a',f'Rolling reductions in disagreement over the {weeks:,} later German weeks')
 get.__self__.derived('a',num(weeks),'S38_windows','end range in weeks + shortest window','end window',str((span.min(),span.max(),w.window.min())))
 axes=[]
 for j in range(2):
  left=13+j*83;g.t(left+35,10,names[j+2]+'   ·   '+num(get('a','primary','regions',L=4,sample=order[j+2]).regions.iat[0])+' states',b=True,ha='center')
  a=g.ax(left,15,70,37);axes.append(a);u=sub(w,j+2)
  dates=sorted(u.end.unique());ix=np.rint(np.linspace(0,len(dates)-1,5)).astype(int)
  for h,(l,d) in enumerate(u.groupby('window')):
   x=[dates.index(t) for t in d.end];c=[ink,sea][h];ls=['-','--'][h]
   a.plot(x,d.gain,ls,c=c);a.fill_between(x,d.gain_lo,d.gain_hi,color=c,alpha=.13,lw=0)
   if not j:g.line(13+35*h,62,21+35*h,62,c,1,ls);g.t(23+35*h,62,f'{l} weeks')
  for k in ix:get.__self__.derived('a',pd.Timestamp(dates[k]).strftime('%b %Y'),'S38_windows',order[2+j],'end',dates[k])
  a.set_xticks(ix,[pd.Timestamp(dates[t]).strftime('%b %Y') for t in ix]);a.axhline(0,c=ink,lw=.6)
  a.grid(axis='y',lw=.4,color=ash)
  if not j:a.set_ylabel('Reduction (pp)')
 shared(axes);g.t(172,62,'Window ending month',ha='right')
 g.title(1,70,'b','Net corrections by distance at first reading')
 g.title(91,70,'c','Net corrections in exchanged slots')
 z=get('b','S34_initial_distance','lower upper n yield_pp',group='all')
 u=get('c','S34_swaps','n yield_pp',group=['in','out'])
 for j in range(2):
  a=g.ax(20+89*j,84,49 if not j else 41,63);forest(a)
  a.set_yticks(range(7),[s.replace(', ',',\n').replace('Swiss ','Swiss\n') for s in names])
  a.xaxis.set_major_locator(MaxNLocator(4))
  a.set_xlabel('Net corrections per 100 '+['records in the band','exchanged slots'][j])
  if j:g.t(162,79,'Slots exchanged',ha='center',b=True)
  else:g.t(80,79,'n',ha='center',b=True)
  for i in range(7):
   if not j:
    rows=sub(z,i).sort_values('lower');x,y=rows.upper.iloc[:2]
    for h,r in enumerate(rows.itertuples()):
     c=[ink,plum,sea][h];m='os^'[h];pos=i+(h-1)*.305
     if not i:g.sym([3,24,54][h],77,[f'≤{num(x,5)}',f'>{num(x,5)} to {num(y,5)}',f'>{num(y,5)}'][h],c,m)
     a.plot(r.yield_pp,pos,m,c=c,ms=3.8)
     g.sym(74,84+(pos+.5)*9,'',c,m,3.1);g.t(85,84+(pos+.5)*9,num(r.n),ha='right')
   else:
    v=sub(u,i).set_index('group');p,t=v.loc['in'],v.loc['out']
    if not np.isclose(p.n,t.n):raise ValueError('Unequal exchange denominators '+order[i])
    idx,=sub(u,i).query('group=="in"').index
    g.t(162,84+(i+.5)*9,get.__self__.literal('S34_swaps',idx,'n'),ha='center')
    get.__self__.derived('c',num(p.n),'S34_swaps',order[i]+' in/out','n',p.n)
    dy=.14 if np.isclose(p.yield_pp,t.yield_pp) else 0
    a.plot([p.yield_pp,t.yield_pp],[i-dy,i+dy],c=ash,lw=1.4)
    for h,(r,c,m) in enumerate([(p,orange,'o'),(t,blue,'D')]):
     if not i:g.sym(95+h*26,77,['Gained','Displaced'][h],c,m)
     a.plot(r.yield_pp,i+dy*(2*h-1),m,c=c,ms=4)
 return g.f
