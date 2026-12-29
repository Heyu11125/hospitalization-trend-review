from v53_style import *
def draw(get):
 g=Chart(get,149)
 g.title(1,3,'a','Net corrections per 100 rechecks')
 g.sym(32,9,'Initial declines',ink,'o');g.sym(59,9,'Other reports',muted,'D',outline=True)
 a=g.ax(32,14,51,50);forest(a,6);a.set_xlabel('Net corrections per 100 rechecks')
 counts=get('a','primary','n',L=4)
 g.t(82,3,'n = declines / other reports',ha='right')
 u=get('a','directions','initial reviews yield_per_100 yield_per_100_lo yield_per_100_hi')
 nn=u.pivot(index='sample',columns='initial',values='reviews').loc[order[:6],['decline','other']]
 if not np.array_equal(nn.sum(axis=1),counts.set_index('sample').loc[order[:6],'n']):raise ValueError('direction totals')
 a.set_yticks(range(6),[names[i]+'\nn = '+num(x)+' / '+num(y) for i,(x,y) in enumerate(nn.values)])
 for i in range(6):
  for j,r in enumerate(sub(u,i).sort_values('initial').itertuples()):
   dot(a,i+(j-.5)*.34,r.yield_per_100,r.yield_per_100_lo,r.yield_per_100_hi,j)
 ex=get('b','exchange','kind slots net',sample=order[4])
 e=ex.set_index('kind',verify_integrity=True)
 if not np.isclose(e.at['lost_reviews','slots'],e.at['gained_reviews','slots']):raise ValueError('slot counts')
 def showval(t,col):return get.__self__.literal('exchange',ex[ex.kind==t].index.item(),col)
 total=e.loc['common_reviews','slots']+e.loc['lost_reviews','slots']
 g.title(88,3,'b',f'US slots   ·   {num(total)}')
 get.__self__.derived('b',num(total),'exchange','HHS2022 common_reviews + lost_reviews','slots',total)
 for x,t,c in [(93,'Kept',muted),(113,'Removed',blue),(141,'Added',orange)]:g.sym(x,9,t,c)
 clear=dict(facecolor=white,edgecolor='none',pad=.45)
 b=g.ax(107,14,63,50);b.grid(axis='x',color=ash,lw=.5)
 for j,k in enumerate(['lost_reviews','gained_reviews']):
  x=0;details=[]
  for h,t in enumerate(['common_reviews',k]):
   r=e.loc[t];c=muted if not h else [blue,orange][j]
   b.barh(j,r.slots,left=x,height=.47,color=c,hatch='' if not h else ['///','...'][j],ec=white)
   details.append((x+r.slots/2,r.slots,r.net));x+=r.slots
  for h,(mid,slots,net) in enumerate(details):
   # Split narrow or empty segments into two aligned labels below the bar.
   name=['common_reviews',k][h]
   narrow=min(z[1] for z in details)<.24*x or not x
   if not narrow:b.text(mid,j,showval(name,'slots'),ha='center',va='center',color=white,weight='bold',bbox=dict(facecolor=muted if h==0 else [blue,orange][j],edgecolor='none',pad=1))
   b.text(.25+.5*h if narrow else mid/x,j+.34,(showval(name,'slots')+' slots\n' if narrow else '')+showval(name,'net')+' net corrections',transform=b.get_yaxis_transform(),ha='center',va='top',bbox=clear)
 b.margins(x=0);b.set_yticks([0,1],['Decline-first','Closest-first']);b.set_ylim(1.7,-.35);b.set_xlabel('State-weeks selected')
 b.xaxis.set_major_locator(MaxNLocator(4))
 g.title(1,79,'c','US error costs');g.title(88,79,'d','Sensitivity to the ranking score')
 c=g.ax(13,91,67,41);c.set_ylabel('Loss difference per 100')
 t,=get('c','allocation','flag_fn near_fn flag_fp near_fp',sample=order[4],L=4,budget='observed').itertuples()
 z=get('c','cost','fp_cost near_flag',sample=order[4]).sort_values('fp_cost')
 c.plot(z.fp_cost,z.near_flag,'D-',c=ink);c.axhline(0,c=ink,lw=.6);c.margins(y=.48)
 c.grid(axis='y',color=ash,lw=.4)
 den=t.near_fp-t.flag_fp
 if den:
  ratio=(Decimal(str(t.flag_fn))-Decimal(str(t.near_fn)))/(Decimal(str(t.near_fp))-Decimal(str(t.flag_fp)))
  s='Equal loss at '+fixed(ratio,2)
  get.__self__.derived('c',s,'allocation','HHS2022 L=4 observed','(flag_fn-near_fn)/(near_fp-flag_fp)',str((t.flag_fn,t.near_fn,t.near_fp,t.flag_fp)))
  c.axvline(float(ratio),c=muted,ls='--',lw=.6)
  c.annotate(s,(float(ratio),1),xycoords=('data','axes fraction'),xytext=(0,4),textcoords='offset points',ha='center')
  c.text(.03,.06,'Closest-first favored',transform=c.transAxes,color=orange,bbox=clear)
  c.text(.97,.94,'Decline-first favored',transform=c.transAxes,ha='right',va='top',color=blue,bbox=clear)
 c.set_xlabel('Cost of a false decline relative to a miss')
 d=g.ax(118,91,52,41);forest(d,6);v=get('d','other_rankings','minus_flag')
 for j,(lab,method,col,m,x) in enumerate([('Symmetric','relative_symmetric',plum,'D',91),('Previous','relative_previous',ink,'o',121),('Absolute','absolute',sea,'^',148)]):
  g.sym(x,85,lab,col,m)
  for i in range(6):
   r,=sub(v,i).query('method==@method').itertuples()
   d.plot(r.minus_flag,i+(j-1)*.26,m,c=col,ms=3.7)
 d.set_xlabel('Closest-first minus decline-first (pp)')
 g.t(145,145,'Negative favors closest-first',ha='center')
 return g.f
