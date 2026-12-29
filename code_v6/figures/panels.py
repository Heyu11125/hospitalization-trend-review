from v53_style import *
from matplotlib.colors import LinearSegmentedColormap,Normalize,ListedColormap
from matplotlib.patches import Polygon
from itertools import product
from math import ceil
short=['DE 24 dev.','DE 24 held','DE later dev.','DE later held','US COVID-19','Swiss']
days='Mon Tue Wed Thu Fri Sat Sun'.split()
def check(v,msg):
 if not v:raise ValueError(msg)
def ci(*keys):return ' '.join(k+s for k in keys for s in ('','_lo','_hi'))
def primary(get,cols,p='a'):
 return get(p,'primary','sample '+cols,L=4).set_index('sample',verify_integrity=True).loc[order[:6]]
def only(x):
 check(x.nunique()==1 and x.notna().all(),str(x))
 return x.iloc[0]
def rows(a,labels):
 a.set_yticks(range(len(labels)),labels);a.set_ylim(len(labels)-.5,-.5);a.tick_params(axis='y',length=0)
 a.spines.left.set_visible(False);a.grid(axis='x',lw=.4,c=ash);a.xaxis.set_major_locator(MaxNLocator(4))
def point(a,y,r,k,j=0):
 dot(a,y,r[k],r[k+'_lo'],r[k+'_hi'],j)
def vertical(a,x,d,k,j,line=False):
 c=[blue,plum,sea][j];m='oD^'[j]
 a.vlines(x,d[k+'_lo'],d[k+'_hi'],color=c,lw=.8)
 a.plot(x,d[k],marker=m,c=c,mfc=white if j==1 else c,ms=3.6,ls=['-','--',':'][j] if line else 'none')
def s1(get):
 g=Chart(get,113)
 u=get('abc','S30_paired','stream total_false total_misses corrected fixed_miss '+ci('misses_among_initial_errors','misses_among_corrections')).set_index('stream',verify_integrity=True).loc[['covid','influenza','covid_minus_influenza']]
 v=get('bc','S30_composition','metric '+ci('percent'),L=4).set_index('metric')
 weekly=get('a','S30_weekly','stream withdrawn fixed_misses').groupby('stream').sum(numeric_only=True)
 for k in ['covid','influenza']:
  z=weekly.loc[k];r=u.loc[k]
  check(r.corrected==z.withdrawn+z.fixed_misses and r.fixed_miss==z.fixed_misses,'weekly corrections')
 cols=int(get('a','parameters','symbols').symbols.iat[0])
 g.title(1,3,'a','Initial errors by outcome');g.t(171,3,'New errors not shown',ha='right')
 for x,label,m,c,o in [(2,'False decline','s',sea,False),(38,'Missed decline','o',plum,False),(90,'Corrected','o',ink,False),(127,'Still wrong','o',ink,True)]:g.sym(x,10,label,c,m,4,o)
 for j,r in enumerate(u.iloc[:2].itertuples()):
  x=3+j*86;g.t(x,17,['COVID-19','Influenza'][j],b=True)
  for h,(n,k,c,m) in enumerate([(r.total_false,r.corrected-r.fixed_miss,sea,'s'),(r.total_misses,r.fixed_miss,plum,'o')]):
   check(0<=k<=n and int(n)==n and int(k)==k,'S1 totals')
   a=g.ax(x,21+20*h,52,17);a.set_axis_off();a.set(xlim=(-.5,cols-.5),ylim=(max(9,ceil(n/cols))-.5,-.5))
   for ids,fc in [(np.arange(k),c),(np.arange(k,n),white)]:a.scatter(ids%cols,ids//cols,marker=m,s=10,fc=fc,ec=c,lw=.5)
   g.t(x+55,29+20*h,num(k)+' / '+num(n)+'\ncorrected')
   get.__self__.derived('a',num(k)+' / '+num(n),'S30_paired',r.Index,'corrected − fixed_miss / total_false' if not h else 'fixed_miss / total_misses',str(tuple(r[1:5])))
 g.title(1,65,'b','Miss share by denominator');g.title(97,65,'c','COVID-19 minus influenza')
 g.sym(38,71,'COVID-19',ink,'o');g.sym(64,71,'Influenza',muted,'D',outline=True)
 a=g.ax(39,76,47,27);z=g.ax(102,76,66,27)
 rows(a,['Initial errors','Corrections','Corrections, equal mix']);rows(z,['']*3);z.axvline(0,c=muted,lw=.6)
 a.set_xlabel('Missed declines (%)');z.set_xlabel('Difference (pp)')
 for i,k in enumerate(['misses_among_initial_errors','misses_among_corrections','percent']):
  for j,lab in enumerate(['covid','flu','gap']):
   r=u.iloc[j] if i<2 else v.loc['balanced_'+lab]
   point(a if j<2 else z,i+((j-.5)*.32 if j<2 else 0),r,k,int(j==1))
 return g.f
def matrix(g,x,y,w,h,values,cols,labels,div=False,highlight=None,strings=None,split=None):
 v=np.array(values,dtype=float);nr,nc=v.shape;check(np.isfinite(v).all(),'matrix data')
 lim=max(1,ceil(abs(v).max()));norm=Normalize(-lim if div else 0,lim)
 cm=LinearSegmentedColormap.from_list('shade',['#8854a2','#f6f7fa','#007469'] if div else ['#f1f6fa','#8accbf','#0e4160'])
 gap=3 if split else 0;cw=(w-gap)/nc;rh=h/nr
 for j,label in enumerate(cols):
  xx=x+j*cw+(gap if split and j>=split else 0)
  g.t(xx+cw/2,y-4,label,b=True,ha='center')
  for i in range(nr):
   yy=y+i*rh;fc=cm(norm(v[i,j]));outline=j==highlight
   g.f.add_artist(Rectangle((xx/g.w,1-(g.top+yy+rh)/g.h),cw/g.w,rh/g.h,transform=g.f.transFigure,fc=fc,ec=ink if outline else white,lw=1 if outline else .5))
   text=strings[i][j] if strings is not None else num(values[i][j])
   g.t(xx+cw/2,yy+rh/2,text,c=white if np.dot(fc[:3],[.3,.59,.11])<.54 else ink,ha='center')
 for i,name in enumerate(labels):g.t(x-2,y+(i+.5)*rh,name,ha='right')
 return cm,norm
def key(g,x,y,cm,norm):
 a=g.ax(x,y,28,2);a.imshow(np.linspace(0,1,100)[None,:],aspect='auto',cmap=cm);a.set_axis_off()
 for dx,val in [(0,norm.vmin),(14,(norm.vmax+norm.vmin)/2),(28,norm.vmax)]:g.t(x+dx,y+4.5,num(val),ha='center')
def s3(get):
 g=Chart(get,134)
 cfg=get('ab','parameters','age threshold').iloc[0]
 for j,(tab,k,age) in enumerate([('sensitivity','gain','reference'),('policy_grid','near_flag','age')]):
  d=get('ab'[j],tab,'sample threshold n '+age+' '+k)
  d=d[d[age]!='same'].copy();d['days']=d[age].astype(int)
  cols=sorted(set(zip(d.days,d.threshold)));check(len(cols)==9,'S3 grid')
  d['shown']=[fixed(get.__self__.source[tab].at[idx,k],1) for idx in d.index]
  v=d.pivot(index='sample',columns=['days','threshold'],values=k).loc[order[:6],cols]
  y=j*67;g.title(1,y+3,'ab'[j],['Day 0 minus day 3 disagreement (pp)','Closest-first minus decline-first (pp)'][j])
  g.t(6,y+9,['Positive values favor day 3','K = initial declines at each threshold   ·   Negative values favor closest-first'][j])
  labels=[lab+'    '+num(only(sub(d,i).n)) for i,lab in enumerate(short)]
  g.t(38,y+18,'n',ha='right',b=True)
  for age0 in sorted(d.days.unique()):
   ix=np.mean([h for h,z in enumerate(cols) if z[0]==age0])
   g.t(40+(ix+.5)*132/9,y+13,'Day '+num(age0),ha='center',b=True)
  key(g,140,y+2,*matrix(g,40,y+22,132,42,v.values,[num(t)+'%' for _,t in cols],labels,j,cols.index((cfg.age,cfg.threshold)),strings=d.pivot(index='sample',columns=['days','threshold'],values='shown').loc[order[:6],cols].values))
 return g.f
def s4(get):
 g=Chart(get,112);l=get('a','S23_log_ratio','sample day n median '+ci('mean'))
 d=get('b','S23_distances','sample distance');b=get('b','S23_boundary','sample ratio_known near').set_index('sample')
 p=get('b','parameters','bin_step bin_count').iloc[0];edges=np.arange(1,int(p.bin_count))*p.bin_step
 g.title(1,3,'a','Absolute error in the log ratio');g.sym(77,3,'Mean with 95% interval',blue,'o');g.sym(134,3,'Median',plum,'D',outline=True)
 g.title(1,58,'b','Mature ratio minus 0.90   ·   withdrawn false declines only')
 top=[];bot=[]
 for i,s in enumerate(order[:6]):
  x=12+i*27;z=sub(l,i).sort_values('day');a=g.ax(x,18,23,25);top.append(a)
  g.t(x+11,10,short[i],ha='center',b=True);g.t(x+11,14,'n = '+num(only(z.n)),ha='center')
  vertical(a,z.day,z,'mean',0,True);a.plot(z.day,z['median'],'D--',mfc=white,c=plum,ms=3);a.set_xticks(z.day)
  v=sub(d,i).distance;cnt=np.bincount(np.searchsorted(edges,np.array([float(Decimal(str(x)).quantize(Decimal('1e-10'),rounding=ROUND_HALF_UP)) for x in v])),minlength=len(edges)+1)
  check(len(v)==b.at[s,'ratio_known'] and (v>0).all() and cnt[0]==b.at[s,'near'],s+' bins')
  get.__self__.derived('b',num(cnt[0])+' / '+num(len(v)),'S23_boundary',s,'near / ratio_known',str((cnt[0],len(v))))
  g.t(x+11,65,num(cnt[0])+' / '+num(len(v)),ha='center',b=True)
  a=g.ax(x,69,23,27);bot.append(a);a.bar(np.arange(len(cnt)),100*cnt/len(v),color=[orange]+[sea]*len(edges))
  a.patches[0].set_hatch('///');a.patches[0].set_edgecolor(white)
  a.set_xticks([0,len(edges)],['(0, '+fixed(edges[0],2)+']','>'+fixed(edges[-1],2)]);a.tick_params(axis='x',labelsize=6)
 for axes in (top,bot):
  shared(axes,True)
  for a in axes[1:]:a.tick_params(labelleft=False,left=False)
 top[0].set_ylabel('Absolute error');bot[0].set_ylabel('Share (%)')
 g.t(90,52,'Days since first availability',ha='center');g.t(90,108,'First bin count / all eligible withdrawals above each histogram',ha='center')
 return g.f
def s5(get):
 g=Chart(get,146)
 g.title(1,3,'a','Deviation from the age-40 total (%)');g.t(171,3,'Positive: above reference    ·    Negative: below',ha='right')
 d=get('a','S34_profile','sample age n offset',support='complete3')
 for j,i in enumerate([4,6,5]):
  z=sub(d,i).query('age>=3').sort_values('age');x=12+j*56
  g.t(x+23,10,names[i],b=True,ha='center');g.t(x+23,15,num(only(z.n))+(' canton-days' if i==5 else ' state-days'),ha='center')
  a=g.ax(x,19,45,26);a.axhline(0,c=ink,ls='--',lw=.6);a.plot(z.age,z.offset,'o-',c=blue,ms=3)
  a.set_xticks(z.age.iloc[[0,4,6,7,8,9]]);a.yaxis.set_major_locator(MaxNLocator(4))
 g.t(87,54,'Days since admission',ha='center')
 g.title(1,61,'b','Current weekly totals');g.title(67,61,'c','Day 3 corrections retained / original')
 a=g.ax(12,84,48,45);a.axhline(0,c=ink,lw=.5);a.set(xlabel='Days since first pair',ylabel='Deviation (%)')
 d=get('b','S33_daily','sample k current')
 for j,i in enumerate(show):
  v=sub(d,i).sort_values('k');col=[orange,blue,sea][j];m='so^'[j]
  g.sym(14,67+j*5,short[i],col,m);a.plot(v.k,v.current,marker=m,c=col,ls=['-','--','-.'][j],ms=3)
 r=get('c','S33_references','sample reference base_all kept_all retention_all')
 cols=sorted([x for x in r.reference.unique() if x!='last'],key=int)+['last']
 z=r.set_index(['sample','reference'],verify_integrity=True).loc[list(product(order[:6],cols))]
 check(np.allclose(z.retention_all,100*z.kept_all/z.base_all,atol=.0001),"retention rate")
 check(((z.kept_all<=z.base_all)&(z.base_all>0)).all(),'retention')
 arr=(100*(1-z.kept_all/z.base_all)).values.reshape(6,5)
 labels=np.array([num(x)+'/'+num(y) for x,y in zip(z.kept_all,z.base_all)]).reshape(6,5)
 matrix(g,91,84,81,45,arr,cols[:-1]+['Cutoff'],short,strings=labels,split=4)
 g.t(91,71,'Equal age (days)',b=True);g.t(172,71,'Single date',ha='right',b=True)
 g.t(132,137,'Darker cells indicate lower retention',ha='center')
 return g.f
def s6(get):
 g=Chart(get,137)
 u=get('a','S32_shift','sample start end n '+ci('net'),L=4)
 v=get('bcd','S32_endings','weekday n '+ci('covid_net','flu_net','covid_share','flu_share','gap_share'),L=4,h=10,draws='original').set_index('weekday',verify_integrity=True).loc[days]
 g.sym(3,3,'COVID-19',blue,'o');g.sym(37,3,'Influenza',plum,'D',outline=True)
 for j,(title,label) in enumerate([('Start of three-day window','Gain (pp)'),('Gain by week ending','Gain (pp)'),('Composition of corrections','Recovered misses / all corrections (%)'),('COVID-19 minus influenza','Difference in share (pp)')]):
  x=j%2*86;y=j//2*64+10;g.title(x+1,y,'abcd'[j],title)
  g.t(x+6,y+6,'Same '+num(only(u.n))+' state-weeks per indicator' if not j else num(only(v.n))+' per ending')
  a=g.ax(x+14,y+11,68,39);a.grid(axis='y',lw=.4,c=ash);a.set_ylabel(label)
  if j:
   a.axvspan(4.5,6.5,fc='#e6ecee',zorder=-2);a.set_xticks(range(7),days);a.set_xlim(-.5,6.5)
  if j==0:a.set_xlabel('Days since first availability')
  if j!=2:a.axhline(0,c=ink,lw=.5)
  if j==3:vertical(a,np.arange(7),v,'gap_share',2,False)
  else:
   for h,s in enumerate([4,6]):
    d=sub(u,s).sort_values('start') if not j else v
    k='net' if not j else ['covid_','flu_'][h]+('net' if j==1 else 'share')
    vertical(a,np.arange(len(d))+(h-.5)*.23,d,k,h,not j)
    if not j:a.set_xticks(range(len(d)),[num(r.start)+'–'+num(r.end) for r in d.itertuples()])
 return g.f
def s7(get):
 g=Chart(get,134);pr=primary(get,ci('current','previous'))
 wd=get('b','weekday','sample n '+ci('original','aligned')).set_index('sample').loc[order[:6]]
 we=get('cd','week_endings','sample weekday gain near_flag')
 for j,(d,keys,labs) in enumerate([(pr,['current','previous'],['Current week','Previous week']),(wd,['original','aligned'],['First pair','Tuesday–Friday'])]):
  x=j*86
  g.title(x+1,3,'ab'[j],['Contributions to gain (pp)','Both schedules eligible (pp)'][j])
  a=g.ax(x+23,17,58,40);rows(a,short if not j else [v+'  '+num(n) for v,n in zip(short,d.n)]);a.axvline(0,lw=.55,c=ink)
  for h,k in enumerate(keys):
   g.sym(x+20+h*32,10,labs[h],[ink,muted][h],'oD'[h],outline=h)
   for i,(_,r) in enumerate(d.iterrows()):point(a,i+(h-.5)*.36,r,k,h)
  g.title(x+1,69,'cd'[j],['Gain by ending · positive favors day 3','Closest-first minus decline-first'][j])
  g.t(x+6,75,['Negative values favor day 0','Negative values favor closest-first'][j])
  ar=we.pivot(index='sample',columns='weekday',values=['gain','near_flag'][j]).loc[order[:6],days]
  we['shown']=[fixed(get.__self__.source['week_endings'].at[idx,['gain','near_flag'][j]],1) for idx in we.index]
  matrix(g,x+22,86,64,42,ar.values,days,short,True,strings=we.pivot(index='sample',columns='weekday',values='shown').loc[order[:6],days].values)
 return g.f
def s8(get):
 g=Chart(get,163);cfg=get('a','parameters','week_first week_last').iloc[0]
 p=primary(get,'weeks regions n gain')
 tr=get('a','transitions','region week_end iso_week transition gain',sample=['seen','later_seen'])
 tr=tr[tr.iso_week.between(cfg.week_first,cfg.week_last)].copy();tr['year']=tr.week_end.str[:4].astype(int)
 season=get('b','season','sample year n day0 day3 '+ci('gain')).sort_values('year')
 years=sorted(tr.year.unique());check(len(years)==3,'years')
 g.title(1,3,'a','German development states   ·   calendar week')
 for j,(lab,c) in enumerate(zip(['Correct twice','Corrected','Wrong twice','New error'],['#edf1f3',sea,ink,orange])):g.sym(77+25*j,3,lab,c)
 abb='SH HH NI HB NW HE RP BW BY SL BE BB MV SN ST TH'.split()
 for j,yr in enumerate(years):
  u=tr[tr.year==yr];n0=sum(u.gain==1);n1=sum(u.gain==-1)
  h=u.pivot(index='region',columns='iso_week',values='transition').sort_index()
  mat=h.apply(lambda s:s.map(dict(stable_correct=0,correct_fp=1,correct_fn=1,stable_fp=2,stable_fn=2,new_fp=3,new_fn=3))).values
  check(np.isfinite(mat).all() and n0==(mat==1).sum() and n1==(mat==3).sum(),'tiles')
  row,=season[(season.year==yr)&season['sample'].isin(order[::2][:2])].itertuples()
  check(mat.shape==(p.regions.iloc[0],cfg.week_last-cfg.week_first+1),'tile shape')
  check(row.n==mat.size and row.day0==np.count_nonzero(mat==1)+np.count_nonzero(mat==2) and row.day3==n1+(mat==2).sum(),'season')
  get.__self__.derived('a',num(n0)+' corrected, '+num(n1)+' new','transitions',str(yr)+' weeks '+num(cfg.week_first)+'–'+num(cfg.week_last),'count(gain=1), count(gain=-1)',str((n0,n1)))
  x=9+55*j;g.t(x+26,10,str(yr)+'   ·   '+num(n0)+' corrected, '+num(n1)+' new',ha='center',b=True)
  a=g.ax(x,15,52,34);a.imshow(mat,aspect='auto',interpolation='nearest',vmin=0,vmax=3,cmap=ListedColormap(['#edf1f3',sea,ink,orange]))
  for y,k in zip(*np.where(mat==3)):a.add_patch(Rectangle((k-.5,y-.5),1,1,fc='none',ec=ink,lw=.85))
  a.set_yticks(range(len(h)),[abb[int(r)-1] for r in h.index] if not j else ['']*len(h));a.tick_params(length=0)
  ix=[0,*range(4,len(h.columns),5)];a.set_xticks(ix,h.columns[ix])
 g.t(9,57,'State codes follow the German regional identifiers. Full names appear in the caption.',c=muted)
 g.title(1,65,'b','Matched weeks '+num(cfg.week_first)+'–'+num(cfg.week_last))
 g.title(83,65,'c','Gain by previous count   ·   '+num(p.weeks.iloc[2])+' weeks')
 a=g.ax(13,79,61,31);a.set_xticks(years,list(map(str,years)));a.set_ylabel('Gain (pp)')
 for j in range(2):
  d=season[season['sample'].isin([order[j],order[j+2]])]
  check(np.allclose(100*(d.day0-d.day3)/d.n,d.gain,atol=.001),'annual gain')
  g.sym(12+j*33,72,num(p.regions.iloc[j])+' states',[blue,plum][j],'oD'[j],outline=j)
  vertical(a,d.year+j*.05,d,'gain',j,True)
 sizes=['0','1–9','10–29','30–49','50+']
 d=get('c','size','stratum n '+ci('gain'),sample='later_seen').set_index('stratum').loc[sizes]
 check(d.n.sum()==p.n.iloc[2],'strata')
 a=g.ax(97,79,72,31);vertical(a,range(5),d,'gain',0);a.axhline(0,c=muted,lw=.55);a.set_ylabel('Gain (pp)')
 a.set_xticks(range(5),[x+'\nn='+num(n) for x,n in zip(sizes,d.n)])
 g.title(1,123,'d',str(years[1])+'–'+str(years[-1])[-2:]+' minus '+str(years[0])+', pp')
 d=get('d','period','term pp',sample='seen').set_index('term')
 steps=-d.loc[['opportunity','fraction','new_errors'],'pp'].values
 start,end=p.gain.iloc[[0,2]];check(np.isclose(start+steps.sum(),end,atol=.0001),'period')
 a=g.ax(13,129,155,24);a.set_ylabel('Gain (pp)');base=0
 raw=get.__self__.source
 pr=raw['primary'];terms=raw['period']
 def gain(key):return Decimal(pr.loc[(pr['sample']==key)&(pr.L.astype(int)==4),'gain'].item())
 terms=terms[terms['sample']=='seen'].set_index('term',verify_integrity=True)
 values=[gain('seen'),*[-Decimal(terms.at[t,'pp']) for t in ('opportunity','fraction','new_errors')],gain('later_seen')]
 levels=np.cumsum([0,start,*steps]);span=max(np.ptp(levels),1)
 a.set_ylim(min(levels),max(levels)+.33*span)
 for j,v in enumerate([start,*steps,end]):
  if j==4:base=0
  a.bar(j,v,bottom=base,color=ink if j in (0,4) else sea if v>0 else orange,width=.65)
  label=('+' if 0<j<4 and values[j]>=0 else '')+fixed(values[j],2)
  a.text(j,max(base,base+v)+span*.044,label,ha='center',va='bottom',fontsize=7,weight='bold')
  if j in (0,4):get.__self__.derived('d',label,'primary',order[0 if not j else 2]+' L=4','gain',str(values[j]))
  else:get.__self__.derived('d',label,'period','seen '+['opportunity','fraction','new_errors'][j-1],'−pp',str(-values[j]))
  base+=v
  if j<4:a.plot([j+.325,j+.675],[base]*2,c=muted,lw=.55,ls='--')
 a.set_xticks(range(5),[str(years[0]),'Initial false declines','Fraction corrected','New errors',str(years[1])+'–'+str(years[2])[-2:]])
 return g.f
def s9(get):
 g=Chart(get,151);r=primary(get,'fp0 fn0 correct_fp correct_fn new_fp new_fn fp3 fn3 day0 day3 n').loc[order[4]]
 d=get('bcde','allocation','sample initial all n random flag near random_fp random_fn flag_fp flag_fn near_fp near_fn '+ci('flag_all','flag_random','near_flag'),budget='observed',L=4).set_index('sample').loc[order[:6]];u=d.loc[order[4]]
 check(r.day0==r.fp0+r.fn0==u.initial and r.day3==r.fp3+r.fn3==u['all'] and r.n==u.n,'US errors')
 pair,=get('a','S30_paired','total_false total_misses corrected fixed_miss',stream='covid').itertuples()
 check((pair.total_false,pair.total_misses,pair.corrected,pair.fixed_miss)==(r.fp0,r.fn0,r.correct_fp+r.correct_fn,r.correct_fn),'US paired totals')
 g.title(1,3,'a','US COVID-19 error accounting');g.title(83,3,'b','US COVID-19 errors by rule')
 labels=['Day 0','Corrected','Persisting','New errors','Day 3']
 for x,h in zip([34,51,69],['False','Missed','Total']):g.t(x,11,h,ha='center',b=True)
 for j,(a,b) in enumerate([(r.fp0,r.fn0),(-r.correct_fp,-r.correct_fn),(r.fp0-r.correct_fp,r.fn0-r.correct_fn),(r.new_fp,r.new_fn),(r.fp3,r.fn3)]):
  y=18+j*8;g.t(2,y,labels[j],b=j in (0,4))
  for x,v in zip([34,51,69],[a,b,a+b]):g.t(x,y,('+' if j==3 else '')+num(v),ha='center',c=[ink,sea,ink,orange,ink][j],b=j in (0,4))
  get.__self__.derived('a',labels[j]+' '+num(a)+' / '+num(b)+' = '+num(a+b),'primary',order[4]+' L=4',['fp0 fn0','-correct_fp -correct_fn','fp0-correct_fp fn0-correct_fn','new_fp new_fn','fp3 fn3'][j],str((a,b)))
  if j in (1,3):g.line(2,y+4,76,y+4,ash)
 check(r.fp0-r.correct_fp+r.new_fp==r.fp3 and r.fn0-r.correct_fn+r.new_fn==r.fn3,'error reconciliation')
 g.sym(87,11,'False',sea);g.sym(103,11,'Missed',plum);g.t(171,11,'False / missed = total',ha='right',b=True)
 a=g.ax(105,14,30,40);rows(a,['No recheck','Random','Decline-first','Closest-first','All reports'])
 for j,k in enumerate(['initial','random','flag','near','all']):
  x,y=(r.fp0,r.fn0) if j==0 else (r.fp3,r.fn3) if j==4 else (u[k+'_fp'],u[k+'_fn'])
  check(np.isclose(x+y,u[k]),k)
  a.barh(j,x,color=sea,height=.5);a.barh(j,y,left=x,color=plum,hatch='///',ec=white,lw=0,height=.5)
  fmt=get.__self__.literal
  idx,=[idx for idx,t in get.__self__.source['allocation'].iterrows() if t['sample']==order[4] and t.budget=='observed' and int(t.L)==4]
  left=num(x)+' / '+num(y) if j in (0,4) else fmt('allocation',idx,k+'_fp')+' / '+fmt('allocation',idx,k+'_fn')
  g.t(172,18+j*8,left+' = '+fmt('allocation',idx,k),ha='right')
 a.xaxis.set_major_locator(MaxNLocator(3))
 axes=[]
 for j,(k,title) in enumerate(zip(['flag_all','flag_random','near_flag'],['Decline-first minus all reports','Decline-first minus random','Closest-first minus decline-first'])):
  x=23 if not j else 109;y=68+(j==2)*40
  g.title(x-4,y,'cde'[j],title);g.t(x+30,y+6,'Different workloads' if not j else 'Same slots',ha='center',b=True)
  a=g.ax(x,y+10,60,60 if not j else 23);rows(a,short)
  if j==1:a.tick_params(labelbottom=False)
  a.axvline(0,c=ink,lw=.6)
  for i,(_,w) in enumerate(d.iterrows()):point(a,i,w,k,0)
  axes.append(a)
 lim=max(abs(v) for a in axes for v in a.get_xlim())
 for a in axes:a.set_xlim(-lim,lim)
 g.t(90,148,'Error difference (pp)   ·   Negative favors the first rule, positive favors the second',ha='center')
 return g.f
rule_colors={'now':'#C8D3DD','day3':'#448AB7','day7':'#234C77','declines':'#5ABBAC','ratio0':'#F3C36B','ratio3':'#C86638','closest':'#8663AE'}
def s13(get):
    g=Chart(get,161)
    labels=['Day 0','Day 3','Day 7','Decline-first','Ratio 0','Ratio 3','Closest-first']
    cfg=get('abcd','parameters','benchmark_r benchmark_delay').iloc[0]
    frame=get('abcd','S24_maps','sample n miss_cost day_cost best includes_zero lo hi',menu='plus_closest',sample=order[2:6])
    components=get('abcd','S24_components','sample rule FP FN total_days',menu='plus_closest')
    for x,code,lab in zip([3,24,45,65,95,117,141],rule_colors,labels):g.sym(x,3,lab,rule_colors[code])
    for j,tag in enumerate(order[2:6]):
        x=14+86*(j%2);y=20+65*(j//2)
        panel=frame[frame['sample']==tag].sort_values(['day_cost','miss_cost'])
        grid=panel.pivot(index='day_cost',columns='miss_cost',values='best')
        check(grid.shape==(81,81) and grid.isin(rule_colors.keys()).all().all(),'cost grid')
        g.title(x-11,y-10,'abcd'[j],names[j+2]+'   ·   n = '+num(only(panel.n)))
        ref,=panel[np.isclose(panel.miss_cost,cfg.benchmark_r)&np.isclose(panel.day_cost,cfg.benchmark_delay)].itertuples()
        check(np.array_equal(((panel.lo<=1e-12)&(panel.hi>=-1e-12)).astype(int),panel.includes_zero),'interval flags')
        check((ref.lo<=1e-12 and ref.hi>=-1e-12)==bool(ref.includes_zero),'baseline interval')
        g.t(x,y-5,'At the diamond, the interval '+('includes' if ref.includes_zero else 'excludes')+' zero')
        ax=g.ax(x,y,70,46)
        codes=list(rule_colors)
        comp=components[components['sample']==tag].set_index('rule',verify_integrity=True)
        mat=comp.loc[codes,['FP','FN','total_days']].to_numpy()
        loss=np.c_[np.ones(len(panel)),panel.miss_cost,panel.day_cost]@mat.T
        check(np.allclose(loss[np.arange(len(panel)),[codes.index(k) for k in panel.best]],loss.min(axis=1),atol=.00001),'cost components')
        for i,rule in enumerate(codes):
            if any(np.array_equal(mat[i],other) for other in mat[:i]):continue
            pts=[(grid.columns[a],grid.index[b]) for a,b in [(0,0),(-1,0),(-1,-1),(0,-1)]]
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
        dots=panel.includes_zero.to_numpy().reshape(grid.shape)[::2,::2]
        yi,xi=np.where(dots);ax.scatter(grid.columns[xi*2],grid.index[yi*2],s=1,c=ink,alpha=.6,lw=0,zorder=2)
        ax.plot(ref.miss_cost,ref.day_cost,'D',ms=6,mfc='none',mec=ink,mew=1,zorder=5)
        # Pick label centres on the winning grid with maximal support inside a text-sized box.
        from scipy.ndimage import uniform_filter
        occupied=np.zeros(grid.shape,bool);occupied[35:46,34:47]=True
        for k in sorted(grid.stack().unique(),key=lambda k:(grid==k).values.sum()):
            lab=labels[codes.index(k)];w=int(2+len(lab)*.86)
            mask=(grid==k).values;score=uniform_filter(mask.astype(float),size=(10,w*2+1),mode='constant')
            score[~mask|occupied]=-1;score[:5]=-1;score[-5:]=-1;score[:,:w]=-1;score[:,-w:]=-1
            if score.max()<0:
                score=uniform_filter(mask.astype(float),size=(12,w*2+1),mode='constant')
                score[occupied]=-1;score[:5]=-1;score[-5:]=-1;score[:,:w]=-1;score[:,-w:]=-1
            iy,ix=np.unravel_index(score.argmax(),score.shape)
            check(score[iy,ix]>=0,'label space '+tag)
            occupied[max(0,iy-8):iy+9,max(0,ix-w-13):ix+w+14]=True
            if not mask[iy,ix]:
                yy,xx=np.where(mask)
                nearest=np.argmin((yy-iy)**2+(xx-ix)**2)
                ax.plot([grid.columns[ix],grid.columns[xx[nearest]]],[grid.index[iy],grid.index[yy[nearest]]],c=ink,lw=.55,zorder=3)
            ax.text(grid.columns[ix],grid.index[iy],lab,ha='center',va='center',fontsize=6.3,weight='bold',color=ink,zorder=4,bbox=dict(fc='white',ec='none',pad=.8))
        if j%2==0:ax.set_ylabel('Delay cost')
        counts=panel.best.value_counts()
        share=num(Decimal(int(counts.iloc[0]))*100/len(panel))+'%'
        g.t(2+j*43,158,'abcd'[j]+'   '+labels[codes.index(counts.index[0])]+'   '+share,b=True)
        get.__self__.derived('abcd'[j],share,'S24_maps.csv.gz',tag+' plus_closest','max count(best) / rows',str(counts.to_dict()))
    g.t(2,153,'Largest share of grid settings by panel',b=True)
    g.t(87,141,'Cost of a missed decline relative to a false decline (r)',ha='center')
    g.t(87,148,'Open diamond: r = '+num(cfg.benchmark_r)+', λ = '+fixed(cfg.benchmark_delay,2)+'    ·    Dots: interval includes zero    ·    Ratio: rolling adjustment by day',ha='center')
    return g.f
def s14(get):
 g=Chart(get,140)
 f=get('ab','models','sample day method fp fn errors n',sample=order[2:4])
 g.sym(3,3,'False decline',sea);g.sym(40,3,'Missed decline',plum);g.t(172,3,'Solid: day 0     /     Hatched: day 3',ha='right')
 for j in range(2):
  x=j*86;d=sub(f,j+2);n=only(d.n)
  g.title(x+1,11,'ab'[j],names[j+2]+'   ·   n = '+num(n))
  a=g.ax(x+22,17,60,41);rows(a,['Raw','Fixed ratio','Rolling ratio','Baseline','Delphi-RF']);a.grid(False);a.axvline(0,c=ink,lw=.5)
  maxval=100*max(d.fn.max(),d.fp.max())/n
  for h,k in enumerate(['raw','fixed','rolling','base','delphi']):
   for y,day in enumerate([0,3]):
    r,=d[(d.method==k)&(d.day==day)].itertuples()
    check(r.fp+r.fn==r.errors,'model errors')
    for sign,val,color in [(-1,r.fp,sea),(1,r.fn,plum)]:
     width=sign*100*val/n;pos=h+(y-.5)*.4
     a.barh(pos,width,height=.35,color=color,hatch='////' if y else '',ec=white,lw=0)
     if abs(width)>.23*maxval or (k=='delphi' and day==0 and sign==1):
      a.text(width*.55,pos,num(val),ha='center',va='center',fontsize=6.1,bbox=dict(fc='white',ec='none',pad=.2))
  a.xaxis.set_major_formatter(FuncFormatter(lambda x,_:num(abs(x))))
  a.set_xlabel('Errors per 100 state-weeks')
 z=get('c','S25_hub','method weeks n '+ci('risk'),subset='all').set_index('method').loc[['first','same_day','third','ensemble']]
 cfg=get('c','parameters','hub_start hub_end').iloc[0];n=len(pd.date_range(cfg.hub_start,cfg.hub_end,freq='W-SUN'))
 get.__self__.derived('c',num(n),'parameters','record=1','Sundays from hub_start through hub_end',str((cfg.hub_start,cfg.hub_end)))
 g.title(1,76,'c','Earlier German ensemble');g.t(4,83,cfg.hub_start+' to '+cfg.hub_end+'   ·   '+num(only(z.weeks))+' of '+num(n)+' Sundays')
 a=g.ax(13,92,65,34);a.bar(range(4),z.risk,color=ash,width=.63);vertical(a,range(4),z,'risk',0)
 a.set_xticks(range(4),['Day 0','Same day','Day 3','Ensemble']);a.set_ylabel('Disagreement (%)')
 g.title(88,76,'d','Day 3 rolling ratio minus raw counts');g.t(93,83,'Positive values: more errors')
 g.sym(95,89,'False decline',sea,'o');g.sym(135,89,'Missed decline',plum,'^')
 a=g.ax(119,94,50,32)
 d=get('d','S29_results','sample n fp_change fn_change',subset='matched',method='rolling',k=3).set_index('sample').loc[order[2:6]]
 rows(a,[v+'  '+num(n) for v,n in zip(short[2:],d.n)]);a.axvline(0,c=ink,lw=.6)
 for i,r in enumerate(d.itertuples()):
  for j,v in enumerate([r.fp_change,r.fn_change]):
   y=i+(j-.5)*.31;a.plot(100*v/r.n,y,'o^'[j],c=[sea,plum][j],ms=4)
 a.set_xlabel('Change (pp)')
 return g.f
def s15(get):
 g=Chart(get,120);r=primary(get,'day0_pct day3_pct n declines').iloc[2]
 kinds=['next_week','disjoint_week','adult_ICU_census'];leg=['Next week','Separate weeks','Adult intensive care']
 z=get('abc','S21_anchors','sample endpoint n agreement_0 agreement_3 always_negative_agree '+ci('agreement_change','ppv_change')).set_index(['sample','endpoint'],verify_integrity=True)
 g.title(1,3,'a','Agreement in later German development states')
 for x,lab,m,c in zip([80,104,128],['Day 0','Day 3','Always no decline'],'so^',[muted,blue,orange]):g.sym(x,9,lab,c,m,outline=m=='s')
 h=z.loc[order[2]].loc[kinds];vals=[(100-r.day0_pct,100-r.day3_pct,100*(1-r.declines/r.n),r.n)]+[(v.agreement_0,v.agreement_3,100*v.always_negative_agree/v.n,v.n) for v in h.itertuples()]
 get.__self__.derived('a',num(vals[0][2]),'primary','later_seen L=4','100 × (1 − declines / n)',str((r.declines,r.n)))
 for endpoint,v in h.iterrows():get.__self__.derived('a',num(100*v.always_negative_agree/v.n),'S21_anchors',order[2]+' '+endpoint,'100 × always_negative_agree / n',str((v.always_negative_agree,v.n)))
 a=g.ax(46,14,120,29);rows(a,[v+'   N = '+num(t[3]) for v,t in zip(['Mature reference']+leg,vals)])
 for i,t in enumerate(vals):
  a.plot(t[:2],[i,i],c=muted,lw=.8)
  for j,v in enumerate(t[:3]):a.plot(v,i,'so^'[j],c=[muted,blue,orange][j],mfc='white' if not j else [muted,blue,orange][j],ms=4)
 a.set_xlabel('Agreement (%)')
 for j,label in enumerate(leg):g.sym(28+43*j,59,label,[blue,plum,sea][j],'oDs'[j],outline=j==1)
 for j,k in enumerate(['agreement_change','ppv_change']):
  x=j*86;g.title(x+1,66,'bc'[j],['Agreement   ·   all eligible pairs','PPV   ·   declared declines at each reading'][j])
  a=g.ax(x+22,72,60,35);rows(a,short);a.axvline(0,c=ink,lw=.6,ls='--');a.set_xlabel('Day 3 minus day 0 (pp)')
  for i,s in enumerate(order[:6]):
   for l,kind in enumerate(kinds[:3 if i<4 else 2]):
    u=z.loc[(s,kind)];y=i+(l-1)*.235;c=[blue,plum,sea][l]
    a.plot([u[k+'_lo'],u[k+'_hi']],[y,y],c=c,lw=.75)
    a.plot(u[k],y,'oDs'[l],c=c,mfc='white' if l==1 else c,ms=3.3)
 return g.f
draw={int(n[1:]):f for n,f in list(globals().items()) if re.fullmatch('s[0-9]+',n)}
