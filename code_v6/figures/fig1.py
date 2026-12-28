from v53_style import *
def draw(get):
 g=Chart(get,119)
 r,=get('ab','panel','week_end first_release X0 Z0 X3 Z3 XR ZR',region='03',week_end='2025-01-19').itertuples()
 end=pd.Timestamp(r.week_end);start=pd.Timestamp(r.first_release);day=pd.Timedelta(days=1)
 def date(v,fmt,field='week_end'):
  s=v.strftime(fmt).lstrip('0')
  get.__self__.derived('a',s,'panel','region=03 week_end='+r.week_end,field,getattr(r,field))
  return s
 g.title(1,2.7,'a','Two fixed weeks in Lower Saxony')
 g.title(97,2.7,'b','A change on either side of the threshold')
 a=g.ax(1,6,92,50);a.axis('off');a.set(xlim=(-15,42),ylim=(-.5,6))
 a.hlines(3,-14,40,color=muted,lw=.5)
 for j,(week,col) in enumerate([('Previous week',plum),('Current week',sea)]):
  v=end-7*(1-j)*day;left=(v-end).days-6.5;y=4.2+(1-j)*.92
  for k in range(7):a.add_patch(Rectangle((left+k,3.12),.92,.48,fc=col))
  label_x=left+(4.6 if j else 7.2)
  a.plot([left+3.4,left+3.4,label_x-.4],[3.6,y,y],color=col,lw=.6)
  a.text(label_x,y,week+'   '+date(v-6*day,'%d')+'–'+date(v,'%d %b %Y'),va='center',color=col,weight='bold')
  y=4.2+j*.92  # Reference labels keep their original order.
  x=(v+40*day-end).days
  a.vlines(x,3,y-.24,color=col,lw=.6);a.plot(x,3,'s',color=col)
  a.text(x-.4,y,week+'\n'+date(v+40*day,'%d %b %Y'),va='center',ha='right',color=col,weight='bold',linespacing=1)
 for k in (0,3):
  x=(start-end).days+k
  a.plot(x,3,'o',color=ink);a.vlines(x,2.48,3,color=ink,lw=.6)
  a.text(x,2.24,date(start+k*day,'%d %b','first_release')+f' · Day {k}',ha='left' if k else 'right',weight='bold',va='center')
 prior=(end-7*day+40*day-end).days;current=(end+40*day-end).days
 a.plot([prior,prior,current,current],[2.8,2.56,2.56,2.8],c=muted,lw=.6)
 a.text(36.5,2,'40 days each',ha='center')
 a.text(-14,.42,'Current / previous')
 for x,t,u,v in [(10,'Day 0',r.X0,r.Z0),(22,'Day 3',r.X3,r.Z3),(36,'Reference',r.XR,r.ZR)]:
  a.text(x,.92,t,ha='center');a.text(x,.18,num(u)+' / '+num(v),ha='center',weight='bold')
 b=g.ax(110,9,61,37)
 xx=np.array([r.Z0,r.Z3,r.ZR]);yy=np.array([r.X3,r.X3,r.XR])
 pad=max(np.ptp(xx),1)*.24;z=np.array([min(xx)-pad,max(xx)+pad])
 lim=np.r_[yy,.9*z];pad=max(np.ptp(lim),1)*.26
 b.set(xlim=z,ylim=(min(lim)-pad,max(lim)+pad),xlabel='Previous week count',ylabel='Current week count')
 b.fill_between(z,.9*z,min(lim)-pad,color=sea,alpha=.11);b.plot(z,.9*z,'--',c=sea)
 b.add_patch(FancyArrowPatch((r.Z0,r.X3),(r.Z3,r.X3),arrowstyle='-|>',mutation_scale=7,shrinkA=2,shrinkB=2,lw=.8,color=ink))
 for j,(x,y) in enumerate(zip(xx,yy)):b.plot(x,y,'ooD'[j],mec=[plum,ink,sea][j],mfc=[white,ink,sea][j],ms=[6,4.5,3.8][j])
 for x,y,s in [(.04,.94,'No decline'),(.96,.06,'Decline')]:b.text(x,y,s,transform=b.transAxes,ha='left' if x<.5 else 'right',va='center',weight='bold')
 for i,(s,fx,fy) in enumerate([('Current only\n(hypothetical)',.18,.61),('Both',.46,.11),('Reference',.82,.92)]):
  b.annotate(s,(xx[i],yy[i]),xytext=(fx,fy),textcoords='axes fraction',ha='center',va='center',arrowprops=dict(arrowstyle='-',color=muted,lw=.5))
 x=z[0]+.73*np.ptp(z)
 b.annotate('X = 0.9Z',(x,.9*x),xytext=(0,-13),textcoords='offset points',ha='center',color=sea)
 g.title(1,61,'c','Disagreement after the first complete release')
 g.sym(103,61,'Daily estimate',ink,'o');g.sym(134,61,'95% block interval',ash)
 daily=get('c','daily','k risk risk_lo risk_hi');axes=[]
 for i in range(6):
  x=13+26.8*i;g.t(x+12,69,names[i].replace(', ',',\n').replace('Swiss ','Swiss\n'),b=True,ha='center')
  a=g.ax(x,75,24,33);axes.append(a);u=sub(daily,i).sort_values('k')
  a.grid(axis='y',color=ash,lw=.4);a.axvline(3,c=muted,ls='--',lw=.55)
  a.fill_between(u.k,u.risk_lo,u.risk_hi,color=ash);a.plot(u.k,u.risk,'o-',c=ink,ms=2.4)
  z=u.k.isin([0,3]);a.plot(u.k[z],u.risk[z],'o',c=ink,ms=5,mec=white,mew=.35)
  a.set_xticks([0,1,3,5,7])
  if i:a.tick_params(left=False,labelleft=False);a.spines.left.set_visible(False)
  else:a.set_ylabel('Disagreement (%)')
 shared(axes,True);g.t(92,116.5,'Days since first complete reading',ha='center')
 return g.f
