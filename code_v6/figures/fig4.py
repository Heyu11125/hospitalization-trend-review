from v53_style import *
def draw(get):
 g=Chart(get,142)
 for i,s in enumerate(order):
  p=chr(97+i);x=6+55.5*(i%3);y=3+45*(i//3)
  g.title(x,y,p,names[i]);a=g.ax(x+8,y+5,46,31)
  d=get(p,'plot_quota_curves','budget error_pct',sample=s)
  for v in q:a.axvline(v,c=ash,lw=.75)
  for k in 'RDPC':
   r=d[d.rule==k].sort_values('budget')
   assert r.budget.tolist()==list(range(0,101,5))
   curve(a,r.budget,r.error_pct,k)
  a.set_xticks([0,*q,100]);a.yaxis.set_major_locator(MaxNLocator(4))
 g.t(2.5,68,'Disagreement (%)',rotation=90,ha='center')
 g.t(88,139,'Quota (% of reports)',ha='center')
 for j,k in enumerate('RDPC'):rulekey(g,67,99+j*8,k)
 return g.f
