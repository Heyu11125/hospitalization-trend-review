import re,sys,xml.etree.ElementTree as ET
from PIL import Image,ImageDraw
from pathlib import Path
def check(f):
 root=ET.parse(f+'.svg').getroot()
 W,H=map(float,root.get('viewBox').split()[2:])
 scale=5
 mask=Image.new('L',(int(W*scale)+1,int(H*scale)+1))
 draw=ImageDraw.Draw(mask)
 labels=[];errors=[]
 def pix(a):return tuple(round(x*scale) for x in a)
 for el in root.iter():
  tag=el.tag.split('}')[-1];s=el.get('style','')
  def val(k):return float(el.get(k,'0').removesuffix('px'))
  sw=re.search('stroke-width: ([.0-9]+)',s)
  l=max(1,round(scale*(float(sw[1]) if sw else 1)))
  if tag=='text':
   if not el.text or not el.text.strip():continue
   h=float(re.search('font-size: ([.0-9]+)',s)[1]);w=val('textLength')
   a=-w*{'middle':.5,'end':1}.get(el.get('text-anchor'),0)
   if el.get('transform'):
    x,y,r=map(float,re.findall(r'-?[0-9.]+',el.get('transform')))
    assert r==-90
    b=(x-h*.75,y-a-w,x+h*.21,y-a)
   else:
    x=val('x')+a;y=val('y')
    b=(x,y-h*.75,x+w,y+h*.21)
   labels.append((pix(b),el.text))
  if tag=='line':draw.line(pix(map(val,['x1','y1','x2','y2'])),255,l)
  if tag=='circle':
   x,y,r=map(val,['cx','cy','r'])
   # Step numbers sit inside solid circular backgrounds, not on the rim.
   badge=Path(f).name=="Fig2" and "fill: #355F71" in s and "stroke: none" in s and r>5
   draw.ellipse(pix((x-r,y-r,x+r,y+r)),None if badge or r>10 else 255,255,l)
  if tag in ['polygon','polyline']:
   a=pix(map(float,re.split('[, ]+',el.get('points').strip())))
   if tag=='polyline':draw.line(a,255,l)
   elif len(a)==6 or len(a)<=10 and max(max(a[::2])-min(a[::2]),max(a[1::2])-min(a[1::2]))<scale*21:draw.polygon(a,255)
   elif 'stroke: none' not in s:draw.line(a+a[:2],255,l)
 for b,t in labels:
  if min(b)<0 or b[2]>mask.width or b[3]>mask.height:errors.append((t,'outside',b))
  if mask.crop(b).getbbox():errors.append((t,'mark or label',b))
  draw.rectangle(b,128)
 return [Path(f).name+' '+str(e) for e in errors]
if __name__=='__main__':
 errors=sum([check(f) for f in sys.argv[2:]],[])
 Path(sys.argv[1]).write_text(''.join(x+'\n' for x in errors))
 if errors:sys.exit('layout.txt: '+str(len(errors))+' collisions')
