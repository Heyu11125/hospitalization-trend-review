import sys,pymupdf as pdf
from PIL import Image
f=sys.argv[1]
Image.open(f+'.png').convert('L').save(f+'_gray.png',dpi=(600,600),compress_level=2)
d=pdf.open(f+'.pdf')
assert len(d)==1 and d[0].get_text()
for font in d[0].get_fonts():
 assert d.extract_font(font[0])[3],font
