"""Render the manuscript's composition map from the two archived rankings."""
import argparse
import csv
from functools import lru_cache
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("output", type=Path)
parser.add_argument("--font", default="DejaVuSans.ttf", help="Path to a TrueType font")
args = parser.parse_args()
o = Path(__file__).resolve().parents[1] / "study/results"

@lru_cache(None)
def font(size):
    return ImageFont.truetype(args.font, size)

im=Image.new('RGB',(1740,760),'white'); draw=ImageDraw.Draw(im)
def text(x,y,s,size=28,anc='mm'): draw.text((x,y),s,font=font(size),anchor=anc,fill='#182e36')
def data(folder):return list(csv.DictReader((o/folder/'ranking.csv').open()))
def color(v):
 stops=[(0.60,(61,34,98)),(.70,(51,94,141)),(.76,(32,146,140)),(.79,(76,184,111)),(.81,(170,213,65)),(.825,(249,226,75))]
 if v<=stops[0][0]:return stops[0][1]
 for (a,c),(b,e) in zip(stops,stops[1:]):
  if v<=b:return tuple(round(i+(j-i)*(v-a)/(b-a)) for i,j in zip(c,e))
 return stops[-1][1]
def dot(x,y,r,col):
 draw.ellipse((x-r,y-r,x+r,y+r),fill=col,outline='#324957',width=1)
def xy(b,c):return 55+(b+c/2)*6.92,649-c*5.993
draw.polygon([xy(0,0),xy(100,0),xy(0,100)],outline='#45545a',width=3)
for t in range(20,100,20):
 for a,b in [((t,0),(t,100-t)),((0,t),(100-t,t)),((100-t,0),(0,100-t))]:draw.line([xy(*a),xy(*b)],fill='#cbd1d3',width=2)
 x,y=xy(t,0);text(x,y+21,str(100-t),21)
 x,y=xy(0,t);text(x-26,y,str(t),21)
 x,y=xy(t,100-t);text(x+24,y,str(t),21)
for q in data('refined261'):dot(*xy(float(q['medium_pct']),float(q['fine_pct'])),4.5,color(float(q['mean'])))
text(63,700,'3500 nm',27);text(732,700,'600 nm',27);text(396,24,'100 nm',27)
text(60,40,'a',37)
def xy2(b,c):return 933+(b-15)*44,607-(c-6)*32
for t in range(16,31,2):
 x,y=xy2(t,6);draw.line([(x,95),(x,607)],fill='#d8dddf',width=2);text(x,635,str(t),23)
for t in range(6,23,2):
 x,y=xy2(15,t);draw.line([(x,y),(1637,y)],fill='#d8dddf',width=2);text(x-28,y,str(t),23)
text(1260,54,'Fine fraction (wt.%)',28);text(1280,691,'Medium fraction (wt.%)',28);text(870,39,'b',37)
for q in data('local145'):dot(*xy2(float(q['medium_pct']),float(q['fine_pct'])),7,color(float(q['mean'])))
for b,c,lab,ox,oy in [(24,16,'60/24/16',47,-61),(24,9,'67/24/9',54,49)]:
 x,y=xy2(b,c);draw.ellipse((x-11,y-11,x+11,y+11),outline='#101010',width=3)
 draw.line([(x+7,y+(8 if oy>0 else -8)),(x+ox,y+oy)],fill='black',width=2);text(x+ox+3,y+oy,lab,23,'lm')
text(394,740,'Composition (wt.%)',25)
# common calibrated colour scale
bar=Image.new('RGB',(1740,100),'white');db=ImageDraw.Draw(bar)
db.text((130,29),'Mean packing fraction (%)',font=font(27),fill='black')
for x in range(770):
 db.line([(625+x,22),(625+x,45)],fill=color(.60+.225*x/769))
for v in [60,65,70,75,80,82.5]:
 x=625+(v-60)/22.5*769;db.text((x,62),str(v),font=font(21),anchor='mm',fill='black')
out=Image.new('RGB',(1740,860),'white');out.paste(im);out.paste(bar,(0,760));out.save(args.output)
