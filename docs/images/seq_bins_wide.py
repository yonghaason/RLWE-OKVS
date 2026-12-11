import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle, Rectangle
import sys
out=sys.argv[1]
BALL='#c9d3dc'; BEDGE='#5d6b7a'; EDGE='#5d6b7a'; TXT='#333333'; ST1='#e9edf1'; ST2='#f6f8fa'; OVF='#f6dcc4'; ACC='#b5581a'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7})
H,B=4,6
# n = 12 rows: (starting block g, slot tau); starting position = g*H + tau
rows=[(0,0),(1,0),(4,0),(2,1),(5,1),(0,2),(3,2),(3,2),(3,2),(5,2),(1,3),(4,3)]
BW,BG,R,STEP=1.5,0.25,0.5,1.12
PW=H*(BW+BG)-BG; SPAN=4.6
NW,NGI,NGB=0.62,0.08,0.45; BLW=H*NW+(H-1)*NGI; PWA=B*BLW+(B-1)*NGB
GAPP=2.2; NL=6
XA=2.6; XB=XA+PWA+GAPP+1.6; XC=XB+PW+SPAN+GAPP; XD=XC+PW+SPAN+GAPP; XMAX=XD+PW+SPAN+0.2
YB=0.0; HB=NL*STEP+0.25; YTOP=HB+4.7; YBOT=-3.5
fig=plt.figure(figsize=(7.0,7.0*(YTOP-YBOT)/XMAX))
ax=fig.add_axes([0,0,1,1]); ax.set_xlim(0,XMAX); ax.set_ylim(YBOT,YTOP); ax.set_aspect('equal'); ax.axis('off')
def cx(x0,k): return x0+k*(BW+BG)+BW/2
def cy(lev): return YB+0.62+lev*STEP
def frame(x0):
    for k in range(H):
        x=x0+k*(BW+BG); ax.plot([x,x,x+BW,x+BW],[YB+HB,YB,YB,YB+HB],color=EDGE,lw=0.6,zorder=3)
        ax.text(x+BW/2,YB-0.3,str(k),ha='center',va='top',color=TXT,fontsize=6)
def ball(x,y,g=None,ghost=False):
    if ghost: ax.add_patch(Circle((x,y),R*0.93,fc='white',ec=EDGE,lw=0.6,ls=(0,(1.5,1.2)),zorder=4)); return
    ax.add_patch(Circle((x,y),R,fc=BALL,ec=BEDGE,lw=0.5,zorder=4))
    if g is not None: ax.text(x,y-0.03,str(g),ha='center',va='center',color=TXT,fontsize=6,zorder=5)
def head(x0,w,title,sub):
    ax.text(x0+w/2,YB+HB+1.75,title,ha='center',va='center',color=TXT,fontweight='bold')
    ax.text(x0+w/2,YB-1.45,sub,ha='center',va='top',color=TXT)
def stripe(x0,lev,col=None):
    ax.add_patch(Rectangle((x0-0.25,cy(lev)-STEP/2),PW+0.5,STEP,fc=(col if col else (ST1 if lev%2==0 else ST2)),ec='none',zorder=1))
CW,CH=0.58,0.5
def span(x0,lev,blocks):
    for g in range(B):
        ax.add_patch(Rectangle((x0+PW+0.6+g*CW,cy(lev)-CH/2),CW,CH,fc=('#6f7d8a' if g in blocks else 'white'),ec=EDGE,lw=0.4,zorder=3))
def barhead(x0):
    ax.text(x0+PW+0.6+B*CW/2,YB+HB+0.05,'blocks',ha='center',va='bottom',color=TXT,fontsize=6)
    for g in range(B): ax.text(x0+PW+0.6+g*CW+CW/2,YB-0.3,str(g),ha='center',va='top',color=TXT,fontsize=5)
def panel(x0,layers,title,sub,ovf=None):
    # layers: list of (label, {slot: block})
    for lev,(lab,cells) in enumerate(layers):
        stripe(x0,lev,OVF if lev==ovf else None); span(x0,lev,lab)
        for s,g in cells.items(): ball(cx(x0,s),cy(lev),g)
    frame(x0); barhead(x0); head(x0,PW,title,sub)
def rng(cells):
    return set(range(min(cells.values()),max(cells.values())+1))
# ---------------- the instance
pos=sorted(g*H+t for g,t in rows)
ax.text(XA-2.3,YB+HB+3.6,'Starting positions of the $n=12$ rows ($m=24$, $H=4$):  '+', '.join(map(str,pos)),ha='left',va='center',color=TXT)
# ---------------- (a) naive: m bins
SA=0.62
for lev in range(3): ax.add_patch(Rectangle((XA-0.2,YB+0.38+lev*SA-SA/2),PWA+0.4,SA,fc=(ST1 if lev%2==0 else ST2),ec='none',zorder=1))
cnt={}
for g in range(B):
    for t in range(H):
        x=XA+g*(BLW+NGB)+t*(NW+NGI)
        ax.plot([x,x,x+NW,x+NW],[YB+HB,YB,YB,YB+HB],color='#9aa5b0',lw=0.35,zorder=3)
    ax.text(XA+g*(BLW+NGB)+BLW/2,YB-0.3,str(g),ha='center',va='top',color=TXT,fontsize=6)
for g,t in rows:
    k=cnt.get((g,t),0); cnt[(g,t)]=k+1
    ax.add_patch(Circle((XA+g*(BLW+NGB)+t*(NW+NGI)+NW/2,YB+0.38+k*SA),0.26,fc=BALL,ec=BEDGE,lw=0.4,zorder=4))
ax.text(XA-0.35,YB-0.3,'block',ha='right',va='top',color=TXT,fontsize=6)
head(XA,PWA,'(a) Naive: $m$ bins','3 matrices of size $m\\times m$')
# ---------------- (b) Idea 1: fold into H bins, stack
stacks={t:sorted(g for g,tt in rows if tt==t) for t in range(H)}
Lb=[]
for lev in range(max(len(v) for v in stacks.values())):
    cells={t:stacks[t][lev] for t in range(H) if lev<len(stacks[t])}
    Lb.append((rng(cells),cells))
panel(XB,Lb,'(b) Idea 1: $H$ bins','5 layers')
ax.text(XB-0.35,YB-0.3,'slot',ha='right',va='top',color=TXT,fontsize=6)
# ---------------- (c) Idea 2: every layer has a window of 2 blocks
Lc=[({0,1},{0:0,2:0,3:1}),({1,2},{0:1,1:2}),({2,3},{2:3}),({3,4},{2:3,0:4,3:4}),({3,4},{2:3}),({4,5},{1:5,2:5})]
panel(XC,Lc,'(c) Idea 2: windows','6 layers')
# ---------------- (d) Idea 3: windowed layers and an overflow layer
Ld=[({0,1},{0:0,2:0,3:1}),({2,3},{1:2,2:3}),({4,5},{0:4,1:5,2:5,3:4}),(set(range(B)),{0:1,1:3,2:3})]
panel(XD,Ld,'(d) Idea 3: two tiers','3 windowed layers, 1 overflow layer',ovf=3)
ball(cx(XD,2),cy(4),ghost=True)
ax.add_patch(FancyArrowPatch((cx(XD,2)-R,cy(4)),(cx(XD,1),cy(3)+R+0.05),connectionstyle='arc3,rad=0.3',arrowstyle='-|>',mutation_scale=5,lw=0.8,color=ACC,zorder=6))
# sanity: every panel holds the same multiset of (block, slot)
for L in (Lb,Lc): assert sorted((g,s) for _,c in L for s,g in c.items())==sorted(rows)
got=sorted((g,s) for _,c in Ld for s,g in c.items()); got.remove((3,1)); got.append((3,2))   # the moved ball belongs to slot 2
assert sorted(got)==sorted(rows)
for L in (Lb,Lc,Ld):
    for blocks,c in L: assert set(c.values())<=blocks
fig.savefig(out)
