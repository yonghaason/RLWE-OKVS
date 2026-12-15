import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch, Circle
import sys
out=sys.argv[1]
H,B,W=4,6,3
GAP=0.55
BLUE='#22608f'; ORANGE='#c0621f'; EDGE='#5d6b7a'; GRID='#d5dade'; DIAG='#6f7c88'; WIN='#e3ecf5'; TXT='#333333'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7})
def bx(g): return g*(H+GAP)
totw=bx(B-1)+H
YTOP,YBOT=3.6,-27.6
fig=plt.figure(figsize=(3.4,3.4*(YTOP-YBOT)/(totw+1.9)))
ax=fig.add_axes([0,0,1,1]); ax.set_xlim(-1.6,totw+0.3); ax.set_ylim(YBOT,YTOP); ax.set_aspect('equal'); ax.axis('off')
def layer(y0,window,rows):
    # rows: (row r, slot s, start block g, colour), 0-indexed
    if window:
        a,b=window
        ax.add_patch(Rectangle((bx(a)-GAP/2,y0-H),bx(b)+H+GAP/2-(bx(a)-GAP/2),H,fc=WIN,ec='none',zorder=0))
    for g in range(B):
        x=bx(g)
        for k in range(1,H):
            ax.plot([x+k,x+k],[y0,y0-H],color=GRID,lw=0.5,zorder=1); ax.plot([x,x+H],[y0-k,y0-k],color=GRID,lw=0.5,zorder=1)
        ax.add_patch(Rectangle((x,y0-H),H,H,fc='none',ec=EDGE,lw=0.8,zorder=2))
        ax.plot([x,x+H],[y0,y0-H],color=DIAG,lw=0.6,ls=(0,(2,2)),zorder=2)
    for r in range(H): ax.text(-0.45,y0-r-0.5,str(r+1),ha='right',va='center',color=TXT)
    for r,s,g0,col in rows:
        for g in range(g0,g0+W):
            cx,cy=bx(g)+s+0.5,y0-r-0.5
            if s==r: ax.plot(cx,cy,marker='o',ms=4.2,color=col,mec='none',zorder=4)
            else:
                ax.plot(cx,cy,marker='s',ms=4.0,color=col,mec='none',zorder=4)
                ax.add_patch(FancyArrowPatch((bx(g)+r+0.5,cy),(cx-0.42,cy),arrowstyle='-|>',mutation_scale=4,lw=0.7,color=col,zorder=3,shrinkA=0,shrinkB=0))
def bracket(x0,x1,y,up,label):
    t=0.35 if up else -0.35
    ax.plot([x0,x0,x1,x1],[y-t,y,y,y-t],color=TXT,lw=0.6)
    ax.text((x0+x1)/2,y+(0.3 if up else -0.3),label,ha='center',va='bottom' if up else 'top',color=TXT)
def title(y,s): ax.text(-1.5,y,s,ha='left',va='center',color=TXT,fontweight='bold')
# ---------- (a) windowed layer
ya=0
title(ya+3.0,'(a) Windowed layer')
bracket(bx(0),bx(2)+H,ya+0.55,True,'window of $\\zeta=3$ blocks')
layer(ya,(0,2),[(0,0,0,BLUE),(1,1,2,BLUE),(3,3,1,BLUE)])
bracket(bx(0),bx(4)+H,ya-H-0.5,False,'$w+\\zeta-1=5$ input blocks')
# ---------- (b) remaining rows per slot, before and after moving
yt=-7.9
title(yt,'(b) Remaining rows of each slot')
BW,BG,R=1.7,0.45,0.5
yb0=yt-5.0                                   # floor of the bins
def bins(x0,loads,cap_label):
    for k,balls in enumerate(loads):
        x=x0+k*(BW+BG)
        ax.plot([x,x,x+BW,x+BW],[yb0+3.35,yb0,yb0,yb0+3.35],color=EDGE,lw=0.8)
        ax.text(x+BW/2,yb0-0.3,str(k+1),ha='center',va='top',color=TXT)
        for lev,col in enumerate(balls):
            ax.add_patch(Circle((x+BW/2,yb0+0.55+lev*1.05),R,fc=col,ec='none',zorder=4))
    xe=x0+len(loads)*(BW+BG)-BG
    ax.text((x0+xe)/2,yb0-1.55,cap_label,ha='center',va='top',color=TXT)
    return xe
def cx(x0,k): return x0+k*(BW+BG)+BW/2
xl=1.2
xe=bins(xl,[[BLUE],[],[],[ORANGE,ORANGE,ORANGE]],'3 overflow layers')
xr=xe+6.2
xe2=bins(xr,[[BLUE],[ORANGE],[ORANGE],[ORANGE]],'1 overflow layer')
ax.text(xl-0.35,yb0-0.3,'slot',ha='right',va='top',color=TXT)
# moves inside the left picture
for lev,k in ((1,2),(2,1)):
    ax.add_patch(FancyArrowPatch((cx(xl,3)-R-0.05,yb0+0.55+lev*1.05),(cx(xl,k),yb0+0.55+0.55),connectionstyle='arc3,rad=0.28',arrowstyle='-|>',mutation_scale=5,lw=0.7,color=ORANGE,zorder=5))
ax.add_patch(FancyArrowPatch((xe+1.3,yb0+1.6),(xr-1.3,yb0+1.6),arrowstyle='-|>',mutation_scale=7,lw=0.9,color=TXT))
ax.text((xe+xr)/2,yb0+2.1,'move',ha='center',va='bottom',color=TXT)
# ---------- (c) overflow layer
yc=yb0-4.6
title(yc+0.95,'(c) Overflow layer')
layer(yc,None,[(0,0,3,BLUE),(1,3,0,ORANGE),(2,3,1,ORANGE),(3,3,3,ORANGE)])
for g in range(B): ax.text(bx(g)+H/2,yc-H-0.45,'Block %d'%(g+1),ha='center',va='top',color=TXT)
# ---------- legend
yl=yc-H-2.55
ax.plot([-1.3,0.1],[yl,yl],color=DIAG,lw=0.6,ls=(0,(2,2))); ax.text(0.45,yl,'main diagonal',va='center',color=TXT)
ax.plot(11.2,yl,marker='o',ms=4.2,color=BLUE,mec='none'); ax.plot(12.2,yl,marker='o',ms=4.2,color=ORANGE,mec='none'); ax.text(12.95,yl,'entry on a main diagonal',va='center',color=TXT)
yl2=yl-1.45
ax.add_patch(Rectangle((-1.3,yl2-0.45),1.4,0.9,fc=WIN,ec='none')); ax.text(0.45,yl2,'window',va='center',color=TXT)
ax.plot(12.2,yl2,marker='s',ms=4.0,color=ORANGE,mec='none'); ax.text(12.95,yl2,'entry of a moved row',va='center',color=TXT)
fig.savefig(out)
