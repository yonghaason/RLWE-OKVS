import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle
import sys
out=sys.argv[1]
GRAY='#8a97a3'; ORANGE='#c0621f'; PURPLE='#6b4c9a'; EDGE='#5d6b7a'; TXT='#333333'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':7})
BW,BG,R,STEP=1.25,0.22,0.47,1.02
NB=8; CAP=2
W=NB*(BW+BG)-BG
XL=1.6; XR=XL+W+3.3; XMAX=XR+W+0.3
YB=0.0; YTOP=6.3; YBOT=-2.75
fig=plt.figure(figsize=(3.4,3.4*(YTOP-YBOT)/(XMAX+0.2)))
ax=fig.add_axes([0,0,1,1]); ax.set_xlim(-0.2,XMAX); ax.set_ylim(YBOT,YTOP); ax.set_aspect('equal'); ax.axis('off')
def cx(x0,k): return x0+k*(BW+BG)+BW/2
def cy(lev): return YB+0.56+lev*STEP
def bins(x0,loads,label,head):
    for k,balls in enumerate(loads):
        x=x0+k*(BW+BG)
        ax.plot([x,x,x+BW,x+BW],[YB+4.45,YB,YB,YB+4.45],color=EDGE,lw=0.7)
        ax.text(x+BW/2,YB-0.3,str(k+1),ha='center',va='top',color=TXT)
        for lev,col in enumerate(balls): ax.add_patch(Circle((cx(x0,k),cy(lev)),R,fc=col,ec='none',zorder=4))
    ax.plot([x0-0.25,x0+W+0.25],[YB+CAP*STEP+0.08]*2,color=TXT,lw=0.6,ls=(0,(3,2)),zorder=5)
    ax.text(x0+W/2,YB-1.5,label,ha='center',va='top',color=TXT)
    ax.text(x0+W/2,YB+5.0,head,ha='center',va='bottom',color=TXT,fontweight='bold')
G,O,P=GRAY,ORANGE,PURPLE
bins(XL,[[G],[],[O,O,O,O],[G],[],[P,P,P],[G],[]],'4 overflow layers','Before moving')
bins(XR,[[G],[O,O],[O,O],[G],[P],[P,P],[G],[]],'2 overflow layers','After moving')
ax.text(XL-0.3,YB-0.3,'slot',ha='right',va='top',color=TXT)
for (k0,lev,k1,lev1,col) in ((2,2,1,0,O),(2,3,1,1,O),(5,2,4,0,P)):
    ax.add_patch(FancyArrowPatch((cx(XL,k0)-R,cy(lev)),(cx(XL,k1)+0.1,cy(lev1)+0.35),connectionstyle='arc3,rad=0.3',arrowstyle='-|>',mutation_scale=4.5,lw=0.7,color=col,zorder=6))
ax.add_patch(FancyArrowPatch((XL+W+0.75,YB+2.2),(XR-0.75,YB+2.2),arrowstyle='-|>',mutation_scale=7,lw=0.9,color=TXT))
fig.savefig(out)
