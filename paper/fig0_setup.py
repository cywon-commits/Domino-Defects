# Fig. 1: the setting. A removed cell forces one defect of the opposite colour, which is free to move.
# (a) a tiling of the 4x4 board minus a1; (b) number of tilings with the defect on each white cell;
# (c),(d) the same for the Aztec diamond of order 4 minus its (black) west tip.
import os
from functools import lru_cache
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyBboxPatch, Circle
plt.rcParams.update({'font.family':'serif','font.size':8,'axes.titlesize':8,'mathtext.fontset':'cm'})
HERE=os.path.dirname(os.path.abspath(__file__))
BLACK='#a9b4bf'; WHITE='#f6f3ea'; RED='#c0562b'; EDGE='#22313f'

def tilings(cells):
    """all domino tilings of a set of (x,y) cells (small regions only)"""
    out=[]
    def rec(rem,acc):
        if not rem: out.append(list(acc)); return
        c=min(rem,key=lambda p:(p[1],p[0])); x,y=c
        for n in ((x+1,y),(x,y+1)):
            if n in rem: acc.append((c,n)); rec(rem-{c,n},acc); acc.pop()
    rec(frozenset(cells),[]); return out
def count(cells):
    @lru_cache(None)
    def f(rem):
        if not rem: return 1
        c=min(rem,key=lambda p:(p[1],p[0])); x,y=c
        return sum(f(rem-{c,n}) for n in ((x+1,y),(x,y+1)) if n in rem)
    return f(frozenset(cells))
black=lambda c:(c[0]+c[1])%2==0

def board(ax,cells,removed,defect=None,tiling=None,counts=None):
    for c in cells:
        ax.add_patch(Rectangle(c,1,1,fc=BLACK if black(c) else WHITE,ec='none'))
    x,y=removed
    ax.add_patch(Rectangle(removed,1,1,fc='white',ec=RED,lw=0.8,hatch='xxxx',zorder=3))
    if tiling:
        for a,b in tiling:
            x0,y0=min(a[0],b[0]),min(a[1],b[1]); w=abs(a[0]-b[0])+1; h=abs(a[1]-b[1])+1
            ax.add_patch(FancyBboxPatch((x0+0.12,y0+0.12),w-0.24,h-0.24,boxstyle='round,pad=0,rounding_size=0.18',
                                        fc='white',ec=EDGE,lw=0.7,zorder=4))
    if defect is not None:
        ax.add_patch(Circle((defect[0]+0.5,defect[1]+0.5),0.22,fc=RED,ec='none',zorder=5))
    if counts:
        for c,v in counts.items():
            ax.text(c[0]+0.5,c[1]+0.5,str(v),ha='center',va='center',fontsize=6.2 if v<1000 else 5.4,zorder=6)
    xs=[c[0] for c in cells]; ys=[c[1] for c in cells]
    ax.set_xlim(min(xs)-0.3,max(xs)+1.3); ax.set_ylim(min(ys)-0.3,max(ys)+1.3); ax.set_aspect('equal'); ax.axis('off')

def setup(cells,removed):
    base=set(cells)-{removed}
    whites=[c for c in base if black(c)!=black(removed)]
    return base,{c:count(base-{c}) for c in whites}

sq=[(x,y) for x in range(4) for y in range(4)]
n=4; az=[(x,y) for x in range(2*n) for y in range(2*n) if abs(x-n+0.5)+abs(y-n+0.5)<=n]
tip=(0,n); assert black(tip) and tip in az

fig,axs=plt.subplots(1,4,figsize=(7.0,2.1),gridspec_kw={'width_ratios':[1,1,1.6,1.6]})
base,W=setup(sq,(0,0)); d=(2,3)
t=tilings(base-{d})[0]
board(axs[0],sq,(0,0),defect=d,tiling=t); axs[0].set_title('(a) one tiling, $4\\times4$')
board(axs[1],sq,(0,0),counts=W); axs[1].set_title('(b) tilings per defect cell')
baseA,WA=setup(az,tip)
dA=max(WA,key=lambda c:(c[0]-c[1]))   # a defect far from the tip, on the opposite side
tA=tilings(baseA-{dA})[len(tilings(baseA-{dA}))//2]
board(axs[2],az,tip,defect=dA,tiling=tA); axs[2].set_title('(c) one tiling, Aztec $n=4$')
board(axs[3],az,tip,counts=WA); axs[3].set_title('(d) tilings per defect cell')
fig.subplots_adjust(left=0.01,right=0.99,top=0.86,bottom=0.02,wspace=0.06)
fig.canvas.draw()
for ax in axs:   # common title height
    t=ax.title.get_text(); ax.set_title('')
    b=ax.get_position(); fig.text((b.x0+b.x1)/2,0.93,t,ha='center',va='center',fontsize=8)
fig.savefig(os.path.join(HERE,'figs','fig0_setup.pdf'))
fig.savefig(os.path.join(HERE,'..','..','fig0_preview.png'),dpi=200)
print('chess total',sum(W.values()),'aztec total',sum(WA.values()),'defect',dA)
