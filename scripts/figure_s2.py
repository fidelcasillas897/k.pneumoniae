"""Python 3.10+. Install: python -m pip install matplotlib numpy
Run: python scripts/figure_s2.py
Inputs are read from data. Output is written to generated. Uses the existing MFE heights in Table S3b.
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parents[1]
output=root/"generated"
output.mkdir(exist_ok=True)
def rows(file):
    with (root/"data"/file).open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))
table=rows("S3b_profiles.csv")
def profile(key):
    s=sorted((int(r["position_nt"]),float(r["mfe_height"])) for r in table if r["variant_47"]==key)
    assert [i for i,h in s]==list(range(1,len(s)+1))
    return np.array([h for i,h in s])
a,b=profile("A01"),profile("A02")
n,m=len(a),len(b)
assert (n,m)==(132,139)
ref=next(r for r in rows("S4_comparisons.csv") if (r["variant_a"],r["variant_b"])==("A01","A02"))
assert (ref["context_a"],ref["context_b"])==("Tyr","Ser")
# Common integer grid for exact segment boundaries, with one segment per nucleotide.
ticks=np.union1d(np.arange(n+1)*m,np.arange(m+1)*n)
x=ticks/(n*m)
u,v=a[ticks[:-1]//m],b[ticks[:-1]//n]
area=np.sum(np.abs(u-v)*np.diff(x))
assert abs(area-float(ref["distance_MFE"]))<1e-7
print(f"A01 vs A02: {area:.10f} (archived {ref['distance_MFE']})")
plt.rcParams.update({"font.size":9,"font.family":"DejaVu Sans","pdf.fonttype":42,"svg.fonttype":"none"})
navy,teal,orange,shade="#172F46","#006A79","#BB480F","#D8C8EF"
fig,axes=plt.subplots(3,1,figsize=(7.15,8.15))
fig.subplots_adjust(left=.108,right=.971,top=.895,bottom=.069,hspace=.67)
handles=[Line2D([],[],color=c,lw=2,label=t) for c,t in [(teal,"A01  (Tyr, 132 nt)"),(orange,"A02  (Ser, 139 nt)")]]
fig.legend(handles=handles,ncol=2,loc="upper center",bbox_to_anchor=(.53,.994),frameon=False,columnspacing=3)
titles=["MFE profiles at the original sequence lengths","MFE profiles on a common length scale","Area between the normalized profiles"]
for i,ax in enumerate(axes):
    ax.set_title("abc"[i]+"    "+titles[i],loc="left",fontsize=10.6,fontweight="bold",color=navy,pad=9)
    ax.set_ylim(-.45,26)
    ax.set_yticks(range(0,26,5))
    ax.set_ylabel("Pairing depth (bp)",color=navy)
    ax.grid(axis="y",color="#DFE5EA",lw=.55)
    ax.set_axisbelow(True)
    ax.spines[["right","top"]].set_visible(False)
    ax.spines[["bottom","left"]].set_color("#91A0AC")
    ax.tick_params(colors=navy,length=3,width=.65)
    if i==0:
        ax.set_xlim(0,140)
        ax.set_xticks(range(0,141,20))
        ax.set_xlabel("Position along the annotated sequence (nt)",color=navy)
    else:
        ax.set_xlim(0,1)
        ax.set_xticks(np.linspace(0,1,11))
        ax.set_xlabel("Relative sequence position",color=navy)
    if i==2:
        ax.fill_between(x,np.r_[u,u[-1]],np.r_[v,v[-1]],step="post",color=shade,lw=0)
        ax.text(.99,.97,f"Distance = {area:.3f} bp",transform=ax.transAxes,ha="right",va="top",
                color="#563984",weight="bold",fontsize=9.5)
    for h,c in [(a,teal),(b,orange)]:
        edges=np.arange(len(h)+1,dtype=float)
        if i: edges/=len(h)
        ax.stairs(h,edges,baseline=None,lw=1.25 if i!=2 else .95,color=c,alpha=.94)
fig.savefig(output/"RtT_Figure_S2.pdf")
fig.savefig(output/"RtT_Figure_S2.png",dpi=600)
