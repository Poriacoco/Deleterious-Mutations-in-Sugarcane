"""Inspect spatial support of existing XP-CLR peaks and of 500-kb Fst peaks. No re-fitting."""
from pathlib import Path
import csv, os
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FormatStrFormatter
assert Path("../report/Chr08.aligned.50kb.tsv").is_file()
R=Path("../report")
X=Path("../step07_" + os.environ["X"])
def read(p):
    with p.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))
def vec(data,key):
    return np.array([float(row[key]) if row[key]!="NA" else np.nan for row in data])

bp,score=np.loadtxt(X/"so-ss.Chr08.xpclr",usecols=(3,5)).T
anchors=np.loadtxt(X/"kept.tsv",usecols=(1,),dtype=np.int64,skiprows=1)
rank=read(R/"GenWin.context.tsv")
assert all(int(row["Rank"])==i+1 for i,row in enumerate(rank))
mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,"axes.spines.top":False,"axes.spines.right":False,"axes.labelcolor":"#204562","text.color":"#172f48","axes.edgecolor":"#c3d1de","xtick.color":"#496378","ytick.color":"#496378","axes.titleweight":"bold","axes.axisbelow":True,"pdf.fonttype":42})
fig,axes=plt.subplots(2,2,figsize=(13.5,6.9),sharex="col",gridspec_kw={"height_ratios":[1.3,1]})
fig.subplots_adjust(top=.78,bottom=.20,hspace=.26,wspace=.20,left=.073,right=.976)
fig.text(.052,.937,"Chr08    /    How close are the markers behind the XP-CLR peaks?",size=18,weight="bold")
fig.legend(handles=[Line2D([],[],marker="o",color="#457ea4",ls="none",label="Grid score"),Line2D([],[],marker="o",color="#bc4a24",ls="none",label="Peak in segment"),Patch(facecolor="#f7dfb0",label="GenWin segment"),Patch(facecolor="#00796e",label="Input markers per 10 kb")],ncol=4,frameon=False,loc="upper left",bbox_to_anchor=(.043,.913))
for j,(n,title) in enumerate([(1,"A    Highest GenWin W"),(13,"B    Highest single grid score")]):
    row=rank[n-1]
    peak=int(row["PeakBP"])
    if n==13: assert peak==bp[np.argmax(score)]
    lo=int(float(row["Start_bp"]))
    hi=int(float(row["End_bp"]))
    a,b=peak-250000,peak+250000
    seg=anchors[(anchors>=lo)&(anchors<=hi)]
    near=anchors[(anchors>=a)&(anchors<=b)]
    assert len(near)==int(row["Anchors_in_peak_search"])
    assert len(seg)==int(row["Anchors_inside_GenWin"])
    left=int(max(near[near<peak]))
    right=int(min(near[near>peak]))
    print(n,"peak",peak,"grid radius",a,b,"anchors",len(near),"inside",len(seg),list(map(int,seg[[0,-1]])) if len(seg) else "-","nearest left/right",left,right,"distance",peak-left,right-peak)
    gl=(bp>=a)&(bp<=b)
    bins=np.arange(a,b+1,10000)
    hist=np.histogram(near,bins=bins)[0]
    assert hist.sum()==len(near)
    y=float(row["PeakScore"])
    for ax in axes[:,j]:
        ax.set_xlim(a/1e6,b/1e6)
        ax.axvspan(lo/1e6,hi/1e6,facecolor="#f7dfb0",alpha=.82,zorder=-2)
        ax.axvline(peak/1e6,color="#bc4a24",lw=1,ls=(0,(4,3)))
        ax.grid(axis="y",color="#e1ebf2")
    ax=axes[0,j]
    ax.scatter(bp[gl]/1e6,score[gl],s=8,c="#457ea4",alpha=.77,lw=0)
    ax.scatter(peak/1e6,y,c="#bc4a24",s=34,zorder=4)
    ax.set_title(title+f"   ·   rank {n} by W",loc="left",pad=12,fontsize=12)
    ax.set(ylabel="XP-CLR",ylim=(-4,300))
    ax.annotate(f"{peak:,} bp",(peak/1e6,y),xytext=(9,5),textcoords="offset points",fontsize=10,weight="bold",color="#8d3619")
    ax=axes[1,j]
    ax.bar((bins[:-1]+5000)/1e6,hist,width=.009,color="#00796e")
    ax.set(ylabel="Input markers",xlabel="Chr08 position (Mb)",ylim=(0,hist.max()*1.43))
    ax.set_title(f"{len(near):,} candidates in ±250 kb   ·   {len(seg):,} inside the segment",loc="left",fontsize=10.7)
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    ax.text(.018,.87,f"Nearest marker   {min(peak-left,right-peak):,} bp away",transform=ax.transAxes,fontsize=9.5)
fig.text(.051,.077,"Each column covers the 500 kb search interval of the highlighted grid point. Other grid points use their own shifted intervals.",size=10)
fig.text(.051,.039,"The lower panels count all eligible markers before the 100-marker cap. Their vertical scales differ. Dashed lines mark the selected grid points.",size=10)
for ext in ("png","pdf"):
    fig.savefig("figures/xpclr.support."+ext,dpi=160,bbox_inches="tight",pad_inches=.18)
plt.close(fig)

J=read(R/"Chr08.aligned.50kb.tsv")
all500=read(Path("../stats_" + os.environ["S"]) / "step06/ALL.500000.tsv")
for start in [9200000,24500000,25000000,27000000,35200000,35300000,35500000,37000000]:
    region=J[start//50000:start//50000+10]
    assert int(region[0]["Start"])==start and int(region[-1]["End"])==start+500000
    assert sum(vec(region,"PiMarkers"))==int(all500[start//100000]["Events"])
    print("Region",start,"XP max",np.nanmax(vec(region,"XP_max")),"So/Ss outliers",sum(vec(region,"So_outliers")),sum(vec(region,"Ss_outliers")))
    for tag in ["","_common80"]:
        den=vec(region,"Events"+tag)
        d=vec(region,"Delta"+tag)
        ok=den>0
        print(tag or "main","Dxy events, weighted delta, pos/neg/NA",sum(den), round(np.average(d[ok],weights=den[ok]),6) if ok.any() else "NA",sum(d>0),sum(d<0),sum(~ok))
    if start==35300000:
        print("start, PiMarkers, PiMarkers_80, Fst_So_Ss, Fst_So_Ss_80")
        for r in region:
            print(*(r[k] for k in ("Start","PiMarkers","PiMarkers_80","Fst8_So_Ss","Fst8_So_Ss_80")))
print("Checks passed")
