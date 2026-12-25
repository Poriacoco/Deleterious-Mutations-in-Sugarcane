"""Read-only figure audit and diagnostic replot from completed results. No model is fitted.
Run inside guide/ with OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR="$PWD/mpl" python3 describe.py
"""
import csv, gzip, math, os
from collections import Counter
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
assert Path("../report/Chr08.aligned.50kb.tsv").is_file()
R = Path("../report")
S = Path("../stats_" + os.environ["S"])
X = Path("../step07_" + os.environ["X"])
P = Path("../step10_" + os.environ["C"])
F = Path("figures")
F.mkdir(exist_ok=True)

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write(name, rows):
    with open(name, "w") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)

def nums(rows, field):
    return np.array([np.nan if row[field] == "NA" else float(row[field]) for row in rows])

def line(row, fields):
    return " ".join(str(round(float(row[k]),5)) if row[k]!="NA" else "NA" for k in fields.split())

types = ["SNP","Indel","MNP","Other"]
def bytype(label, count):
    total = sum(count.values())
    return dict(Set=label,Total=total,**{k:count.get(k,0) for k in types},NonSNP_percent=round(100*(1-count["SNP"]/total),4))

whole = read(R/"Pi_Fst.overall.tsv")
tables = [bytype("06_"+r["Panel"], {t:int(r[t]) for t in types}) for r in whole]
assert sum(int(whole[0]["Calls_"+g]) for g in ("Sh","So","Ss")) == 571173097
print("Step 06. Total group-site support and coverage")
for r in whole:
    print(r["Panel"],line(r,"Events CallRate_Sh CallRate_So CallRate_Ss Nsites_Sh Nsites_So Nsites_Ss PairSites8_Sh_So PairSites8_Sh_Ss PairSites8_So_Ss"))
all500 = [[r for r in read(S/"step06"/(tag+".500000.tsv")) if int(r["End"])-int(r["Start"])==500000] for tag in ("ALL","common80")]
assert len(all500[0])==len(all500[1])==623
fields = "Start Events Nsites_Sh Nsites_So Nsites_Ss PairSites8_Sh_So PairSites8_Sh_Ss PairSites8_So_Ss Pi8_Sh Pi8_So Pi8_Ss Fst8_Sh_So Fst8_Sh_Ss Fst8_So_Ss"
for rows in all500:
    print("500 kb marker counts (min, median, max)", np.quantile(nums(rows,"Events"),[0,.5,1]))
    for k in ["Pi8_Sh","Pi8_So","Pi8_Ss","Fst8_Sh_So","Fst8_Sh_Ss","Fst8_So_Ss"]:
        v = nums(rows,k)
        print("  min", k, np.nanmin(v),rows[np.nanargmin(v)]["Start"])
    print(fields)
    for i in [92,262,270,352,353]:
        print(line(rows[i],fields))
    a,b,c = (nums(rows,k) for k in ["Pi8_Sh","Pi8_So","Pi8_Ss"])
    d,e,f = (nums(rows,k) for k in ["Fst8_Sh_So","Fst8_Sh_Ss","Fst8_So_Ss"])
    print("Strict pi order, Sh highest, strict Fst order, valid Fst windows", ((a>b)&(b>c)).sum(), ((a>b)&(a>c)).sum(), ((d<e)&(e<f)).sum(), np.isfinite(d+e+f).sum())
xp = np.loadtxt(X/"so-ss.Chr08.xpclr")
mask = np.loadtxt(X/"grid.audit.tsv",skiprows=1,usecols=2).astype(bool)
assert len(xp)==62592 and mask.sum()==383 and np.all(xp[mask,5]==0)
count = Counter()
with (X/"kept.tsv").open() as f:
    rows = csv.reader(f,delimiter="\t")
    next(rows)
    for row in rows:
        count[row[2]]+=1
assert sum(count.values())==698906
tables.append(bytype("07_anchors",count))
print("Step 07. XP scores, mean and SD and percentiles 50/95/99/100")
for a in [xp[:,5],xp[~mask,5]]:
    print(len(a),a.mean(),a.std(ddof=1),np.quantile(a,[.5,.95,.99,1]))
print("Grid first, last, maximum XP, minimum markers, count below cap")
peak=xp[xp[:,5].argmax()]
print(xp[0],xp[-1],peak,xp[xp[:,2].argmin()],(xp[:,2]<100).sum())
rank = read(R/"GenWin.context.tsv")
print("GenWin rank, start, end, grid count, mean, W, region anchors, peak flank anchors")
for i,r in enumerate(rank):
    w=(float(r["MeanXP"])-xp[:,5].mean())*math.sqrt(int(r["GridCount"]))/xp[:,5].std(ddof=1) if i<3 else None
    if i<3:
        assert abs(w-float(r["Wstat"]))<1e-6
    if i<5 or float(r["Start_bp"])<=peak[3]<=float(r["End_bp"]):
        print(line(r,"Rank Start_bp End_bp GridCount MeanXP Wstat Anchors_inside_GenWin Anchors_in_peak_search"))
J = read(R/"Chr08.aligned.50kb.tsv")
assert len(J)==1256 and sum(int(r["Events"]) for r in J)==643068
tables.append(bytype("09_comparable",{k:sum(int(r[k]) for r in J) for k in types}))
print("Step 09. Event support, signs")
v=nums(J,"Delta")
u=nums(J,"Delta_common80")
print("Event count median of defined windows",np.median(nums(J,"Events")[np.isfinite(v)]),np.median(nums(J,"Events_common80")[np.isfinite(u)]))
for cond in [v<0,v>0,np.isnan(v)]:
    print("Common80 negative, positive, NA",[(cond&x).sum() for x in (u<0,u>0,np.isnan(u))])
both=(v<0)&(u<0)
supported=both&(nums(J,"Events_common80")>=100)
def runs(cond):
    points=np.flatnonzero(cond)
    return sorted(np.split(points, np.flatnonzero(np.diff(points)!=1)+1),key=len,reverse=True)
for cond in [both,supported]:
    seq=runs(cond)
    print("Run count, longest consecutive negative examples",len(seq),[(int(J[i[0]]["Start"]),int(J[i[-1]]["End"]),len(i)) for i in seq[:3]])
print("Min support-both, max primary, max with >=100", J[np.argmin(np.where(supported,v,np.inf))]["Start"],J[np.nanargmax(v)]["Start"],J[np.nanargmax(np.where(nums(J,"Events_common80")>=100,v,np.nan))]["Start"])
focus_start={9200000,14050000,15050000,20100000,24600000,24650000,24700000,25550000,27000000,35300000,37300000,52900000,int(J[np.nanargmax(v)]["Start"])}
focus_start.update(int(J[i]["Start"]) for i in runs(supported)[0])
focus=[r for r in J if int(r["Start"]) in focus_start]
write("examples.50kb.tsv",focus)
fields="Start PiMarkers PiMarkers_80 Fst8_So_Ss Fst8_So_Ss_80 XP_anchors XP_max Events Events_common80 Dxy_Ss_Sh Dxy_So_Sh Delta Delta_common80 CallRate_So So_outliers Ss_outliers"
print(fields)
for r in focus:
    print(line(r,fields))

mpl.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,"axes.spines.top":False,"axes.spines.right":False,"axes.labelcolor":"#204562","text.color":"#172f48","axes.edgecolor":"#c3d1de","xtick.color":"#496378","ytick.color":"#496378","axes.titleweight":"bold","axes.axisbelow":True,"pdf.fonttype":42})
groups = ["So","Ss"]
colors = {"So":"#bf5415","Ss":"#007b70"}
fig,axes=plt.subplots(3,2,figsize=(13.4,10.5))
fig.subplots_adjust(top=.88,bottom=.105,hspace=.51,wspace=.21,left=.08,right=.974)
fig.text(.055,.952,"Chr08    /    pcadapt diagnostics",size=19,weight="bold")
fig.text(.055,.919,"K = 3   •   Upper panels show the bulk of the test statistic. Each point below represents one accession.",size=11)
pcsum=[]
samples=read(R/"pcadapt.samples.tsv")
byMb=read(R/"pcadapt.1Mb.tsv")
out=read(R/"pcadapt.outliers.annotated.tsv")
seen={}
for col,g in enumerate(groups):
    summary=read(P/g/"summary.tsv")[0]
    n=int(summary["Samples"])
    filtered=int(summary["Filtered"])
    tested=int(summary["Tested"])
    gif=float(summary["GIF"])
    threshold=.1/filtered
    scree=nums(read(P/g/"scree.tsv"),"VarianceFraction")
    print("Step 10",g,"threshold (-log10)",-math.log10(threshold),"PC1-3 total %",100*sum(scree[:3]),"PC3-4 gap, points",100*(scree[2]-scree[3]))
    byT=read(P/g/"by_type.tsv")
    for k in ["Filtered","Tested","Outliers"]:
        tables.append(bytype("10_"+g+"_"+k,{r["Type"]:int(r[k]) for r in byT}))
    sg=[r for r in samples if r["Group"]==g]
    so=[r for r in out if r["Group"]==g]
    mb=[r for r in byMb if r["Group"]==g]
    assert len(sg)==n and len(so)==int(summary["Outliers"])
    print("Top Mb by counts, then largest loading", [(int(r["Start"])//1000000,int(r["N_outlier"]),int(r["N_tested"])) for r in sorted(mb,key=lambda r:-int(r["N_outlier"]))[:4]],Counter(r["LargestAbsLoading"] for r in so))
    for pc in ["PC1","PC2","PC3"]:
        x=nums(sg,pc)
        ii=np.argmax(abs(x))
        print(pc,sg[ii]["IID"],x[ii],x[ii]**2/(x@x),sg[ii]["MissingRate"],sg[ii]["MeanDP_PCoA"])
    loc=[r for r in so if 37300000<int(r["POS"])<=37350000]
    print("37.30-37.35 Mb loading max",Counter(r["LargestAbsLoading"] for r in loc))
    p=np.empty(tested)
    chi=np.empty(tested)
    call=np.empty(tested)
    rowid=np.empty(tested,dtype=np.int32)
    local_n,tot=0,0
    with gzip.open(P/g/"markers.tsv.gz","rt") as f:
        t=csv.reader(f,delimiter="\t")
        h=next(t)
        assert h[11:16]==["P","Stat","ChiSq","Bonferroni","Outlier"]
        for r in t:
            if r[11]=="NA": continue
            rowid[tot]=int(r[0])
            call[tot]=int(r[3])/n
            local_n+=37300000<int(r[1])<=37350000
            p[tot]=float(r[11])
            chi[tot]=float(r[13])
            assert abs(float(r[12])/gif-chi[tot])<1e-8
            assert (p[tot]<threshold)==(r[15]=="TRUE")
            tot+=1
    assert tot==tested and (p<threshold).sum()==len(so)
    assert np.all(np.diff(rowid)>0)
    seen[g]=rowid
    pv_tail=math.erfc(math.sqrt(chi.max()/2))+math.sqrt(2*chi.max()/math.pi)*math.exp(-chi.max()/2)
    assert abs(pv_tail/p.min()-1)<1e-7
    print("local tested",local_n,"P[0,.02), P[.98,1], expected/bin",sum(p<.02),sum(p>=.98),.02*tested)
    print("chi quantiles",np.quantile(chi,[.5,.95,.99,1]),"mean call all tested and outliers",call.mean(),call[p<threshold].mean(),"Rate %",100*len(so)/tested)
    pcsum.append(dict(Group=g,Tested=tested,Outliers=len(so),Raw_P_cutoff=threshold,Minus_log10_cutoff=-math.log10(threshold),PC1_to_PC3_pct=sum(scree[:3])*100,First_P_bin=int((p<.02).sum()),Last_P_bin=int((p>=.98).sum()),Expected_uniform_per_bin=.02*tested,ChiSq_median=np.median(chi),ChiSq_P95=np.quantile(chi,.95),ChiSq_P99=np.quantile(chi,.99),ChiSq_max=chi.max(),Mean_call_tested=call.mean(),Mean_call_outliers=call[p<threshold].mean(),Tested_37300_37350kb=local_n,Outliers_37300_37350kb=len(loc)))
    ax=axes[0,col]
    edges=np.linspace(0,16,33)
    y=np.histogram(chi,bins=edges)[0]/(tested*.5)
    ax.bar(edges[:-1],y,width=.48,align="edge",alpha=.63,color=colors[g],label="Observed")
    xx=np.linspace(0,16,400)
    ax.plot(xx,np.sqrt(xx/(2*math.pi))*np.exp(-xx/2),lw=1.8,c="#182e4b",label="Reference  χ²(3)")
    ax.set(xlim=(0,16),ylim=(0,.279),xlabel="Adjusted statistic  /  GIF correction applied",ylabel="Density")
    ax.set_title(f"{'AB'[col]}    {g}   ·   {tested:,} tests",loc="left",fontsize=12)
    ax.text(.985,.53,f"Above 16   {(chi>16).sum():,}\nMaximum   {chi.max():.2f}",ha="right",va="top",transform=ax.transAxes,fontsize=10)
    ax.legend(loc="upper right",frameon=False,fontsize=10)
    ax.grid(axis="y",color="#e2ecf2")
    for j,(pcx,pcy) in enumerate([("PC1","PC2"),("PC2","PC3")],1):
        ax=axes[j,col]
        x,y=nums(sg,pcx),nums(sg,pcy)
        ax.axhline(0,color="#d4e1e9",lw=.9)
        ax.axvline(0,color="#d4e1e9",lw=.9)
        ax.scatter(x,y,color=colors[g],s=29,alpha=.77,edgecolor="white",lw=.35,zorder=2)
        ax.margins(x=.125,y=.24)
        ii=np.argmax(np.abs(y))
        ax.scatter(x[ii],y[ii],s=65,lw=1.45,edgecolor="#1a2e49",facecolor="none",zorder=3)
        dx=-10 if x[ii]>(x.min()+x.max())*.5 else 10
        ax.annotate(sg[ii]["IID"],(x[ii],y[ii]),xytext=(dx,9 if y[ii]>0 else -15),textcoords="offset points",ha="right" if dx<0 else "left",size=9,weight="bold")
        ax.set(xlabel=pcx+" score",ylabel=pcy+" score")
        ax.set_title(f"{('CD' if j==1 else 'EF')[col]}    {g}   ·   {n} samples",loc="left",fontsize=12)
fig.text(.052,.038,"Histograms are normalized by all tests, including values above 16. Rings mark the largest absolute score on the vertical axis.",size=10)
fig.text(.052,.015,"So and Ss were fitted separately. Axes have different scales. PC signs are arbitrary. No individuals have been removed.",size=10)
for ext in ("png","pdf"):
    fig.savefig(F/("pcadapt.diagnostics."+ext),dpi=160,bbox_inches="tight",pad_inches=.22)
plt.close(fig)
print("Common tested, So outliers tested by Ss, Ss outliers tested by So",len(np.intersect1d(seen["So"],seen["Ss"],assume_unique=True)),*[sum(np.isin([int(r["Row"]) for r in out if r["Group"]==g],seen[other])) for g,other in [("So","Ss"),("Ss","So")]])
write("pcadapt.diagnostics.tsv",pcsum)
write("event_types.tsv",tables)
print("All consistency checks passed")
