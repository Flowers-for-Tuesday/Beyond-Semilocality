"""Locate independent interior peaks and fit the two distances and their sum."""
from collections import defaultdict
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent
MODELS = {"TFIM":1., "Potts":1.2}
BLUE, GREEN, ORANGE = "#325da5", "#007971", "#c46926"


def write(name, rows):
    with (OUT/name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def curves():
    data = defaultdict(dict)
    for file, keys in [("response.csv", ("full","ac")), ("nrc.csv", ("C2",))]:
        with (OUT/file).open() as f:
            for row in csv.DictReader(f):
                for key in keys:
                    c = data[row["model"],row["solver"],key,int(row["L"])]
                    g = float(row["g"])
                    assert g not in c and float(row[key]) > 0
                    c[g] = float(row[key])
    return data


def locate(y, solver):
    # A local turn is required on each side. Never promote a boundary to a peak.
    tops = []
    for s in (-1,1):
        gs = sorted(g for g in y if (g-1)*s>0)
        idx = [i for i in range(1,len(gs)-1) if y[gs[i]]>max(y[gs[i-1]],y[gs[i+1]])]
        if not idx:
            return None
        i = max(idx, key=lambda j: y[gs[j]])
        a,g,b = gs[i-1:i+2]
        peak = g
        if solver != "JW":
            A,B,_ = np.polyfit(np.array([a-g,0,b-g]), [y[a],y[g],y[b]], 2)
            peak -= B/(2*A)
            assert A < 0 and a < peak < b
        tops.append((peak, g, a, b))
    (l,gl,al,bl),(r,gr,ar,br) = tops
    valley = min(y[g] for g in y if gl < g < gr)
    if valley >= min(y[gl],y[gr]):
        return None
    return dict(left=l,right=r,dl=1-l,dr=r-1,width=r-l,center=y[1.],
                min_peak_over_center=min(y[gl],y[gr])/y[1.],
                left_node=gl,right_node=gr,left_lo=al,left_hi=bl,right_lo=ar,right_hi=br)


def analyze(data):
    peaks, fits = [], []
    for (model,solver,key,n), y in data.items():
        if key == "ac":
            continue
        result = locate(y,solver)
        if result is None:
            raise ValueError(("Unresolved",model,solver,key,n))
        peaks.append(dict(model=model,solver=solver,metric=key,L=n,**result))
    peaks.sort(key=lambda r: (r["model"]!="TFIM", r["metric"]!="full", r["L"]))
    write("peaks.csv", peaks)
    for model, target in MODELS.items():
        for solver,metric in [("JW","full"),("ED","full"),("DMRG","full"),
                              ("JW","C2"),("DMRG","C2")]:
            sample = [r for r in peaks if (r["model"],r["solver"],r["metric"]) ==
                      (model,solver,metric) and (solver!="DMRG" or r["L"]>=32)]
            if not sample:
                continue
            sizes = [r["L"] for r in sample]
            assert len(sizes)=={"JW":13,"ED":6,"DMRG":8}[solver]
            row = dict(model=model,solver=solver,metric=metric,Lmin=min(sizes),
                       Lmax=max(sizes),count=len(sizes),target=target)
            for field in ("dl","dr","width"):
                y = [r[field] for r in sample]
                p,logA = np.polyfit(np.log(sizes),np.log(y),1)
                row["p_"+field] = -p
                row["A_"+field] = np.exp(logA)
            fits.append(row)
    write("fits.csv", fits)
    return peaks, fits


def plot(data, peaks, fits):
    plt.rcParams.update({"axes.spines.top":False,"axes.spines.right":False,
                         "axes.titlelocation":"left","axes.titleweight":"bold","font.size":10})
    fig, axes = plt.subplots(2,2,figsize=(10.2,7.2),layout="constrained")
    for j,(model,target) in enumerate(MODELS.items()):
        solver,n = ("JW",256) if j==0 else ("DMRG",64)
        ax = axes[0,j]
        ax.axvline(1., color="#9da7b4", lw=1, ls=":")
        ax.axhline(1., color="#9da7b4", lw=1, ls=":")
        for metric,color,label in [("full",BLUE,r"$R_2$"),("ac",ORANGE,r"$R_{2,\perp}$"),
                                   ("C2",GREEN,r"NRC $C_2$")]:
            y = data[model,solver,metric,n]
            g = sorted(x for x in y if abs(x-1) <= .036)
            ax.plot(g,[y[x]/y[1.] for x in g],"-o" if j else "-",ms=2.5,color=color,label=label)
        ax.set_title(f"{model}    {solver}, L = {n}")
        ax.set(xlabel="Background field g",ylabel="Value / value at g = 1")
        ax.legend(frameon=False,ncol=3,fontsize=9,loc="upper center")
        ax.set_ylim(0,ax.get_ylim()[1]*1.21)
        ax = axes[1,j]
        fit = next(f for f in fits if f["solver"]==solver and f["metric"]=="full")
        pts = [r for r in peaks if r["solver"]==solver and r["metric"]=="full" and r["L"]>=fit["Lmin"]]
        x = np.array([r["L"] for r in pts])
        for key,c,m,label in [("dl",ORANGE,"o",r"$1-g_-$"),("dr",BLUE,"s",r"$g_+-1$"),
                              ("width",GREEN,"^",r"$g_+-g_-$")]:
            y = [r[key] for r in pts]
            ax.semilogx(x,y*x**target,m+"-",base=2,ms=4,color=c,
                        label=label+f"   p = {fit['p_'+key]:.3f}")
        ax.set_xticks(x[::2].tolist()+([] if len(x)%2 else [x[-1]]))
        ax.set_xticklabels([str(int(v)) for v in ax.get_xticks()])
        ax.set(xlabel="Ring length L", ylabel=r"Field distance $\times\ L^{1/\nu}$")
        ax.set_title(f"Native response    1/ν = {target:g}")
        ax.legend(frameon=False, fontsize=9, loc="lower right")
        ax.set_ylim(0,ax.get_ylim()[1]*1.08)
        ax.grid(axis="y",alpha=.18)
    fig.savefig(OUT/"critical.png",dpi=190)


if __name__ == "__main__":
    data = curves()
    plot(data, *analyze(data))
