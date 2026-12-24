"""Figures and compact tables for experiments 1–3. No ED or GPU needed."""
from collections import defaultdict
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from finite import OUT, SIZES, WAVES, WEAK, DIRECT, FINITE, write

COLORS = {"LDA":"#677589", "GGA":"#ce7118", "R1":"#ce7118", "R2":"#7953ad",
          "NRC":"#007971", "quadratic":"#3c68af", "R=1":"#a3aabb",
          "R=2":"#cb953a", "R=3":"#cb953a", "R=4":"#ba4e54", "R=8":"#7953ad"}
plt.rcParams.update({"axes.spines.top":False, "axes.spines.right":False,
                     "axes.titlelocation":"left", "axes.titleweight":"bold", "font.size":10})


def group(rows, *keys):
    result = defaultdict(list)
    for row in rows:
        result[tuple(row[k] for k in keys)].append(row)
    return result


def weak(ax, model, rows):
    orders = []
    for (n,g,w,m), items in group(rows,"L","g","wave","method").items():
        assert [r["amplitude"] for r in items] == list(WEAK)
        errors = np.array([r["absolute"] for r in items])
        p = np.polyfit(np.log(WEAK[-4:]), np.log(errors[-4:]), 1)[0]
        orders.append(dict(model=model,L=n,g=g,wave=w,method=m,p=p,
                           last_order=np.log2(errors[-2]/errors[-1])))
        if n == max(SIZES[model]) and g == .92 and w == "mixed":
            ax.loglog(WEAK, errors, "o-", ms=4, label=f"{m}   {p:.3f}", color=COLORS[m])
    for (m,), items in group(orders,"method").items():
        ps = [r["p"] for r in items]
        print(model,m,len(ps),min(ps),max(ps))
    ax.set(xlabel=r"Amplitude $\lambda$", ylabel="Absolute density RMS error")
    ax.set_title(f"{model}    L = {max(SIZES[model])}   /   g = 0.92   /   mixed")
    ax.legend(frameon=False, title="Method   /   slope", fontsize=9)
    return orders


def ranges(ax, model, rows):
    summary = []
    for (n,g), items in group(rows,"L","g").items():
        errors = {r["method"]:r["relative"] for r in items}
        assert len(errors) == len(items)
        for method, err in errors.items():
            if method.startswith("R="):
                summary.append(dict(model=model,L=n,g=g,radius=int(method[2:]),
                                    cut=err,full=errors["NRC"],cut_over_full=err/errors["NRC"],
                                    quadratic=errors["quadratic"]))
    for (m,), items in group(rows,"method").items():
        curve = [r for r in items if r["L"] == max(SIZES[model])]
        assert [r["g"] for r in curve] == list(DIRECT)
        ax.semilogy(range(len(DIRECT)), [100*r["relative"] for r in curve],
                    "o--" if m=="quadratic" else "o-", ms=4, label=m, color=COLORS[m])
    ax.set_xticks(range(len(DIRECT)), [f"{g:g}" for g in DIRECT])
    ax.set(xlabel="Background field (sampled values)", ylabel="Relative error (%)")
    ax.set_title(f"{model}    L = {max(SIZES[model])}")
    ax.legend(frameon=False, ncol=2, fontsize=8, loc="center",
              bbox_to_anchor=(.5,.13) if model=="TFIM" else (.55,.45))
    return summary


def fields(ax, model, rows):
    summary = []
    for wave in (*WAVES, "all"):
        subset = [r for r in rows if wave=="all" or r["wave"]==wave]
        groups = group(subset,"L","g","wave","amplitude")
        nrc, other = [], []
        for items in groups.values():
            errors = {r["method"]:r["relative"] for r in items}
            assert len(errors) == len(items) == (3 if model=="TFIM" else 4)
            nrc.append(errors.pop("NRC"))
            other.append(min(errors.values()))
        assert len(nrc) == len(SIZES[model])*len(DIRECT)*len(FINITE)*(len(WAVES) if wave=="all" else 1)
        summary.append(dict(model=model,wave=wave,cases=len(nrc),
                            wins=int(np.sum(np.less(nrc,other))),
                            median_NRC=np.median(nrc),median_best_baseline=np.median(other),
                            median_paired_gain=np.median(np.divide(other,nrc))))
    x = np.arange(len(WAVES))
    ax.vlines(x, [100*r["median_NRC"] for r in summary[:-1]],
              [100*r["median_best_baseline"] for r in summary[:-1]], color="#b6c4d1")
    for key,label,color in [("median_best_baseline","Best baseline","#778599"),
                            ("median_NRC","NRC",COLORS["NRC"])]:
        ax.scatter(x, [100*r[key] for r in summary[:-1]], color=color, label=label)
    ax.set_xticks(x, ["Mode 1","Mode 3","Mixed","Packet","Step"])
    ax.set(ylabel="Median relative error (%)",yscale="log")
    ax.set_title(f"{model}    {summary[-1]['wins']} / {len(nrc)} wins")
    ax.legend(frameon=False, fontsize=9, ncol=2, loc="upper center")
    ax.set_ylim(top=ax.get_ylim()[1]*4)
    ax.margins(x=.1)
    return summary


if __name__ == "__main__":
    for exp,func,name in [(1,weak,"orders"),(2,ranges,"range"),(3,fields,"fields")]:
        folder = OUT/f"Experiment {exp}"
        with (folder/"errors.csv").open() as f:
            data = list(csv.DictReader(f))
        for r in data:
            r["L"] = int(r["L"])
            for key in ("g","amplitude","absolute","relative"):
                r[key] = float(r[key])
        fig,axes = plt.subplots(1,2,figsize=(10.6,4.1),layout="constrained")
        output = []
        for ax,model in zip(axes,SIZES):
            rows = [r for r in data if r["model"]==model]
            output.extend(func(ax,model,rows))
            ax.grid(axis="y",alpha=.22)
            ax.set_axisbelow(True)
        write(folder/f"{name}.csv",output)
        fig.savefig(folder/f"{name}.png",dpi=185)
        plt.close(fig)
