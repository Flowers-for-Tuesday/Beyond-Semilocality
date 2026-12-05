"""Measure absolute density-error orders without fitting to the test fields."""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from threadpoolctl import threadpool_limits

OUT = Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent))
from density_functional import Functional, benchmark, rms, wave
from response_ed import Chain, build, database, save


def main():
    sweep, fits, checks = [], [], []
    fig, ax = plt.subplots(layout="constrained")
    amplitudes = .008/2**np.arange(7)
    for length in (8,10):
        chain = Chain(length)
        extra = sorted(g+s*d for g in (.84,1.16) for s in (-1,1) for d in (.02,.01,.005))
        data = sorted(database(length)+build(length,extra),key=lambda row:row["g"])
        fn = Functional(length,data)
        closer = [g+d for g in (.84,1.16) for d in (-.0025,.0025)]
        fine = Functional(length,sorted(data+build(length,closer),key=lambda row:row["g"]))
        for g0 in (.84,1.16):
            r = fn.hom(g0)
            uniform, psi = chain.uniform(g0)
            e = np.eye(1,length)[0]
            for pattern in ("mode1","mixed"):
                v = wave(length,pattern)
                group = dict(L=length,g0=g0,wave=pattern)
                series = {model:[] for model in ("LDA","R1","NRC")}
                for amp in amplitudes:
                    for row in benchmark(chain,fn,g0,v,amp,series,psi):
                        errors = series[row["model"]]
                        slope = np.log2(errors[-1]/row["absolute"]) if errors else ""
                        errors.append(row["absolute"])
                        sweep.append(dict(**group,amp=amp,local_order=slope,**row))
                for model,errors in series.items():
                    x,y = np.log(amplitudes[-4:]),np.log(errors[-4:])
                    p,c = np.polyfit(x,y,1)
                    fits.append(dict(**group,model=model,p=p,amp_min=amplitudes[-1],
                                     amp_max=amplitudes[-4],R2=1-sum((y-c-p*x)**2)/sum((y-y.mean())**2)))
                    if (length,g0,pattern)==(10,1.16,"mixed"):
                        ax.loglog(amplitudes,errors,"o-",label=f"{model} (p={p:.3f})")
                field = g0+amplitudes[-1]*v
                rho,res = fn.solve(field,"NRC")
                change = rms(rho-fine.solve(field,"NRC")[0])
                h = 1e-5
                column = (fn.evaluate(r+h*e,g0,"NRC")[1]-fn.evaluate(r-h*e,g0,"NRC")[1])/(2*h)
                k = np.array([uniform[f"K{n}"] for n in range(length//2+1)])
                test_rho = r+.01*v
                direction = np.cos(np.arange(length)*.37)
                f = lambda x: fn.evaluate(x,field,"NRC")[0]
                grad = fn.evaluate(test_rho,field,"NRC")[1]
                checks.append(dict(**group,grid_change_rms=change,weak_error=series["NRC"][-1],
                                   residual=res,hessian_error=max(abs(np.fft.rfft(column)-k)),
                                   gradient_error=abs((f(test_rho+h*direction)-f(test_rho-h*direction))
                                                      /(2*h)-grad@direction)))
    for filename,rows in [("sweep.csv",sweep),("orders.csv",fits),("checks.csv",checks)]:
        save(OUT/filename,rows)
    ax.set(xlabel="Amplitude",ylabel="Absolute density RMS error",title="L=10, g=1.16, mixed field")
    ax.legend()
    fig.savefig(OUT/"scaling.png",dpi=160)


if __name__=="__main__":
    with threadpool_limits(1):
        main()
