"""Compare Potts density predictions and isolate the cost of truncating the Hessian."""
import csv
import sys
from itertools import combinations
from pathlib import Path
from uuid import uuid4

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import linprog
from threadpoolctl import threadpool_limits

OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent))
from density_functional import Functional, rms
from response_ed import Chain, database, save
from protocol import AMPLITUDES, DIRECT, RADII, SIZES, WAVES, WEAK, backgrounds, cases, grid, shape

MODELS = ("LDA", "R1", "R2", "NRC")
LARGE = (16, 18)


def read(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def truncate(k, length, radius):
    """Retain ring distances <= radius and restore the original zero mode."""
    real = np.fft.irfft(k, n=length, axis=-1)
    distance = np.minimum(np.arange(length), length-np.arange(length))
    real[..., distance > radius] = 0
    values = np.fft.rfft(real, axis=-1).real
    return values-values[..., :1]+k[..., :1]


def functional(length, data):
    fn = Functional(length, data)
    for r in RADII:
        fn.kernels[f"cut{r}"] = CubicSpline(fn.r, truncate(fn.delta_nodes,length,r),
                                             extrapolate=False)
    return fn


def curvature(fn, rho, field, model):
    h = 2e-6
    hess = np.column_stack([(fn.evaluate(rho+h*v,field,model)[1]-
                             fn.evaluate(rho-h*v,field,model)[1])/(2*h) for v in np.eye(len(rho))])
    return np.linalg.eigvalsh((hess+hess.T)/2)[0]


def metrics(rho, exact, r):
    err = rms(rho-exact)
    signal = rms(exact-r)
    return dict(absolute=err, relative=err/signal, induced=signal, max_error=max(abs(rho-exact)))


def minimax_low_modes(k, length, radius):
    n = np.arange(len(k))
    basis = 2*(1-np.cos(2*np.pi*n[:,None]*np.arange(1,radius+1)/length))
    a = basis[1:4] / k[1:4,None]
    b = 1-k[0]/k[1:4]
    inequalities = np.column_stack([np.vstack([a,-a]),-np.ones(6)])
    opt = linprog([0.]*radius+[1.], A_ub=inequalities, b_ub=np.r_[b,-b],
                  bounds=[(None,None)]*radius+[(0,None)], method="highs",
                  options=dict(dual_feasibility_tolerance=1e-10,primal_feasibility_tolerance=1e-10))
    if not opt.success:
        raise ArithmeticError(opt.message)
    candidate = k[0]+basis@opt.x[:-1]
    t = max(abs(candidate[1:4]/k[1:4]-1))
    if abs(t-opt.fun)>2e-9:
        raise ArithmeticError("Low-mode minimax residual mismatch")
    # Bracket the best achievable *response* error with stability at every
    # lattice momentum. At a fixed error the reciprocal constraints are linear.
    c = k[0]/k[1:4]
    positive = basis[1:]/k[1:,None]
    constraints = np.vstack([a,-a,-positive])
    def limits(error):
        return np.r_[1/(1-error)-c, c-1/(1+error), k[0]/k[1:]]
    def feasible(error):
        sol = linprog(np.zeros(radius), A_ub=constraints,b_ub=limits(error),
                      bounds=[(None,None)]*radius,method="highs",
                      options=dict(dual_feasibility_tolerance=1e-10,primal_feasibility_tolerance=1e-10))
        if not sol.success:
            if sol.status==2:
                return None
            raise ArithmeticError(sol.message)
        fit = k[0]+basis@sol.x
        # A boundary solution at high q can approach zero. Move a negligible
        # distance towards K(0) to obtain a strictly positive witness.
        blend = max(0., (1e-10*k[0]-min(fit))/(k[0]-min(fit))) if min(fit)<1e-10*k[0] else 0.
        coeff = sol.x*(1-blend)
        fit = k[0]+basis@coeff
        return max(abs(k[1:4]/fit[1:4]-1)), min(fit), coeff
    lo, hi = t/(1+t), 1-1e-6
    best = feasible(hi)
    if best is None or best[0]>=1:
        raise ArithmeticError("No stable low-mode witness below unit error")
    hi = best[0]
    for _ in range(40):
        if hi-lo<2e-8:
            break
        mid=(lo+hi)/2
        witness=feasible(mid)
        if witness is None:
            lo=mid
        else:
            if witness[0] < hi:
                hi,best=witness[0],witness
            elif hi-mid<2e-8:
                break
            else:
                raise ArithmeticError("Low-mode feasibility stalled")
    if hi-lo>5e-8 or best[1]<=0:
        raise ArithmeticError("Unresolved stable minimax bracket")
    # The low-mode strips bound all coefficients for R=1,2. Any nonempty
    # feasible polytope has a vertex at the intersection of R independent faces.
    def vertex_exists(error):
        rhs = limits(error)
        for indices in combinations(range(len(rhs)), radius):
            ix = list(indices)
            face = constraints[ix]
            if np.linalg.matrix_rank(face)<radius:
                continue
            vertex = np.linalg.solve(face,rhs[ix])
            if np.all(constraints@vertex<=rhs+2e-10):
                return True
        return False
    if vertex_exists(max(0,lo-1e-7)) or not vertex_exists(hi+1e-7):
        raise ArithmeticError("Independent minimax vertex check failed")
    return dict(R=radius, t_stiffness=t, lower_response=t/(1+t),optimal_lo=lo,
                optimal_hi=hi,min_witness_K=best[1],b1=best[2][0],
                b2=best[2][1] if radius==2 else "")


def modal_comparison(length, regime, g, k, mode_rows, bounds):
    case = dict(L=length, regime=regime, g0=g)
    for radius in (1,2):
        bounds.append(dict(**case, **minimax_low_modes(k,length,radius)))
    for radius in RADII:
        cut = truncate(k,length,radius)
        for n in range(len(k)):
            mode_rows.append(dict(**case, model=f"cut{radius}", mode=n, role="truncation",
                                  K_ED=k[n], K_model=cut[n], min_uniform_K=min(cut),
                                  relative_response=abs(k[n]/cut[n]-1) if min(cut)>0 else ""))


def compare_size(length, tables):
    directory = OUT/"ed"
    nodes = [{key:float(v) for key,v in row.items()} for row in read(directory/f"uniform_L{length}.csv")]
    data = {r["g"]:r for r in nodes}
    if len(data)!=len(nodes) or sorted(data)!=grid(length,True):
        raise ValueError(f"Incomplete uniform grid L={length}")
    fn = functional(length, [data[g] for g in grid(length,True)])
    coarse = functional(length, [data[g] for g in grid(length,False)])
    observations = read(directory/f"fields_L{length}.csv")
    obs = {(float(r["g0"]),r["wave"],float(r["amp"])):r for r in observations}
    if len(obs)!=len(observations) or sorted(obs)!=cases(length):
        raise ValueError(f"Incomplete ED fields L={length}")
    bg = backgrounds(length)
    labels = {g:key for key,g in bg.items()}
    def exact_at(g,w,a):
        return np.array([float(obs[g,w,a][f"rho{i}"]) for i in range(length)])
    def kernel(g):
        return np.array([data[g][f"K{j}"] for j in range(length//2+1)])
    def check(name,g,error,tolerance):
        tables["checks"].append(dict(L=length,g0=g,quantity=name,abs_difference=error,
                                     tolerance=tolerance))
        if not np.isfinite(error) or error>tolerance:
            raise ArithmeticError(f"L={length} g={g} {name}: {error} exceeds {tolerance}")

    if length<=12:
        for row in database(length):
            g = row["g"]
            k = kernel(g)
            old = np.array([row[f"K{n}"] for n in range(len(k))])
            check("independent_CPU_all_K_relative",g,max(abs(k/old-1)),2e-9)
    # Independent representation retaining both conjugation parities. Also check
    # the most expensive nonuniform ring directly at the critical background.
    solver = Chain(length)
    for g in ((.60,1.,1.40) if length<=12 else (1.,)):
        v = shape(length,"mixed")
        _,rho,_,_,_ = solver.ground(g+.02*v)
        check("independent_CPU_density_max",g,max(abs(rho-exact_at(g,"mixed",.02))),1e-10)
    del solver
    ref0 = next(r for r in read(OUT.parent/"Experiment 0"/"critical.csv") if int(r["L"])==length)
    ref3 = next(r for r in read(OUT.parent/"Experiment 3"/"curvatures.csv") if int(r["L"])==length)
    for key,ref in (("r",ref0["rho"]),("e",ref0["e"]),("K0",ref3["K0"]),("K1",ref3["K1"])):
        check("critical_reference_"+key,1.,abs(data[1.][key]-float(ref)),2e-10)
    check("critical_chi0_field_difference",1.,abs(1/kernel(1.)[0]-float(ref0["chi"])),5e-9)
    for g in sorted(set(bg.values())|set(DIRECT)):
        k,r = kernel(g),data[g]["r"]
        group = dict(L=length, regime=labels.get(g,"near_fixed"), g0=g)
        for radius in (1,2):
            b = fn.coefficients[radius](r)
            kr = k[0]+fn.basis(radius)@b
            for d,val in enumerate(b,1):
                tables["coefficients"].append(dict(**group,R=radius,distance=d,b=val))
            for n,kn in enumerate(kr):
                role = "zero" if n==0 else ("train" if n in fn.training else "holdout")
                tables["mode_test"].append(dict(**group,model=f"R{radius}",mode=n,role=role,
                                                K_ED=k[n],K_model=kn,min_uniform_K=min(kr),
                                                relative_response=abs(k[n]/kn-1)))
        if g in labels:
            modal_comparison(length,labels[g],g,k,tables["mode_test"],tables["range_bounds"])
            v = shape(length,"mode1")
            derivatives = []
            for h in (.0005,.00025):
                d = (exact_at(g,"mode1",h)-exact_at(g,"mode1",-h))/(2*h)
                derivatives.append((d@v)/(v@v))
            richardson = (4*derivatives[1]-derivatives[0])/3
            check("mode1_Richardson_vs_resolvent_relative",g,abs(richardson*k[1]-1),5e-8)
        v = shape(length,"mixed")
        rho, direction, h = r+.002*v, np.cos(.41*np.arange(length)), 2e-6
        for m in (*MODELS,*(f"cut{i}" for i in RADII)):
            fp = fn.evaluate(rho+h*direction,g,m)[0]
            fm = fn.evaluate(rho-h*direction,g,m)[0]
            check("energy_gradient_"+m,g,abs((fp-fm)/(2*h)-fn.evaluate(rho,g,m)[1]@direction),2e-8)
            bump = np.zeros(length)
            bump[0] = h
            col = (fn.evaluate(r+bump,g,m)[1]-fn.evaluate(r-bump,g,m)[1])/(2*h)
            if m in ("R1","R2"):
                radius = int(m[1])
                intended = k[0]+fn.basis(radius) @ fn.coefficients[radius](r)
            elif m.startswith("cut"):
                intended = truncate(k,length,int(m[3:]))
            else:
                intended = k if m=="NRC" else np.full_like(k,k[0])
            check("functional_Hessian_relative_"+m,g,max(abs(np.fft.rfft(col)/intended-1)),2e-7)

    for (g, w, a), observed in obs.items():
        direct = g in DIRECT and w in WAVES and a in AMPLITUDES
        paired = g in labels and w=="mixed" and a in WEAK
        if not direct and not paired:
            continue
        key = dict(L=length,g0=g,wave=w,amp=a)
        k,r = kernel(g),data[g]["r"]
        field = g+a*shape(length,w)
        exact = exact_at(g,w,a)
        solutions = {}
        for m in dict.fromkeys([*(MODELS if direct else ()),*(("NRC",) if paired else ())]):
            rho,res = fn.solve(field,m)
            eig = curvature(fn,rho,field,m)
            if eig <= 0:
                raise ArithmeticError(f"Unstable stationary point {key} {m}")
            drift = rms(rho-coarse.solve(field,m)[0])
            solutions[m] = (rho, res, eig, drift)
            if direct:
                tables["density_errors"].append(dict(**key, model=m, **metrics(rho,exact,r),
                                                     residual=res, min_curvature=eig,
                                                     grid_change_rms=drift, ed_residual=observed["ground_res"]))
        if direct:
            for i in range(length):
                tables["profiles"].append(dict(**key,site=i,field=field[i],ED=exact[i],
                                               **{m:solutions[m][0][i] for m in MODELS}))
        if not paired:
            continue
        regime = labels[g]
        for m in ("NRC","quadratic",*(f"cut{i}" for i in RADII)):
            kr = truncate(k,length,int(m[3:])) if m.startswith("cut") else k
            row = dict(**key,regime=regime, model=m,min_uniform_K=min(kr))
            if min(kr)<=0:
                tables["range_errors"].append(dict(**row,status="unstable_uniform",absolute="",relative="",
                                                   induced=rms(exact-r),max_error="",residual="",
                                                   min_curvature="",grid_change_rms=""))
                continue
            if m=="quadratic":
                rho = r+np.fft.irfft(np.fft.rfft(field-g)/k,n=length)
                res = max(abs(np.fft.irfft(k*np.fft.rfft(rho-r),n=length)-(field-g)))
                eig, drift = min(k), 0.
            elif m=="NRC":
                rho,res,eig,drift = solutions[m]
            else:
                rho,res = fn.solve(field,m)
                eig = curvature(fn,rho,field,m)
                drift = rms(rho-coarse.solve(field,m)[0])
            if eig<=0:
                raise ArithmeticError(f"Unstable nonuniform control {row}")
            tables["range_errors"].append(dict(**row,status="stable",**metrics(rho,exact,r),
                                               residual=res,min_curvature=eig,grid_change_rms=drift))


def summarise(tables):
    rows = tables["density_errors"]
    groups = {}
    for r in rows:
        key = tuple(r[k] for k in ("L","g0","wave","amp"))
        groups.setdefault(key,{})[r["model"]] = r
    for label, subset in [("all",groups),*((f"L={l}",{k:v for k,v in groups.items() if k[0]==l}) for l in SIZES),
                          *((f"amp={a}",{k:v for k,v in groups.items() if k[3]==a}) for a in AMPLITUDES)]:
        for m in MODELS:
            values = [v[m]["relative"] for v in subset.values()]
            abserr = [v[m]["absolute"] for v in subset.values()]
            wins = sum(min(v,key=lambda s:v[s]["absolute"])==m for v in subset.values())
            separated = sum(v[m]["absolute"]+v[m]["grid_change_rms"] <
                            min(v[s]["absolute"]-v[s]["grid_change_rms"] for s in v if s!=m)
                            for v in subset.values())
            tables["comparison_summary"].append(dict(group=label,model=m,fields=len(values),
                wins=wins, wins_separated_by_grid_change=separated, median_relative=np.median(values),
                p90_relative=np.quantile(values,.9),max_relative=max(values),median_absolute=np.median(abserr)))
    by_case = {(r["L"],r["regime"],r["amp"],r["model"]):r for r in tables["range_errors"]}
    for l in SIZES:
        for phase,g in backgrounds(l).items():
            for m in ("NRC","quadratic",*(f"cut{i}" for i in RADII)):
                sweep=[by_case[l,phase,a,m] for a in WEAK]
                if any(r["status"]!="stable" for r in sweep):
                    continue
                errors=np.array([r["absolute"] for r in sweep])
                tables["weak_orders"].append(dict(L=l,regime=phase,g0=g,model=m,
                    amp_min=min(WEAK),amp_max=max(WEAK),
                    p=np.polyfit(np.log(WEAK),np.log(errors),1)[0],
                    p_small=np.log2(errors[1]/errors[0]),p_large=np.log2(errors[2]/errors[1])))
        for a in WEAK:
            for far, near in (("ordered","crossover_lo"),("disordered","crossover_hi")):
                for radius in RADII:
                    m = f"cut{radius}"
                    for target in (near,"critical"):
                        fc, nc = (by_case[l,phase,a,m] for phase in (far,target))
                        ff, nf = (by_case[l,phase,a,"NRC"] for phase in (far,target))
                        valid = fc["status"]==nc["status"]=="stable"
                        gain = lambda cutoff,full,col: cutoff[col]-full[col]
                        tables["paired_gain"].append(dict(L=l,amp=a,R=radius,far=far,target=target,
                            status="stable" if valid else "unstable_uniform",
                            far_gain=gain(fc,ff,"relative") if fc["status"]=="stable" else "",
                            target_gain=gain(nc,nf,"relative") if nc["status"]=="stable" else "",
                            interaction=(gain(nc,nf,"relative")-gain(fc,ff,"relative")) if valid else "",
                            absolute_interaction=(gain(nc,nf,"absolute")-gain(fc,ff,"absolute")) if valid else ""))


def figures(tables, folder):
    fig,axes = plt.subplots(1,2,figsize=(9,3.7),layout="constrained")
    colors = {"LDA":"#666666","R1":"#b87a1c","R2":"#6556a4","NRC":"#087669"}
    for m in MODELS:
        vals=sorted(100*r["relative"] for r in tables["density_errors"] if r["model"]==m)
        axes[0].step(vals,np.arange(1,len(vals)+1)/len(vals),where="post",color=colors[m],label=m)
        sub=[r for r in tables["profiles"] if r["L"]==14 and r["g0"]==1 and r["wave"]=="mixed" and r["amp"]==.02]
        axes[1].plot([r["site"] for r in sub],[r[m]-r["ED"] for r in sub],"o-",ms=3,color=colors[m],label=m)
    axes[0].set(xlabel="Relative induced-density error (%)",ylabel="Fraction of test fields",title="All paired external fields")
    axes[0].set_xscale("log")
    axes[1].set(xlabel="Site",ylabel="Predicted density minus ED",title="L = 14, critical mixed field, amplitude 0.02")
    axes[1].axhline(0,color=".65",lw=.7,zorder=0)
    axes[0].legend()
    fig.savefig(folder/"comparison.png",dpi=190)
    plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(11,3.65),layout="constrained")
    for ax, (far,near,title) in zip(axes[:2],(("ordered","crossover_lo","Ordered side"),("disordered","crossover_hi","Disordered side"))):
        for phase,style in ((far,"o-"),(near,"s--")):
            for m,color in (("cut3","#ac6220"),("quadratic","#6656a1"),("NRC","#087669")):
                sub=[r for r in tables["range_errors"] if r["regime"]==phase and r["model"]==m and r["amp"]==.0005 and r["status"]=="stable"]
                ax.semilogy([r["L"] for r in sub],[100*r["relative"] for r in sub],style,color=color,ms=3,
                            label=f"{'far' if phase==far else 'near'}: {m}")
        ax.set(title=title,xlabel="Chain length",xticks=SIZES)
    axes[0].set_ylabel("Relative induced-density error (%)")
    axes[0].legend(loc="center",bbox_to_anchor=(.44,.31),fontsize=6.5,ncol=2)
    for phase in ("ordered","crossover_lo","critical","crossover_hi","disordered"):
        sub = [r for r in tables["range_bounds"] if r["regime"]==phase and r["R"]==2]
        axes[2].semilogy([r["L"] for r in sub],[100*r["optimal_hi"] for r in sub],"o-",ms=3,label=phase.replace("_"," "))
    axes[2].set(title="Best stable range-two kernel",xlabel="Chain length",ylabel="Minimax response error (%)",xticks=(*SIZES,*LARGE))
    axes[2].legend(fontsize=6.5)
    fig.savefig(folder/"range.png",dpi=190)
    plt.close(fig)


def main():
    tables = {s:[] for s in ("density_errors","profiles","coefficients","mode_test","checks",
                              "range_errors","paired_gain","range_bounds","weak_orders","comparison_summary")}
    for length in SIZES:
        print(f"Density comparison L={length}",flush=True)
        compare_size(length,tables)
    for length in LARGE:
        rows = read(OUT/"ed"/f"modes_L{length}.csv")
        for phase,g in backgrounds(length).items():
            sub = sorted((r for r in rows if r["regime"]==phase),key=lambda r:int(r["mode"]))
            if [int(r["mode"]) for r in sub]!=list(range(length//2+1)) or any(float(r["g0"])!=g for r in sub):
                raise ValueError(f"Incomplete large-chain modes L={length}, {phase}")
            k = np.array([float(r["K"]) for r in sub])
            if phase=="critical":
                ref = next(r for r in read(OUT.parent/"Experiment 3"/"curvatures.csv") if int(r["L"])==length)
                for j in (0,1):
                    diff=abs(k[j]/float(ref[f"K{j}"])-1)
                    if diff>1e-9:
                        raise ArithmeticError("Critical curvature cross-check failed")
                    tables["checks"].append(dict(L=length,g0=g,quantity=f"critical_K{j}_relative",abs_difference=diff,tolerance=1e-9))
            modal_comparison(length,phase,g,k,tables["mode_test"],tables["range_bounds"])
    summarise(tables)
    folder = OUT / (".results-"+uuid4().hex)
    folder.mkdir()
    try:
        for name,rows in tables.items():
            save(folder/(name+".csv"),rows)
        figures(tables,folder)
        for result in folder.iterdir():
            result.replace(OUT/result.name)
    finally:
        for result in folder.iterdir():
            result.unlink()
        folder.rmdir()


if __name__=="__main__":
    with threadpool_limits(1):
        main()
