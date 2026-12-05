"""Potts density functionals reconstructed from uniform finite-chain ED data."""
import numpy as np
from scipy.interpolate import CubicHermiteSpline, CubicSpline
from scipy.optimize import minimize, root


def wave(length, name):
    angle = 2*np.pi*np.arange(length)/length
    if name == "mode1":
        v = np.cos(angle+.25)
    elif name == "mode3":
        v = np.cos(3*angle-.4)
    elif name == "mixed":
        v = np.cos(angle+.25)+.62*np.sin(3*angle-.4)
    else:
        raise ValueError(name)
    v -= v.mean()
    return v/np.max(abs(v))


class Functional:
    def __init__(self, length, data):
        self.length = length
        self.g = np.array([row["g"] for row in data])
        self.r = np.array([row["r"] for row in data])
        half = np.array([[row[f"K{j}"] for j in range(length//2+1)] for row in data])
        self.inverse = CubicHermiteSpline(self.r,self.g,half[:,0],extrapolate=False)
        self.hom = CubicHermiteSpline(self.g,self.r,1/half[:,0],extrapolate=False)
        self.f = self.inverse.antiderivative()
        self.offset = data[0]["e"]+self.g[0]*self.r[0]-self.f(self.r[0])
        self.q = 2*np.pi*np.arange(length//2+1)/length
        self.delta_nodes = half-half[:,:1]
        self.delta = CubicSpline(self.r,self.delta_nodes,extrapolate=False)
        self.kernels = {"NRC": self.delta}
        self.coefficients = {}
        self.training = np.arange(2,length//2+1,2)
        for radius in (1,2):
            basis = self.basis(radius)
            train = self.training
            coeff = np.array([np.linalg.lstsq(basis[train]/k[train,None],
                                               (k[train]-k[0])/k[train],rcond=None)[0]
                              for k in half])
            if np.any(half[:,:1]+coeff@basis.T<=0):
                raise ArithmeticError("Unstable fitted uniform Hessian")
            self.coefficients[radius] = CubicSpline(self.r,coeff,extrapolate=False)

    def basis(self, radius):
        return 2*(1-np.cos(self.q[:,None]*np.arange(1,radius+1)))

    def evaluate(self, rho, field, model):
        n = self.length
        energy = np.sum(self.f(rho)+self.offset-field*rho)
        gradient = self.inverse(rho)-field
        if model in self.kernels:
            kernel = self.kernels[model]
            r = rho.mean()
            modes = np.fft.fft(rho-r)
            ix = np.minimum(np.arange(n),n-np.arange(n))
            delta = kernel(r)[ix]
            deriv = kernel(r,1)[ix]
            power = abs(modes)**2
            energy += delta @ power/(2*n)
            gradient += np.fft.ifft(delta*modes).real + deriv @ power/(2*n*n)
        elif model!="LDA":
            radius = int(model[1:])
            coeff = self.coefficients[radius]
            for d in range(1,radius+1):
                neighbor = np.roll(rho,-d)
                mean = (rho+neighbor)/2
                diff = rho-neighbor
                b = coeff(mean)[:,d-1]
                feedback = .25*coeff(mean,1)[:,d-1]*diff**2
                energy += .5*np.sum(b*diff**2)
                gradient += b*diff+feedback+np.roll(feedback-b*diff,d)
        return energy, gradient

    def solve(self, field, model):
        guess = self.hom(field)
        bounds = (self.r[0],self.r[-1])
        res = minimize(self.evaluate,guess,args=(field,model),jac=True,method="L-BFGS-B",
                       bounds=[bounds]*self.length,options=dict(ftol=1e-15,gtol=2e-13))
        # Small energy differences lose precision, so finish the Euler equation.
        fun = lambda x: self.evaluate(x,field,model)[1]
        rho = res.x
        if max(abs(fun(rho)))>1e-13:
            polished = root(fun,rho,tol=1e-12)
            rho = polished.x
        residual = max(abs(fun(rho)))
        if not (np.all((rho>bounds[0]) & (rho<bounds[1])) and residual<3e-12):
            raise ArithmeticError(f"Invalid {model} solution: {residual:g}")
        return rho,residual


def rms(a):
    return np.sqrt(np.mean(a*a))


def benchmark(chain, fn, g0, v, amplitude, models, initial, check_curvature=False):
    fields = g0+amplitude*v
    _, exact, _, _, ed_res = chain.ground(fields,initial)
    induced = rms(exact-fn.hom(g0))
    rows = []
    for model in models:
        rho,res = fn.solve(fields,model)
        err = rms(rho-exact)
        row = dict(model=model,absolute=err,relative=err/induced,induced=induced,
                   max_error=max(abs(rho-exact)),residual=res,ed_residual=ed_res)
        if check_curvature:
            h = 1e-6
            columns = [(fn.evaluate(rho+h*d,fields,model)[1]-fn.evaluate(rho-h*d,fields,model)[1])
                       /(2*h) for d in np.eye(fn.length)]
            hessian = np.array(columns)
            row["min_curvature"] = np.linalg.eigvalsh((hessian+hessian.T)/2)[0]
            if row["min_curvature"]<=0:
                raise ArithmeticError(f"{model} stationary point is unstable")
        rows.append(row)
    return rows
