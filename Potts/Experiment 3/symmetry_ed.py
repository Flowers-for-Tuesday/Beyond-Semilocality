"""Exact Q=0, charge-conjugation-even orbit basis for the periodic Potts ring.

Translation resolves the two required momentum blocks of the homogeneous chain.
All operations use binary64 and PyTorch's CSR product on CUDA or the CPU.
"""
import math

import numpy as np
import torch


class OrbitChain:
    def __init__(self, length, device):
        self.L, self.device = length, device
        steps = length
        # Make the Q=0 digit and charge conjugation cheap to look up in chunks.
        split = 3**((length+1)//2)
        small = torch.arange(split, dtype=torch.int32, device=device)
        neg = torch.zeros_like(small)
        charge = torch.zeros_like(small)
        for j in range((length+1)//2):
            digit = small // (3**j) % 3
            neg += (-digit % 3)*(3**j)
            charge += digit
        def conjugate(x):
            return neg[(x//split).long()]*split+neg[(x%split).long()]
        def rotate(x):
            return x//3+(x%3)*(3**(length-1))
        def chunks(count):
            for first in range(0,count,131072):
                yield slice(first,min(first+131072,count))
        chunk_reps = []
        num_labels = 3**(length-1)
        for s in chunks(num_labels):
            label = torch.arange(s.start,s.stop,device=device,dtype=torch.int32)
            x = 3*label+(-(charge[(label%split).long()]+charge[(label//split).long()])%3)
            cx = conjugate(x)
            canonical = x <= cx
            a,b = x,cx
            for _ in range(1,steps):
                a,b = rotate(a),rotate(b)
                canonical &= (x<=a) & (x<=b)
            chunk_reps.append(x[canonical])
        reps = torch.cat(chunk_reps)
        del chunk_reps
        self.size = len(reps)
        orbit = torch.empty(num_labels,device=device,dtype=torch.int32)
        periods = torch.full_like(reps,steps)
        for s in chunks(self.size):
            x = reps[s]
            a,b = x,conjugate(x)
            ids = torch.arange(s.start,s.stop,device=device,dtype=torch.int32)
            per = periods[s]
            for j in range(steps):
                if j:
                    per.copy_(torch.where(((a==x)|(b==x)) & (per==steps),j,per))
                orbit[(a//3).long()] = ids*steps+j
                orbit[(b//3).long()] = ids*steps+j
                a,b = rotate(a),rotate(b)
        self.periods = periods
        weight = (periods*2).double()
        weight[0] = 1
        self.norm = weight.sqrt()
        self.sites = torch.empty((self.size,length),device=device,dtype=torch.float64)
        self.codes = torch.empty((self.size,2*length),device=device,dtype=torch.int32)
        for s in chunks(self.size):
            x = reps[s]
            digits = [x//(3**j)%3 for j in range(length)]
            for j,a in enumerate(digits):
                k = (j+1)%length
                b = digits[k]
                self.sites[s,j] = (a==0).double()*1.5-.5
                for pos,sign in enumerate((-1,1)):
                    neighbor = x+((a+sign)%3-a)*(3**j)+((b-sign)%3-b)*(3**k)
                    self.codes[s,2*j+pos] = orbit[(neighbor//3).long()]
        self.transverse = self.sites.sum(1)
        self.cols = (self.codes//steps).flatten()
        self.ptr = torch.arange(self.size+1,device=device,dtype=torch.int32)*(2*length)
        self.steps = steps

    def bonds(self, mode):
        """Row at representative a gets sqrt(w_a/w_b) exp(i q shift) from b."""
        dtype = torch.complex128 if mode and 2*mode!=self.L else torch.float64
        q = 2*np.pi*mode/self.L
        angle = torch.arange(self.steps,device=self.device,dtype=torch.float64)*q
        phase = torch.polar(torch.ones_like(angle),angle) if dtype==torch.complex128 else angle.cos()
        allowed = (mode*self.periods % self.L)==0
        values = torch.empty(self.codes.shape,device=self.device,dtype=dtype)
        for first in range(0,self.size,32768):
            s = slice(first,first+32768)
            code = self.codes[s]
            target = (code//self.steps).long()
            values[s] = (-.5*self.norm[s,None]/self.norm[target] *
                         phase[(code%self.steps).long()]*allowed[s,None]*allowed[target])
        return torch.sparse_csr_tensor(self.ptr,self.cols,values.flatten(),
                                       size=(self.size,self.size),device=self.device)

    def mode_operator(self, mode):
        pos = torch.arange(self.L,device=self.device,dtype=torch.float64)
        angle = -2*np.pi*mode*pos/self.L
        real = self.sites @ angle.cos()
        if mode and 2*mode!=self.L:
            real = torch.complex(real,self.sites @ angle.sin())
        return real*((mode*self.periods % self.L)==0)


def dot(a,b):
    return torch.vdot(a,b).real


def ground(bonds, diagonal, initial, tolerance=3e-13):
    """Restarted, fully reorthogonalized Rayleigh-Ritz iterations."""
    psi = initial/torch.linalg.vector_norm(initial)
    for cycle in range(40):
        basis = torch.empty((24,len(psi)),dtype=psi.dtype,device=psi.device)
        projected = np.zeros((24,24))
        for j in range(24):
            basis[j].copy_(psi)
            hp = bonds @ psi + diagonal*psi
            block = basis[:j+1]
            coeff = block @ hp
            vec = hp-coeff @ block
            correction = block @ vec
            vec -= correction @ block
            projected[:j+1,j] = (coeff+correction).cpu().numpy()
            projected[j,:j+1] = projected[:j+1,j]
            norm = torch.linalg.vector_norm(vec).item()
            if norm < tolerance or j==23 or (j>=3 and j%4==3):
                eig,u = np.linalg.eigh(projected[:j+1,:j+1])
                if abs(u[-1,0])*norm < tolerance or j==23:
                    psi = torch.as_tensor(u[:,0].copy(),device=psi.device) @ block
                    psi /= torch.linalg.vector_norm(psi)
                    en = dot(psi,bonds @ psi+diagonal*psi).item()
                    res = torch.linalg.vector_norm(bonds @ psi+(diagonal-en)*psi).item()
                    if res<tolerance*2:
                        return en,psi,res
                    break
            psi = vec/norm
    raise ArithmeticError(f"Ground-state residual {res:g}")


def projected_solve(bonds, diagonal, energy, rhs, psi=None, tol=2e-13):
    """Untruncated resolvent action on one source; recheck the true residual."""
    def apply(v):
        y = bonds @ v+(diagonal-energy)*v
        if psi is not None:
            y += psi*dot(psi,v)
        return y
    x = torch.zeros_like(rhs)
    r = rhs.clone()
    p = r.clone()
    rr = dot(r,r)
    threshold = tol*max(1.,math.sqrt(rr.item()))
    for k in range(500):
        hp = apply(p)
        step = rr/dot(p,hp)
        x += step*p
        r -= step*hp
        rr_new = dot(r,r)
        if math.sqrt(rr_new.item())<threshold:
            residual = torch.linalg.vector_norm(rhs-apply(x)).item()
            if residual<3*threshold:
                return x,residual
            r = rhs-apply(x)
            p = r.clone()
            rr = dot(r,r)
        else:
            p = r+(rr_new/rr)*p
            rr = rr_new
    raise ArithmeticError("Response iteration did not converge")
