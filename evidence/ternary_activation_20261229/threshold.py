"""Search common thresholds for a ternary decision. Exploratory floats only."""
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from math import pi
import numpy as np
from scipy.special import ndtr,roots_legendre
from scipy.optimize import minimize, brentq


def setup(n,order=40):
    x,w=roots_legendre(order)
    y=(x+1)/2
    w=w/2
    reverse=np.arange(n)[::-1]
    idx=np.arange(n)
    def f(t,info=False):
        # Each seed chooses thresholds t_i and -t_{n-i-1}, t_i+t_{n-i-1} >= 0.
        # Sort by increasing t. Positive t uses only a single threshold in the mean.
        if np.any(t+t[::-1]<-1.e-10):
            raise ValueError("inconsistent")
        pos=ndtr(-t)
        rho=2*pos.mean()
        mm=2*(np.minimum(pos[:,None],pos[None,:])-np.maximum(0,pos[:,None]+pos[None,:]-1)).mean()
        kend=rho-mm
        q=np.sqrt(2/pi)*np.exp(-t*t/2).mean()
        dm=(t[:,None]-t[None,:])**2/4
        dp=(t[:,None]+t[None,:])**2/4
        def d(z):
            a=1/z[:,None,None]**2
            b=1/(2-z[:,None,None]**2)
            p=np.exp(-a*dm-b*dp)
            v=np.exp(-a*dp-b*dm)
            val=(p[:,idx,idx].mean(axis=1)+v[:,idx,reverse].mean(axis=1)
                 -(p+v).mean(axis=(1,2))) * 2/(pi*np.sqrt(2-z*z))
            return np.maximum(val,0)
        def tangent(l):
            k=kend-l*d(l*y)@w
            return (1-l*l)*d(np.array([l]))[0]-2*l*k
        l=brentq(tangent,1.e-9,.999999,xtol=2e-10)
        z=y*l
        vals=d(z)
        kc=kend-l*vals@w
        g=(np.sqrt(max(0,(1-l*l)*kc))+l*np.sqrt(2*z*vals)@w)*q
        if info:
            return dict(n=n, thresholds=t.tolist(), l=l, rho=rho, second=mm,
                        kc=kc, q=q, g=g, gperrho=g/rho, limit=q*np.sqrt(kend)/rho)
        return -g/rho
    return f

def run(job):
    n,seed=job
    rng=np.random.default_rng(seed)
    x=np.linspace(.5/n,1-.5/n,n)
    t=x/.37
    if seed: t=t+rng.normal(0,.015,n)
    f=setup(n,24)
    opt=minimize(f,t,method='L-BFGS-B',bounds=[(.0001,4.)]*n,
                 options={'ftol':1e-12,'maxiter':80,'maxls':10})
    ans=setup(n,120)(np.sort(opt.x),True)
    return ans
if __name__=='__main__':
    import json
    jobs=[(n,0) for n in [2,3,4,5,6,8,10,12,16,20,24,32]]
    with ProcessPoolExecutor(max_workers=10) as pool:
        for out in pool.map(run,jobs):
            print(json.dumps(out),flush=True)
