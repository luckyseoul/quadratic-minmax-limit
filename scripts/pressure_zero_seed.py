"""Locate seeds to verify with ball arithmetic."""
from math import sqrt, gamma
from scipy.special import hyp1f1
from scipy.optimize import root
def integral(z):
    v=0.75*z*z
    return hyp1f1(.25,.5,v) + sqrt(3)*gamma(.75)/gamma(.25)*z*hyp1f1(.75,1.5,v)
def parts(t):
    z=integral(complex(*t))
    return z.real,z.imag
hits=set()
for x in range(1,6):
    for y in range(1,7):
        r=root(parts,[x,y],tol=1e-12)
        if r.success and max(abs(r.fun))<1e-6:
            hits.add(tuple(round(float(a),12) for a in r.x))
print(sorted(hits))
