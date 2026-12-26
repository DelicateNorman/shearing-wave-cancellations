"""Numerical comparison by solving the forced problem from the far trailing end."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

def reverse(h,T,tol):
    a=100/101
    h=np.atleast_1d(h)
    def quantities(x):
        k=np.hypot(x,h*2/3)
        r=1/(1+(1.5*x/h)**2)
        p=1+k*k-2*a*k+(27*r/4-6)*r
        return k,r,p
    k,r,p=quantities(T)
    # Y=y-2/K. At final x=T set y=f/P and y'=0.
    z0=np.r_[((2-3*r)/p-2)/k, 2*h*T/k**3]
    def system(x,z):
        k,r,p=quantities(x)
        Y,V=np.split(z,2)
        return np.concatenate((V/h,(4*a-2*k-p*Y)/h))
    sol=solve_ivp(system,(T,0),z0,method="DOP853",rtol=tol,atol=tol)
    if not sol.success:raise ArithmeticError(sol.message)
    return -2*np.split(sol.y[:,-1],2)[1]

if __name__=="__main__":
    rows=json.loads(Path("certificate.json").read_text())
    hh=np.array([m/1000 for m,lo,hi in rows])
    A=reverse(hh,6,3.e-10)
    B=reverse(hh,10,3.e-11)
    for (m,lo,hi),x,y in zip(rows,A,B,strict=True):
        if not (lo<x<hi and lo<y<hi and abs(x-y)<.005):raise ArithmeticError((m,x,y))
        print("Backward shots",m,format(x,".6f"),format(y,".6f"))
