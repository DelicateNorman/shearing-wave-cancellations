"""Rigorous nonzero tests for the even projection at Q=101/100."""
from flint import arb as B, arb_series as S,ctx
ctx.prec=288
N=80
ctx.cap=N+3
c=B(2)/3
a=B(100)/101

def need(test):
    if not test:raise ArithmeticError("invalid or inconclusive enclosure")

def step(t,d,h,H,V,J):
    # Exact Taylor recurrence for H'' = -P H; accumulate f H by multiplication.
    z=S([t,1])
    W=z*z+c*c
    K=h*W.sqrt()
    r=c*c/W
    P=1+K*K-2*a*K+B(27)/4*r*r-6*r
    f=(2-3*r)/K
    p=[P[i] for i in range(N)]
    b=[H,V]
    for j in range(N):
        b.append(-sum(p[i]*b[j-i] for i in range(j+1))/((j+1)*(j+2)))
    Y=S(b)
    I=(f*Y).integral()
    A=D=R=B(0)
    for j in range(N,-1,-1):
        A=A*d+b[j]
        D=D*d+(j+1)*b[j+1]
        R=R*d+I[j]
    # The Cauchy disk avoids both singularities t=±i c.
    rho=B(1) if t>=2 else B(1)/4
    w=(t*t+c*c).sqrt()
    need(w>rho and rho>d and d>0)
    rmax=(c/(w-rho))**2
    M=((1+h*(w+rho))**2+6*rmax+ B(27)/4*rmax**2).sqrt()
    fmax=(2+3*rmax)/(h*(w-rho))
    err=(abs(H)+abs(V)/M)*(M*rho).exp()*(d/rho)**(N+1)/(1-d/rho)
    e=B(0,1)*err
    return A+e,D+M*e,J+R+rho*fmax*e

def _bound(m):
    need(type(m) is int and 30<=m<=150)
    h=B(m)/1000
    T=(3000+m-1)//m
    H,V,J=B(2),B(0),B(0)
    t=B(0)
    for i in range(64+8*(T-2)):
        d=B(1)/(32 if i<64 else 8)
        H,V,J=step(t,d,h,H,V,J)
        t+=d
    need(t==T and T*m>=3000)
    K=h*(t*t+c*c).sqrt()
    r=(c*h/K)**2
    P=1+K*K-2*a*K+B(27)/4*r*r-6*r
    f=(2-3*r)/K
    need(K>B(29)/10 and P>0 and f>0)
    E=(H*H+V*V/P).sqrt()
    return J+f*V/P+B(0,1)*3*f*E/P.sqrt()

from functools import lru_cache
import json
from pathlib import Path
_bound=lru_cache(None)(_bound)
def enclose(m):
    need(type(m) is int and 30<=m<=150)
    return _bound(m)

def check(rows):
    need(type(rows) is list and len(rows)==5)
    last=0
    for i,row in enumerate(rows):
        need(type(row) is list and len(row)==3 and all(type(y) is int for y in row))
        m,lo,hi=row
        need(m>last and lo<hi and (lo>0 if i%2==0 else hi<0))
        A=enclose(m)
        need(lo<A and A<hi)
        last=m
    return True

if __name__=='__main__':
    from copy import deepcopy
    rows=json.loads(Path("certificate.json").read_text())
    check(rows)
    for m,lo,hi in rows:print("h =",m,"/1000, signed projection in",(lo,hi))
    bad=[None,[],rows[::-1],rows[1:],rows+[rows[0]]]
    for j,x in enumerate([True,40.,0,"40",None,151,29,45]):
        b=deepcopy(rows); b[0][0]=x;bad.append(b)
    for j,(m,lo,hi) in enumerate(rows):
        b=deepcopy(rows);b[j]=[m,-hi,-lo];bad.append(b)
        b=deepcopy(rows);b[j]=[m,lo+10,hi+10];bad.append(b)
        b=deepcopy(rows);b[j][1]=False;bad.append(b)
    for r in bad:
        try:check(r)
        except ArithmeticError:continue
        raise ArithmeticError("invalid certificate accepted")
    print(len(bad),"altered records rejected")
