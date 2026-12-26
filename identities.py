"""Symbolic checks, constant enclosure, direct real integrations of Weber moments."""
import sympy as s
from flint import arb,ctx
from scipy.integrate import solve_ivp
from math import sqrt,exp,pi,atan
ctx.prec=180
c=arb(2)/3
C=4*c*(c.bessel_k(1)+2*c.bessel_k(0))
offset=2/(arb.pi()**2)*(2*arb(6).sqrt()/C).log()
print("Core constant",C.str(22),"offset",offset.str(20))
if not (C>arb("6.71870002202324") and C<arb("6.71870002202325")):raise ArithmeticError(C)
t,h,a,z,r=s.symbols("t h a z r",positive=True)
c=s.Rational(2,3)
w=s.sqrt(t*t+c*c)
K=h*w
R=c*c/(w*w)
P0=1+s.Rational(27,4)*R**2-6*R
P=P0+K*K-2*a*K
A=(t*s.sin(t)+2*c*s.cos(t))/w
B=(t*s.cos(t)-2*c*s.sin(t))/w
def zero(y):
    if s.simplify(y)!=0:raise ArithmeticError(y)
for y in [A,B]:zero(y.diff(t,2)+P0*y)
zero(A*B.diff(t)-A.diff(t)*B+1)
zero((2/K).diff(t,2)+P*(2/K)-(2-3*R)/K-2*K+4*a)
for k in (0,1):
    G=z**k*s.exp(-r*z*z)
    zero(G.diff(z,2)-((4*r*r)*z*z-(2+4*k)*r)*G)
print("Swing solutions, Wronskian, removed forcing and both Gaussian test equations passed.")

worst=0.
for lam in [0,1,4,12]:
    for s0 in [.4,1.25]:
        def fun(z,v):
            E,U,O,V,I,J=v
            P=z*z+lam
            d=2*exp(-s0*z*z)
            return U,-P*E,V,-P*O,d*E,d*z*O
        S=solve_ivp(fun,(0,13),[1.,0.,0.,1.,0.,0.],method='DOP853',rtol=5.e-13,atol=2.e-14)
        if not S.success:raise ArithmeticError(S.message)
        for k in (0,1):
            exact=sqrt(2*pi)*(1+4*s0*s0)**(-.25-k*.5)*exp(-lam*.5*atan(.5/s0))
            worst=max(worst,abs(S.y[4+k,-1]-exact))
if worst>1.e-11:raise ArithmeticError(worst)
print("16 independent damped Weber comparisons agree within 1e-11.")
