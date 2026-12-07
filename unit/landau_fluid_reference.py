"""Regenerate high-order curvature regression references (Python + NumPy).

The seeds are evaluated from convergent erf/erfi series at 90 decimal digits,
then recurred at that precision. This is independent of the production
Fourier-Laplace quadrature. Only the final sampled fit is double precision.
Run: python3 unit/landau_fluid_reference.py
"""
import numpy as np
from decimal import Decimal as D, getcontext
getcontext().prec = 90
PI = D('3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679')
def seed_curv(z):
    z=D(str(z)); x=(abs(z)/2).sqrt(); t=x; s=t
    for n in range(1,1300):
        t=t*(x*x if z>0 else -x*x)/n
        u=t/(2*n+1); s+=u
        if abs(u)<D('1e-87')*max(abs(s),D(1)): break
    if z>0:
        return (s*(-x*x).exp()/x, -PI.sqrt()*(-x*x).exp()/(2*x))
    return (-PI.sqrt()*(x*x).exp()*(1-2*s/PI.sqrt())/(2*x),D(0))

def exact_curv(z,P):
    z=D(str(z)); a,b=seed_curv(z); parity=P%2
    arr=np.zeros(P+3,dtype=complex)
    if parity:
        a,b=z*a-1,z*b
    arr[parity]=complex(float(a),float(b)); prev=(D(0),D(0))
    for p in range(parity,P+1,2):
        d=D((p+1)*(p+2)).sqrt(); off=D(p*(p-1)).sqrt()
        nxt=((z-2*p-1)*a-off*prev[0]-(1 if p==parity else 0), (z-2*p-1)*b-off*prev[1])
        prev=(a,b); a,b=nxt[0]/d,nxt[1]/d
        arr[p+2]=complex(float(a),float(b))
    return arr


if __name__ == '__main__':
    np.set_printoptions(precision=16)
    for P in (73, 80):
        z = np.linspace(-4, 2*(P+2), 1601) + .001
        h = np.array([exact_curv(x, P) for x in z])
        w = np.exp(-z*z/(4*(1.2*(P+2))**2))  # sqrt of fitting weight
        c = np.linalg.lstsq(w[:, None]*h[:, [P, P-2]], w*h[:, P+2], rcond=None)[0]
        print(f'P={P}: {c}')
    for z in (-3.999, 1.3, 164.001):
        print(f'm_80,m_82 at {z}: {exact_curv(z, 80)[[80,82]]}')
