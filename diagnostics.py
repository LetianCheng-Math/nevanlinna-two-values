"""Numerical stress tests for the angular lemmas. These are not a proof.
Run with Python 3, numpy and scipy. All angles are in radians.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

def kernel(q,x,t):
    # regular part after removing the chosen leading term
    r=np.exp(x)
    z=r*np.exp(1j*t)
    return np.log(abs(1-z))+sum(np.real(z**j)/j for j in range(1,q+int(x<0)))

def derivative_sum(q,s,t,r):
    p=q-int(s<0)
    den=1-2*r*np.cos(t)+r*r
    return np.sum(-s*(-1.)**np.arange(2*q)*(np.sin((p+1)*t)-r*np.sin(p*t))/den)

def convolution_check():
    # Section 6, after removal of the common exponential. Integrate
    # separately at the corners to include both tails accurately.
    for L in (2., 8., 32.):
        def f(y):
            return np.exp(-max(0., -y, y-L)/2)
        for y in (-40., -4., 0., L/2, L, L+2., L+40.):
            def integrand(t):
                return f(t)*np.exp(min(0., y-t))
            cuts = [-np.inf] + sorted(set((0., y, L))) + [np.inf]
            value = sum(quad(integrand, l, r, epsabs=1e-18)[0]
                        for l, r in zip(cuts, cuts[1:]))
            envelope = float(y > 0) + np.exp(-abs(y)/2)
            assert value <= (L+6)*envelope
            if y == L+40.:
                # The previous bound by a constant times L*f(y)
                # fails for y tending to +infinity.
                assert value > 1.e7*L*f(y)
    print('Section 6 convolution checks passed on both tails.')


def run():
    convolution_check()
    count=0
    rng=np.random.default_rng(1969)
    for q in range(1,10):
        t=(2*np.arange(2*q)+1)*np.pi/(2*q)
        signs=(-1.)**np.arange(2*q)
        # Discrete sine expansion of the derivative of the boundary vector.
        for u in np.geomspace(.005,200,51):
            v=min(u,1/u)
            left=np.sin(t)/(1-2*u*np.cos(t)+u*u)
            right=sum((v**(m-1)+(v**(2*q-m-1) if m<q else 0))*np.sin(m*t)
                      for m in range(1,q+1))/(1+v**(2*q))
            if u>1:right/=u*u
            assert max(abs(left-right))<2e-11
        radii=np.geomspace(.04,25,91)
        for s in [1,-1]:
            for r in radii:
                base=derivative_sum(q,s,t,r)
                expected=2*q*(r**(2*q-1) if s==1 else 1)/(1+r**(2*q))
                assert abs(base-expected)<2e-10
            for _ in range(16):
                xs=rng.uniform(-1.55,1.55,6)
                weights=rng.uniform(.2,1,6)*np.exp(-q*xs)
                def R(y):return sum(a*kernel(q,x,y) for a,x in zip(weights,xs))
                def B(y):return sum(a*(-1.)**j*kernel(q,x,y-j*np.pi/q) for a,x,j in zip(weights,xs,shifts))
                b=signs*R(t)
                assert min(b*np.sign(np.sin(t)))>0
                shifts=rng.integers(0,2*q,6)
                shifts[-1]=(shifts[0]+1)%(2*q)
                c=signs*B(t)
                assert np.dot(b,b)>np.dot(c,c)
                M=5000
                def calc(fun):
                    zeros=[]
                    err=0.
                    for z in t:
                        def potential(y):return M*s*np.cos(q*y)+fun(y)
                        r=brentq(potential,z-.25/q,z+.25/q)
                        zeros.append(r)
                        err+=quad(lambda y:abs(potential(y)),min(z,r),max(z,r),epsabs=1e-13)[0]/np.pi
                    return np.array(zeros),err
                beta,e1=calc(R)
                _,e2=calc(B)
                assert e2<e1
                assert abs(e1*2*np.pi*q*M/np.dot(b,b)-1)<.012
                assert min(derivative_sum(q,s,beta,r) for r in radii)>-2e-11
                count+=1
    print("Angular tests passed for",count,"mixtures, q=1..9 and both sides.")
if __name__=='__main__':run()
