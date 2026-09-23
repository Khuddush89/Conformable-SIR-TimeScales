"""Randomised one-step positivity checks, boundary and failure examples."""
import numpy as np
import csir as C
rng=np.random.default_rng(20260922)
maxerr=0.
for k in range(2000):
 mu=rng.uniform(.01,4);p0=rng.uniform(.1,1.5)
 p1=rng.uniform(0,.99)*p0/mu;b=rng.uniform(0,2)
 a=rng.uniform(0,b+.99*p0/mu)
 initial=rng.uniform(.001,1,3)
 Y=np.array(C.solve_forward([0,mu],a,b,p0,p1,*initial))
 assert np.all(np.isfinite(Y)) and np.all(Y[:,-1]>=0)
 maxerr=max(maxerr,abs(Y[:,-1].sum()-(1-mu*p1/p0)*sum(initial)))
print('2000/2000 random admissible one-step trials passed')
print(f'Maximum population-sum error: {maxerr:.3e}')
for h in [.5,1.,1.2,1.4]:
 Y=np.array(C.solve_forward([0,h],.9,.2,.8,.2,.999,.001,0))
 expected=h<.8/.7
 assert bool(np.all(Y[:,-1]>=0))==expected
 print(f'h={h}: first state {Y[:,-1]}, strict conditions hold={expected}')
# P2 equality produces S^sigma=0, rather than strict positivity.
h=.8/.7;Y=np.array(C.solve_forward([0,h],.9,.2,.8,.2,.999,.001,0))
assert abs(Y[0,-1])<1e-10
print('P2 equality: susceptible compartment reaches zero (strict positivity fails)')
