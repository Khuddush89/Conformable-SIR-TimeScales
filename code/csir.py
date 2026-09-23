"""
csir.py -- core routines for the conformable SIR model on time scales.

Model (S):
    D^b S = - a S I^sigma /(S+I)
    D^b I =   a S I^sigma /(S+I) - b I^sigma
    D^b R =   b I^sigma
with the conformable delta derivative
    D^b f = p1(b,t) f + p0(b,t) f^Delta.

Conventions follow Anderson & Georgiev, "Conformable Dynamic Equations on
Time Scales" (CRC Press, 2020):

    h_p      = (p - p1)/p0                       (Hilger coefficient of p)
    E_p(t,s) = e_{h_p}(t,s)                      (conformable exponential)
    ominus_c f = -p0 (f-p1)/(p0 + mu (f-p1)) + p1
    f oplus_c g = [(f+g-p1) p0 + mu (f-p1)(g-p1)]/p0

A time scale is represented by a strictly increasing array of points; the
graininess at index n is mu_n = t_{n+1} - t_n.
"""

import numpy as np

# ----------------------------------------------------------------------
# time scales
# ----------------------------------------------------------------------


def ts_hZ(h=1.0, tmax=40.0, t0=0.0):
    """h Z : uniform graininess mu = h."""
    return t0 + h * np.arange(int(np.floor((tmax-t0)/h + 1e-12)) + 1)


def ts_quantum(q=1.2, n=40, t0=1.0):
    """q^{N_0} : mu(t) = (q-1) t."""
    return t0 * q ** np.arange(0, n + 1, dtype=float)


def ts_harmonic(n=400, t0=0.0):
    """{H_m} : vanishing graininess mu = 1/(m+1), but sup T = infinity."""
    return t0 + np.concatenate(([0.0], np.cumsum(1.0 / np.arange(1, n + 1))))


def ts_pulse(a=2.0, b=1.0, blocks=8, npts=200, t0=0.0):
    """
    Hybrid 'pulse' scale  P_{a,b} = U_m [m(a+b), m(a+b)+a].

    Returns (points, scattered) where scattered[i] is True exactly at the
    right end-points of the blocks (graininess b); all other points are
    dense (graininess -> 0 as the sampling is refined).
    """
    pts, sc = [], []
    for m in range(blocks):
        left = t0 + m * (a + b)
        seg = left + np.linspace(0.0, a, npts)
        pts.append(seg)
        s = np.zeros(npts, dtype=bool)
        s[-1] = True
        sc.append(s)
    return np.concatenate(pts), np.concatenate(sc)


# ----------------------------------------------------------------------
# conformable algebra
# ----------------------------------------------------------------------


def h_of(p, p0, p1):
    """Hilger coefficient h_p = (p - p1)/p0."""
    return (p - p1) / p0


def ominus_c(f, p0, p1, mu):
    return -p0 * (f - p1) / (p0 + mu * (f - p1)) + p1


def oplus_c(f, g, p0, p1, mu):
    return ((f + g - p1) * p0 + mu * (f - p1) * (g - p1)) / p0


def e_hilger(tpts, q):
    """
    Hilger exponential e_q(t_n, t_0) on a discrete scale:
    prod_{m<n} (1 + mu_m q_m).  q may be given at the left end points
    (n-1 values) or on the whole grid (n values, last one unused).
    """
    mu = np.diff(tpts)
    q = np.asarray(q, float)
    q = q[:-1] if q.ndim and len(q) == len(tpts) else q
    q = np.broadcast_to(q, (len(tpts)-1,))
    return np.concatenate(([1.0], np.cumprod(1.0 + mu * q)))


def E_conf(tpts, p, p0, p1):
    """Conformable exponential E_p(t_n,t_0) = e_{(p-p1)/p0}(t_n,t_0)."""
    return e_hilger(tpts, h_of(np.asarray(p, float), p0, p1))


# ----------------------------------------------------------------------
# forward solver (ground truth) -- purely discrete time scales
# ----------------------------------------------------------------------


def solve_forward(tpts, a, b, p0, p1, S0, I0, R0):
    """
    Direct forward solve of the one-step form of (S).  a, b, p0, p1 may be
    scalars or arrays sampled at the left end points.

    One step, with mu = mu_n:
        p1 S + p0 (S^s - S)/mu = -a S I^s/(S+I)
        p1 I + p0 (I^s - I)/mu =  a S I^s/(S+I) - b I^s
        p1 R + p0 (R^s - R)/mu =  b I^s
    Solve the I-equation first (it is linear in I^s), then S^s and R^s.
    """
    t = np.asarray(tpts, float)
    n = len(t)
    mu = np.diff(t)
    A = np.broadcast_to(np.asarray(a, float), (n - 1,))
    B = np.broadcast_to(np.asarray(b, float), (n - 1,))
    P0 = np.broadcast_to(np.asarray(p0, float), (n - 1,))
    P1 = np.broadcast_to(np.asarray(p1, float), (n - 1,))

    S = np.empty(n); I = np.empty(n); R = np.empty(n)
    S[0], I[0], R[0] = S0, I0, R0
    for k in range(n - 1):
        m = mu[k]
        lam = A[k] * S[k] / (S[k] + I[k])          # effective transmission
        # I-equation:  p0 I^s - p0 I + m p1 I = m (lam - B) I^s
        den = P0[k] - m * (lam - B[k])
        I[k + 1] = (P0[k] - m * P1[k]) * I[k] / den
        S[k + 1] = ((P0[k] - m * P1[k]) * S[k] - m * lam * I[k + 1]) / P0[k]
        R[k + 1] = ((P0[k] - m * P1[k]) * R[k] + m * B[k] * I[k + 1]) / P0[k]
    return S, I, R


def residual(tpts, S, I, R, a, b, p0, p1):
    """Max residual of (S) over all right-scattered steps."""
    t = np.asarray(tpts, float)
    mu = np.diff(t)
    n = len(t)
    A = np.broadcast_to(np.asarray(a, float), (n - 1,))
    B = np.broadcast_to(np.asarray(b, float), (n - 1,))
    P0 = np.broadcast_to(np.asarray(p0, float), (n - 1,))
    P1 = np.broadcast_to(np.asarray(p1, float), (n - 1,))

    DS = P1 * S[:-1] + P0 * (S[1:] - S[:-1]) / mu
    DI = P1 * I[:-1] + P0 * (I[1:] - I[:-1]) / mu
    DR = P1 * R[:-1] + P0 * (R[1:] - R[:-1]) / mu
    lam = A * S[:-1] / (S[:-1] + I[:-1])
    r1 = np.max(np.abs(DS + lam * I[1:]))
    r2 = np.max(np.abs(DI - lam * I[1:] + B * I[1:]))
    r3 = np.max(np.abs(DR - B * I[1:]))
    return max(r1, r2, r3)


# ----------------------------------------------------------------------
# closed form of Theorem 3.1
# ----------------------------------------------------------------------


def solve_closed(tpts, a, b, p0, p1, S0, I0, R0):
    """
    Closed-form solution of Theorem 3.1:
        theta   = b - a + p1,        r = I0/S0
        p(t)    = r a E_{ominus_c theta}(sigma(t),t0) / (1 + r E_{ominus_c theta}(t,t0))
        h(t)    = -p (p0 - mu p1)/(p0 + mu p)
        S       = S0 E_h(t,t0)
        I       = r E_{ominus_c theta}(t,t0) S(t)
        R       = N E_0(t,t0) - S - I
    """
    t = np.asarray(tpts, float)
    n = len(t)
    mu = np.concatenate((np.diff(t), [np.nan]))
    A = np.broadcast_to(np.asarray(a, float), (n,)).copy()
    B = np.broadcast_to(np.asarray(b, float), (n,)).copy()
    P0 = np.broadcast_to(np.asarray(p0, float), (n,)).copy()
    P1 = np.broadcast_to(np.asarray(p1, float), (n,)).copy()

    N = S0 + I0 + R0
    r = I0 / S0
    theta = B - A + P1
    om = ominus_c(theta, P0, P1, mu)                 # ominus_c theta
    Eom = E_conf(t, om, P0, P1)                      # E_{ominus_c theta}(t_n,t_0)

    # E_{ominus_c theta}(sigma(t_n), t_0) = Eom[n+1]
    Eom_sigma = np.concatenate((Eom[1:], [np.nan]))

    p = r * A * Eom_sigma / (1.0 + r * Eom)
    h = -p * (P0 - mu * P1) / (P0 + mu * p)

    S = S0 * E_conf(t, h, P0, P1)
    I = r * Eom * S
    E0 = E_conf(t, np.zeros(n), P0, P1)
    R = N * E0 - S - I
    return S, I, R, dict(theta=theta, om=om, Eom=Eom, p=p, h=h, E0=E0)


# ----------------------------------------------------------------------
# normalised (proportion) system
# ----------------------------------------------------------------------


def solve_normalised(tpts, a, b, p0, s0, i0, r0):
    """
    Forward solve of the CLASSICAL delta SIR on time scales with rescaled
    rates a/p0, b/p0:
        s^Delta = -(a/p0) s i^s/(s+i)
        i^Delta =  (a/p0) s i^s/(s+i) - (b/p0) i^s
        r^Delta =  (b/p0) i^s
    i.e. solve_forward with p1 = 0 and rates a, b, coefficient p0.
    """
    return solve_forward(tpts, a, b, p0, 0.0, s0, i0, r0)


def dense_constant(tau, a, b, p0, p1, S0, I0, R0):
    """Exact continuous flow for constant coefficients, tau >= 0."""
    tau = np.asarray(tau, float)
    ratio = I0 / S0
    c = (a - b) / p0
    log_ratio = np.log(ratio) + c * tau
    if abs(a-b) < 1e-14:
        logS = np.log(S0) - (p1 / p0 + a / p0 * ratio/(1+ratio))*tau
    else:
        logS = (np.log(S0) - p1/p0*tau + a/(a-b)*
                (np.log1p(ratio)-np.logaddexp(0, log_ratio)))
    S = np.exp(logS)
    I = np.exp(logS + log_ratio)
    R = (S0+I0+R0)*np.exp(-p1/p0*tau)-S-I
    return np.array([S, I, R])


def solve_week(tend=26.0, per_day=48, a=.55, b=.20, p0=.8, p1=.2,
               initial=(.98,.02,0.)):
    """Exact dense flow on [7k,7k+5], with exact scattered updates of size 2.
    Sampling controls plotting only, never the dynamics.
    """
    times, states, segments = [], [], []
    state=np.array(initial, float)
    k=0
    while 7*k <= tend:
        left=7*k; length=min(5.,tend-left)
        tau=np.linspace(0,length,max(2,int(np.ceil(length*per_day))+1)) if length else np.array([0.])
        Y=dense_constant(tau,a,b,p0,p1,*state)
        start=len(times); times.extend(left+tau);states.extend(Y.T)
        segments.append(slice(start,len(times)))
        if left+7>tend:break
        state=np.array(solve_forward([left+5,left+7],a,b,p0,p1,*Y[:,-1]))[:,-1]
        k+=1
    return np.array(times), np.array(states).T, segments


def quantum_example(n=60):
    """Canonical endpoint beta=1; rates rescaled to preserve a/pi0 and b/pi0."""
    t=ts_quantum(1.2,n,1.)
    a=1.25/(t*.7*np.sqrt(2*np.pi))*np.exp(-(np.log(t)-1)**2/(2*.7**2))
    b=.375*(1-np.exp(-.5*(t-.3)))
    Y=np.array(solve_forward(t,a[:-1],b[:-1],1.,0.,.6,.4,0.))
    return t,Y,a,b
