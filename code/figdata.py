"""
figdata.py -- the numerical content of every figure, computed with csir.py.

This module is deliberately separate from the plotting code: figures.py only
decides how the data look, never what the data are. Each builder returns a
dict whose keys and arrays match the published NPZ files exactly, so a
restyling of the figures cannot change a single plotted number.

Run directly to compare against a reference directory of NPZ files:

    python figdata.py ../figures
"""
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import minimize_scalar

import csir as C


# ----------------------------------------------------------------------
# Example 5.1  --  T = Z
# ----------------------------------------------------------------------
def data_discrete():
    t = C.ts_hZ(1, 16)
    Y = np.array(C.solve_forward(t, .4, .2, .8, .2, .8, .2, 0))
    N = .75 ** t
    return dict(t=t, populations=Y, fractions=Y / N, total=N)


# ----------------------------------------------------------------------
# Example 5.2  --  weekday/weekend scale, exact dense flow + exact jumps
# ----------------------------------------------------------------------
def data_week():
    t, Y, segs = C.solve_week()
    N = Y.sum(axis=0)
    return dict(t=t, populations=Y, fractions=Y / N, total=N), segs


def week_peak():
    """Peak of the infected fraction on the second dense block (t in [7,12])."""
    y5 = C.dense_constant(5, .55, .2, .8, .2, .98, .02, 0)
    y7 = np.array(C.solve_forward([5, 7], .55, .2, .8, .2, *y5))[:, -1]

    def frac(u):
        y = C.dense_constant(u, .55, .2, .8, .2, *y7)
        return y[1] / sum(y)

    opt = minimize_scalar(lambda u: -frac(u), bounds=(0, 5), method='bounded')
    return 7 + opt.x, -opt.fun


def week_jump():
    """State fractions on both sides of the first weekend gap."""
    y5 = C.dense_constant(5, .55, .2, .8, .2, .98, .02, 0)
    y7 = np.array(C.solve_forward([5, 7], .55, .2, .8, .2, *y5))[:, -1]
    return y5 / y5.sum(), y7 / y7.sum()


# ----------------------------------------------------------------------
# Example 5.3  --  quantum scale q = 1.2
# ----------------------------------------------------------------------
def data_quantum():
    t, Y, a, b = C.quantum_example(42)
    eff = a * Y[0] / (Y[0] + Y[1])
    return dict(t=t, populations=Y, transmission=a, removal=b, effective=eff)


# ----------------------------------------------------------------------
# Example 5.4  --  role of the conformable order on T = Z
# ----------------------------------------------------------------------
BETAS = [.55, .65, .75, .85, .95, 1.]


def data_beta():
    t = C.ts_hZ(1, 30)
    prev, surv = [], []
    for beta in BETAS:
        Y = np.array(C.solve_normalised(t, .55, .12, beta, .99, .01, 0))
        prev.append(Y[1])
        surv.append((1 - (1 - beta) / beta) ** t)
    return dict(t=t, beta=BETAS, prevalence=prev, survival=surv)


# ----------------------------------------------------------------------
# Positivity demonstration on h Z
# ----------------------------------------------------------------------
HS = [.5, 1., 1.2, 1.4]


def data_positivity():
    out = {}
    for j, h in enumerate(HS):
        t = np.arange(0, 14 + 1e-9, h)
        Y = np.array(C.solve_forward(t, .9, .2, .8, .2, .999, .001, 0))
        N = (1 - .25 * h) ** np.arange(len(t))
        out[f't_{j}'] = t
        out[f'prevalence_{j}'] = Y[1] / N
    return out


BUILDERS = {
    'fig1_discrete':   lambda: data_discrete(),
    'fig2_weekscale':  lambda: data_week()[0],
    'fig3_quantum':    lambda: data_quantum(),
    'fig4_beta':       lambda: data_beta(),
    'fig5_positivity': lambda: data_positivity(),
}


def compare(ref_dir, rtol=1e-13, atol=1e-14):
    """Compare every builder against the NPZ files in ref_dir."""
    ref_dir = Path(ref_dir)
    ok = True
    for name, build in BUILDERS.items():
        ref = np.load(ref_dir / f'{name}.npz', allow_pickle=True)
        new = {k: np.asarray(v, float) for k, v in build().items()}
        if set(ref.files) != set(new):
            print(f'  [FAIL] {name}: keys differ {sorted(ref.files)} vs {sorted(new)}')
            ok = False
            continue
        worst = 0.0
        for k in ref.files:
            a, b = np.asarray(ref[k], float), new[k]
            if a.shape != b.shape or not np.allclose(a, b, rtol=rtol, atol=atol):
                print(f'  [FAIL] {name}:{k}')
                ok = False
            else:
                worst = max(worst, float(np.max(np.abs(a - b))) if a.size else 0.0)
        print(f'  [{"PASS" if ok else "FAIL"}] {name:<16s} max |new-ref| = {worst:.2e}')
    return ok


if __name__ == '__main__':
    ref = sys.argv[1] if len(sys.argv) > 1 else '../figures'
    sys.exit(0 if compare(ref) else 1)
