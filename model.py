"""
model.py -- the compact memristor model itself (task 6), built on top of the two-state
ODE derived in ODE_derivation.md (task 5).

Circuit: a series resistor Rs feeds a node at voltage Vm, which has the actual memristor
G(x,Vm) and a parallel leakage resistor Rp both going from that node to ground. Task 5
puts a small capacitor Cs across Rs to kill an implicit loop that would otherwise sit
between Vm and I -- see ODE_derivation.md for why that loop exists and how Cs removes
it. With Cs in place:

    V --+--[ Rs ]--+-- Vm --+--[ memristor G(x,Vm) ]--+-- 0
        |          |        |                         |
        +---[ Cs ]-+        +-----------[ Rp ]---------+

    vs  = voltage across Rs (and Cs) = V - Vm
    Im  = G(x, Vm) * Vm        current through the memristor itself
    I   = Im + Vm/Rp           total current out of the device

and the two states (x, vs) move according to:

    dx/dt  = f(x, Im)
    dvs/dt = ( Im + (V - vs)/Rp - vs/Rs ) / Cs

simulate() below sets this up and hands it to scipy's solve_ivp.

Model and parameters are from Schroedter et al., "SPICE Compact Model for an Analog
Switching Niobium Oxide Memristor," IEEE MOCAST 2022.
"""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# ------------------------------------------------------------------ parameters
# Published numbers for the 50 um device. Cs and x0 are the task-5/6 additions on top:
# Cs is the helper capacitor, x0 is the state the device is assumed to start from.
P50 = dict(
    Ar=4.7447e-8, As=1.1253e-8, Br=2.6831, Bs=9.3348,    # conduction: A [S], B [1/sqrt(V)]
    c1=2.9457e-4, c2=57414.0, c3=11103.0,                # state dynamics: c1 [1/s], c2,c3 [1/A]
    wc=1000.0, xon=0.1, xoff=0.284,                      # soft window keeping x inside [xon, xoff]
    Rp=8e6, Rs=278.0,                                    # parallel / series resistor [ohm]
    Cs=10e-12, x0=0.1,
)

_EXP_MAX = 600.0   # exp(600) ~ 1e260 -- enough headroom that a bad parameter guess (e.g.
                    # during a later fit) overflows to "huge" instead of crashing outright


def _exp(a):
    return math.exp(min(a, _EXP_MAX))


def sgn(v):
    return 1.0 if v > 0 else (-1.0 if v < 0 else 0.0)


# ------------------------------------------------------------------ the two model equations (task 6)
def G(x, Vm, p):
    """Conductance of the memristor core. Two Poole-Frenkel-like terms: the first (Ar) is
    the one that actually remembers x, and it only matters while resetting (Vm > 0). The
    second (As) covers the set side (Vm < 0) and barely depends on the state at all."""
    s, a = sgn(Vm), abs(Vm)
    return (p['Ar'] * x * _exp(p['Br'] * s * math.sqrt(a / x))
            + p['As'] * x * _exp(-p['Bs'] * s * math.sqrt(a)))


def xdot(x, Im, p):
    """How fast the state moves, given the current already flowing through the core
    (Im = G(x,Vm)*Vm). Positive Im (resetting) pushes x up, negative Im (setting) pushes
    it down. w_off/w_on are soft walls: ~0 inside [xon, xoff], and blown up outside it, so
    the matching exponential dies off and x can never actually leave the window."""
    w_off = -_exp((x - p['xoff']) * p['wc'])
    w_on = -_exp((p['xon'] - x) * p['wc'])
    return p['c1'] * (_exp(p['c2'] * x * Im + w_off) - _exp(-p['c3'] * x * Im + w_on))


def _consistent_vs0(x0, V0, p):
    """Starting value for vs such that dvs/dt = 0 right at t=0. Skip this and start vs at
    0 instead, and the very first instant looks like the capacitor has no charge on it at
    all -- a fake transient a few ns long kicks the state before the real simulation even
    gets going. Finding the right value means solving the plain algebraic circuit once
    (the same Vm-vs-I loop task 5 removes everywhere else), but only once, at t=0, not at
    every ODE step, so it costs nothing."""
    if V0 == 0.0:
        return 0.0
    f = lambda vm: vm + p['Rs'] * (G(x0, vm, p) * vm + vm / p['Rp']) - V0
    lo, hi = (0.0, V0) if V0 > 0 else (V0, 0.0)
    Vm0 = brentq(f, lo, hi, xtol=1e-15, rtol=1e-13)
    return V0 - Vm0


def _rhs(t, y, vfun, p):
    """The two-state ODE from ODE_derivation.md, written the way solve_ivp wants it."""
    x, vs = float(y[0]), float(y[1])        # plain floats: math.* beats numpy for scalars
    Vm = vfun(t) - vs
    Im = G(x, Vm, p) * Vm
    return [xdot(x, Im, p),
            (Im + Vm / p['Rp'] - vs / p['Rs']) / p['Cs']]


# ------------------------------------------------------------------ public interface (task 6)
def simulate(t, V, p, x0=None, method='BDF', rtol=1e-6, atol=(1e-9, 1e-9), max_step=None):
    """Run the model on a voltage waveform given as samples (t, V), linearly interpolated
    between them. Returns (x, I, sol): the state and the device current at those sample
    times, plus the raw solve_ivp result in case something needs debugging.

    Use 'BDF' (or 'Radau'/'LSODA') because this is a stiff system: Rs*Cs is a few
    nanoseconds, the state itself moves over milliseconds to seconds, and a plain
    explicit solver like RK45 would grind down trying to resolve the fast part. max_step
    defaults to the smallest gap in t, so the solver can't take one big step straight over
    a fast voltage ramp and simply miss it."""
    t = np.asarray(t, float)
    V = np.asarray(V, float)
    x0 = p['x0'] if x0 is None else x0
    if max_step is None:
        max_step = max(float(np.min(np.diff(t))), 1e-12)
    vfun = lambda tt: float(np.interp(tt, t, V))
    vs0 = _consistent_vs0(x0, V[0], p)
    sol = solve_ivp(_rhs, (t[0], t[-1]), [x0, vs0], t_eval=t, args=(vfun, p),
                    method=method, rtol=rtol, atol=atol, max_step=max_step)
    if not sol.success:
        raise RuntimeError('solve_ivp failed: ' + sol.message)
    x, vs = sol.y
    Vm = V - vs
    Im = np.array([G(xi, vi, p) * vi for xi, vi in zip(x, Vm)])
    I = Im + Vm / p['Rp']
    return x, I, sol
