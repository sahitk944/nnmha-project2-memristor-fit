# Task 5 — deriving the two-state ODE

Why `model.py` solves two ODEs instead of one algebraic circuit, and how we got from one
to the other. This has to exist as a written derivation, not just as code, so here it is.

## The problem: Vm and I depend on each other

The circuit is a series resistor Rs feeding a node at voltage Vm, which has the actual
memristor and a parallel leakage resistor Rp both going from that node to ground:

```
V --[ Rs ]--+-- Vm --+--[ core memristor G(x,Vm) ]--+-- 0
             |        |                              |
             +------------------[ Rp ]---------------+
```

Three relations hold at every instant:

```
Vm = V - I*Rs
I  = Im + Vm/Rp
Im = G(x, Vm) * Vm
```

Chain them together and there's one equation in one unknown, Vm, but G is a nasty
exponential function of Vm, so it has no closed-form solution — every single point in
time would need its own root-find just to know the current. That's also an awkward
thing to have sitting inside the right-hand side of an ODE, which is exactly what drives
the state x forward.

## The fix: add a capacitor, turn the unknown into a state

Put a small capacitor Cs = 10 pF in parallel with Rs. Call vs the voltage across that
Rs‖Cs pair, so vs = V − Vm. The whole point of doing this: vs is no longer something to
solve for — it's a state, meaning whatever ODE solver we use already knows its value at
every instant, and Vm = V − vs then just falls out for free.

There are now two ways to write the current flowing into the Vm node, and they have to
agree:

- through the Rs‖Cs branch: `I = vs/Rs + Cs*dvs/dt`
- out through the memristor and Rp: `I = Im + Vm/Rp = Im + (V - vs)/Rp`

Set them equal and solve for dvs/dt:

```
dvs/dt = ( Im + (V - vs)/Rp - vs/Rs ) / Cs
```

The state equation itself doesn't change — the state was never part of the implicit
loop in the first place, it only needs Im as an input. Writing it out in full, with Im
now read off Vm = V − vs instead of needing a solve for it first:

```
dx/dt = c1 * ( exp(c2*x*Im + w_off(x)) - exp(-c3*x*Im + w_on(x)) )

with     Im     = G(x, Vm) * Vm,        Vm = V - vs
         w_off(x) = -exp( (x - xoff) * wc )
         w_on(x)  = -exp( (xon - x)  * wc )
```

`w_off` and `w_on` are just soft walls: both sit at ~0 while x is between xon and xoff,
and blow up outside that range, which kills the matching exponential and stops x from
ever leaving the window. None of that changes with the Cs substitution — the only thing
that changes is where Im's Vm comes from (a subtraction now, instead of a root-find).

So the full pair this section set out to find is:

```
dx/dt  = c1 * ( exp(c2*x*Im + w_off(x)) - exp(-c3*x*Im + w_on(x)) )
dvs/dt = ( Im + (V - vs)/Rp - vs/Rs ) / Cs

with     Im = G(x, Vm) * Vm,   Vm = V - vs
```

Two coupled, explicit first-order ODEs in (x, vs), driven by the known input V(t). No
circular dependency left: x and vs are both states the solver tracks directly, and Vm is
just a subtraction away at any instant — nothing left to solve for inside the loop.

## The starting value of vs isn't free to pick

Starting vs at 0 is tempting but wrong — that claims there's no drop across Rs at t=0,
which essentially never matches the real operating point. The capacitor would then
"discover" the correct value within about one Rs*Cs (a few nanoseconds): a fast, fake
kick to the state right at the start of the run.

The right starting value is the one where dvs/dt is already 0 at t=0, i.e. the circuit
starts at whatever its real steady operating point is. Finding it means solving the
original algebraic circuit once — at t=0 only, never inside the ODE itself:

```
V(0) = Vm + Rs * ( G(x0, Vm)*Vm + Vm/Rp )
```

solved for Vm, then `vs(0) = V(0) - Vm`. A bracketing root-finder handles this reliably
because the right-hand side only grows as Vm grows, so there's exactly one solution,
always.

## Why this needs an implicit ODE solver

`Rs*Cs = 278 Ω * 10 pF ≈ 2.8 ns`. The state itself moves over milliseconds to seconds —
about nine orders of magnitude slower. That gap is what makes the system stiff: an
explicit solver (RK45) would be forced to take steps as small as the fastest timescale
just to stay numerically stable, even across stretches where nothing fast is actually
happening, and the run would never finish in reasonable time. An implicit method (BDF,
Radau) isn't limited that way, which is why `simulate()` in `model.py` uses
`method='BDF'`.

## Result

The equation set for dx/dt and dvs/dt, and for a one-sentence reason
why adding Cs gets rid of the implicit equation are:

```
dx/dt  = c1 * ( exp(c2*x*Im + w_off(x)) - exp(-c3*x*Im + w_on(x)) )
dvs/dt = ( Im + (V - vs)/Rp - vs/Rs ) / Cs,        Im = G(x, V-vs) * (V-vs)
```

and the one-sentence reason: Cs turns Vm from an algebraic unknown that needed solving
at every instant into a plain subtraction, V(t) − vs(t), because vs is now a state the
ODE solver already carries forward on its own — the only nonlinear solve left is the
one-off starting value in the previous section, not something repeated at every step.
