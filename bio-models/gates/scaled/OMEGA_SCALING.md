# System-size scaling (Omega)

**One of the goals of this project is to figure out how many molecules are enough for a biological circuit to work reliably?**
To answer that, we need to change the *number of molecules* in a circuit while keeping the circuit's *behaviour* the same. PArameter Omega (Ω) allows us to do this and is used in models found at gates/scaled/.

## The OMEGA

Omega is the **number of molecules that correspond to one unit of normalised concentration**.

```text
N = Omega * x        N = molecule count,  x = normalised concentration
x = N / Omega
P_norm = P / Omega   (P is molecule count, P_norm is the normalised concentration)
```

Example: if a species has normalised concentration `x = 5`:

| Omega | Molecule count N = Omega * x |
|------:|-----------------------------:|
| 1     | 5                            |
| 10    | 50                           |
| 100   | 500                          |

The normalised concentration is **5 in all three systems**. Only the number of molecules differs.
With `Omega = 1`, count and concentration are the same number (`N = 1 * x = x`), so `Omega = 1` is the original baseline model.

> Omega is an abstract scaling factor. It is **not** a calibrated physical volume, so we make no claims about real cell-scale molecule counts.

## Why its needed - for Gillespie algorithn

The stochastic (Gillespie) simulator works on **discrete molecule counts**. Each event adds or removes exactly one molecule. The randomness of these events **matters more in a small system** than in a large one: one degradation event removes 1 of 5 molecules (a big change) or 1 of 500 (a tiny change).

To study this fairly we must vary the number of molecules **without changing what the circuit does**. 

Omega scales the system in a controlled way: the deterministic (ODE) behaviour of the normalised concentrations stays the same for every Omega, and only the amount of molecular noise changes.

## How it is applied

For a simple gate, the baseline concentration model is

```text
dx/dt = f(x) - delta * x
```

In the scaled count model:

| Reaction    | Propensity (event rate)   | Uses Omega? |
|-------------|---------------------------|-------------|
| Production  | `Omega * f(N / Omega)`    | **Yes**     |
| Degradation | `delta * N`               | No          |

**Production** does not depend on how many P molecules already exist. It depends on the inputs (for example A and B in the AND gate). A bigger system has to be told to produce proportionally more, and that is what `Omega *` does.

**Degradation** is `delta * P`, and P is the molecule count. Twice the molecules means twice the degradation automatically, so no Omega is needed. As its already calculated in respect to molecule count.

Dividing the count equation by Omega recovers the original concentration equation, which is why the normalised behaviour is unchanged.

Furthermore, Other rules we follow:

- **Inputs are clamped and stay normalised** (`A`, `B`, `R`, IPTG are not scaled). This isolates the *internal* noise of the circuit.
- **Regulatory (Hill) terms use normalised values**, for example `PZ / Omega` in the repressilator, so thresholds such as `Kd` and `KM` keep their meaning.
- **Initial counts** are set as `round(Omega * x0)`.
- **Outputs are reported as normalised values** (`P / Omega`) so different Omega values can be compared on the same axis.

### Example: AND gate

```antimony
J1: -> P; Omega * (alpha * ((A/Kd)^n / (1 + (A/Kd)^n)) * ((B/Kd)^n / (1 + (B/Kd)^n)) + alpha0);
J2: P -> ; delta * P;
P_norm := P / Omega;
Omega = 1;
```

With production 20 and degradation 1, the steady-state count is `20 * Omega`, but the normalised concentration is 20 for every Omega.

## Using Omega from Python

Set Omega **after** `resetToOrigin()`, and set the initial counts consistently:

```python
r.resetToOrigin()
r["Omega"] = omega
r["P"] = round(omega * x0)
```

Always report the typical molecule counts alongside Omega.

## Scaled models

Can be found in `bio-models/gates/scaled/`

The baseline models in `bio-models/gates/baseline/` are kept unchanged so the published equations and our adaptations stay distinguishable.

## Editing `.ant` files in VS Code

Models are written in [Antimony](https://tellurium.readthedocs.io/en/latest/antimony.html), to edit .ant files efficiently use the vs code extension `VSCode-Antimony`.