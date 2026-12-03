# The Kick potentials (deprecated)

> **Deprecated.** The Kick potentials (`KickMorse`, `KickWF`,
> `KickQuintic`), their coordination penalty and the `KickStates` sampler
> will be removed in a later version. They still work and are still
> tested. Do not start new work on them.

The Kick potentials are a reactive model of NO2 dimerisation built from
point particles: a pair potential with a bond well, a barrier and a
dispersion well, plus a many-body coordination penalty that allows one
bond per particle. They are "Potential 1" of the pair potential
explorer, [potential-explorer.html](potential-explorer.html) (open it in
a browser; it also tunes the dimerisation, KickSum and KickScaled, which
exist only on that page).

Related pages:

- The input keys: [input reference](../input-reference.md#components-and-potentials).
- How the Monte Carlo moves keep the coordination numbers and the
  penalty energy: [coordination.md](coordination.md).
- The monomer and dimer samplers (`Sampling.KickStates`):
  [dimer-sampling.md](dimer-sampling.md).

## The pair part

The Kick potentials join a bond well (minimum `-BondDepth` at
`BondDistance`) and a Wang-Frenkel dispersion well (`Epsilon`, `Sigma`,
`Cutoff`) through a barrier (`BarrierHeight` at `BarrierSigma`) with C²
quintic segments. The three variants differ in the bond well:

| Potential | Bond well | Joined by |
|-----------|-----------|-----------|
| `KickMorse` | Morse | quintic Hermite segments in `r`; the barrier curvature `BarrierCurvature` defaults to the middle of the range that keeps both segments monotonic |
| `KickWF` | Wang-Frenkel | as `KickMorse` |
| `KickQuintic` | a core $-\epsilon_b + A \left((r_b/r)^6 - 1\right)^2$ ($\epsilon_b$ = `BondDepth`, $r_b$ = `BondDistance`) | quintics in $r^2$ whose curvatures follow from the energies; needs no square root |

Every pair part combines with every penalty below.

## The coordination penalty

```math
n_i = \sum_{j \neq i} s(r_{ij}), \qquad
s(r) = 1 - S(t), \qquad
S(y) = y^3 \left(10 - 15 y + 6 y^2\right), \qquad
t \text{ clamped to } [0, 1]
```

```math
t = \begin{cases}
  \dfrac{r - r_s}{w} + 1 & \texttt{SwitchVariable} = \texttt{R} \\[2ex]
  \dfrac{r^2 - r_\text{in}^2}{r_s^2 - r_\text{in}^2}, \quad r_\text{in} = r_s - w & \texttt{SwitchVariable} = \texttt{R2} \text{ (no square root)}
\end{cases}
```

```math
E_c = \lambda \sum_i \left[P(n_i) - P(0)\right], \qquad x = n - 1
```

```math
P(n) = \begin{cases}
  \tfrac{1}{2}\, x^2 \left(1 + \tanh(x/\delta)\right) & \texttt{PenaltyGate} = \texttt{Tanh} \\[1ex]
  x^2\, S(y), \quad y = x/\delta \text{ clamped to } [0, 1] & \texttt{Smoothstep}\text{: 0 up to } n = 1,\ x^2 \text{ from } n = 1 + \delta \\[1ex]
  \dfrac{\max(x, 0)^3}{\max(x, 0) + \delta} & \texttt{CubicHinge}\text{: 0 up to } n = 1
\end{cases}
```

| Symbol | Input key |
|--------|-----------|
| $r_s$ | `SwitchCutoff` |
| $w$ | `SwitchWidth` |
| $\lambda$ | `CoordinationStrength` |
| $\delta$ | `PenaltyWidth` |

$s = 1$ below $r_s - w$ and $s = 0$ beyond $r_s$.

## Checks and warnings

Only what cannot be built is refused: the extrema out of order, a
cut-off not beyond `Sigma`, a `SwitchCutoff` beyond `Cutoff`, or
non-positive sizes. A potential with extra extrema, a barrier below a
well, a curvature that bends a segment back, or a bond the switch does
not count fully is legal. The run starts and prints a `Warning Kick !!!`
per issue (including the positions of any extra extrema); it is up to
the user to stop it.

## Runs with Kick

- A Kick run has a single component.
- Its initial configuration places separated monomers and dimers: the
  ideal monomer-dimer equilibrium, or `InitialDimerFraction`.
- Monte Carlo and molecular dynamics both work. The molecular dynamics
  forces include the coordination penalty.
- Examples: [kick-morse.json](../../examples/kick-morse.json),
  [kick-wf.json](../../examples/kick-wf.json),
  [kick-quintic.json](../../examples/kick-quintic.json).
- Open issues: [BUGGS.md](../BUGGS.md), section 1.
