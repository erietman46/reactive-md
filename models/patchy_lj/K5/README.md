# The K5 family: constant K = 5 sigma^3, dW = 6.5 to 10 kT

Stage 1, Tasks 1.1 and 1.2. Every member has the geometry of the
single-bond model ([../README.md](../README.md)) and differs only in the bond
depth $\epsilon_b$ and the hump height $u_h$, solved so that at $T^* = 1$

- the association constant $K = 2\pi\int_0^{\bar r} r^2 e^{-w(r)/kT}\,dr$
  is 5 $\sigma^3$, and
- the PMF barrier $\Delta W = w(\bar r) - w(r_0)$ takes one of the values
  6.5, 7, 8, 9 and 10 $k_BT$.

Fixed: $\sigma_0 = \epsilon_0 = 1$, $r_b = 0.60$, $r_h = 0.85$, $\theta_\max =
27^\circ$, $\Delta\theta = 3^\circ$, $T^* = 1$, the core $U_0$ (Lennard-Jones
cut at 2.5 $\sigma$) and the moment of inertia $I = 0.1\,m\sigma^2$ (the
two-site distance $\ell = 0.632\,\sigma$). Along the family only the barrier
changes, and with it, slightly, the bonded basin (below).

| file | holds |
|---|---|
| `family.csv` | every member for both core tails: the target, $\epsilon_b$, $u_h$, $\alpha_1$, $\alpha_2$, the PMF well $(r_1, w_1)$, the barrier top $(\bar r, w(\bar r))$, $K$ and $\Delta W$ of the quadrature, the geometry |
| `pmf.png` | $U_b$ and the PMF $w(r)$ of the members (the family's own tail) |

Regenerate (refuses to overwrite; delete the files first):

```bash
python3 scripts/patchylj_model.py family --K 5 --DW 6.5 7 8 9 10 --tails ShiftedForce Shifted
```

A Rust test (`the_k5_family_has_k_5_and_its_barriers`,
`src/potentials/patchy_lj/tests.rs`) reads `family.csv`, builds every member
in the Rust potential and checks its $K$ (to $2\cdot10^{-5}$) and $\Delta W$
(to $10^{-4}\,kT$) with the Rust quadrature.

## The members

ShiftedForce core (the family's tail, `"Tail": "ShiftedForce"`): the force
of the core is continuous at the cut-off, so the NVE energy has no jumps
from pairs crossing $r_c$. The Shifted core (a force step of $0.039\,\epsilon/\sigma$
at $r_c$) needs a 0.8 % smaller $\epsilon_b$ for the same $K$ and $\Delta W$.
Which tail the production uses is to be agreed with Thijs; Stage 2
(`runs/patchylj/stage2-md`, series `nve`) measures both.

| dW/kT | eps_b (SF) | u_h (SF) | eps_b (Shifted) | u_h (Shifted) | alpha_1 | alpha_2 | w_1/kT | r_bar/sigma |
|---|---|---|---|---|---|---|---|---|
| 6.5 | 9.973007 | -0.602918 | 9.894981 | -0.591756 | 13.30 | 11.14 | -3.6545 | 0.8362 |
| 7 | 9.979318 | -0.100835 | 9.901381 | -0.089694 | 12.63 | 4.81 | -3.6608 | 0.8369 |
| 8 | 9.990863 | 0.903265 | 9.913073 | 0.914374 | 11.46 | 2.25 | -3.6723 | 0.8379 |
| 9 | 10.001282 | 1.907418 | 9.923612 | 1.918507 | 10.50 | 1.47 | -3.6828 | 0.8385 |
| 10 | 10.010823 | 2.911735 | 9.933252 | 2.922812 | 9.68 | 1.09 | -3.6923 | 0.8390 |

($\alpha$ and $w_1$, $\bar r$ of the ShiftedForce members; every $\alpha$ is
below 20, so each $U_b$ is a monotonic S-curve on both sides of the hump.)

## The residual change of the bonded basin

From $\Delta W$ = 6.5 to 10 $k_BT$ (ShiftedForce, `python3
runs/patchylj/stage3-transport/collect.py --basin-only`):

| | dW = 6.5 | dW = 10 | change |
|---|---|---|---|
| $\epsilon_b$ | 9.9730 | 10.0108 | +0.38 % |
| $w_1$ ($kT$) | -3.6545 | -3.6923 | -0.038 $kT$ |
| $r_1$ ($\sigma$) | 0.6002 | 0.6002 | 0 |
| $w''(r_1)$ ($kT/\sigma^2$) | 1987 | 1997 | +0.5 % (bond period 170.6 to 170.2 fs) |
| $\langle R\rangle$ in the basin ($\sigma$) | 0.6087 | 0.6070 | -0.3 % |
| width of $R$ in the basin ($\sigma$) | 0.0244 | 0.0223 | -8 % |
| $\bar r$ ($\sigma$) | 0.8362 | 0.8390 | +0.3 % |
| $k_d$ of the PMF transition state (1/ns) | 1.10 | 0.034 | / 33 |

The basin is the same to a fraction of a percent; only its outer flank
(where the hump starts) narrows. The barrier changes the dissociation rate
by a factor 33 at the same $K$, so $k_a$ falls by the same factor.

## Using a member

```bash
python3 scripts/patchylj_model.py show patchy:K=5,DW=7            # or patchy-K5-DW7
python3 scripts/patchylj_model.py input patchy:K=5,DW=10 input.json --rho 0.01
python3 scripts/patchylj_model.py show patchy:K=5,DW=7,TAIL=Shifted
```

In `runs/`, the selection `K5` is every member (`K5:Shifted` the Shifted
ones); a member is `K=5,DW=7` or `patchy-K5-DW7`.
