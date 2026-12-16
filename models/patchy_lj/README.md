# PatchyLJ: the single-bond patchy Lennard-Jones model with a double-well bond

This folder holds the definition of the current `PatchyLJ` model and its 16
single-bond parameter sets (Table 2, `single_bond_models.csv`). It is a
Markdown version of the model note "A Modified Single-Bond Patchy
Lennard-Jones Potential with a Double-Well Bond Interaction" (Thijs,
December 2026), with the verification of the implementation in this
repository. The note's Fortran routines are not part of the repository: the
potential is implemented in Rust (`src/potentials/patchy_lj.rs`) and in
Python (`scripts/patchylj_model.py`).

Reduced units: $\sigma_0 = \epsilon_0 = 1$ (in the code $\sigma$ = 3.727 A,
$\epsilon/k_B$ = 262.17 K, $m$ = 46.0055 amu: the NO2 scales), $k_BT = 1$.

## 1. The pair potential

Two monomers $i$, $j$ with centre separation $\mathbf r_{ij} = \mathbf r_j -
\mathbf r_i$, $r = |\mathbf r_{ij}|$, $\hat{\mathbf r} = \mathbf r_{ij}/r$ and
unit patch directions $\hat{\mathbf n}_i$, $\hat{\mathbf n}_j$:

$$
U = [1 - w]\,U_0(r) + w\,U_b(r),\quad w = g(\cos\theta_i)\,g(\cos\theta_j),\qquad
\cos\theta_i = \hat{\mathbf n}_i\cdot\hat{\mathbf r},\quad
\cos\theta_j = -\hat{\mathbf n}_j\cdot\hat{\mathbf r}.
$$

- $U_0$: Lennard-Jones, truncated and shifted at $r_c = 2.5$ ($U_\text{shift}
  = U_\text{LJ}(r_c) = -0.0163171$; `"Tail": "Shifted"`, the default).
- $g(\cos\theta) = S\big((\cos\theta - \cos\theta_\text{out})/(\cos\theta_\text{in}
  - \cos\theta_\text{out})\big)$, $\theta_\text{in} = \theta_\max - \Delta\theta$,
  $\theta_\text{out} = \theta_\max + \Delta\theta$.
- $S(x) = 6x^5 - 15x^4 + 10x^3$ on $(0, 1)$, 0 below, 1 above (smootherstep,
  $C^2$).

There is no radial switch ($B(r) = 1$): $U_b$ equals $U_0$ beyond $r_0 =
2^{1/6}$ and matches it there in value, slope and curvature, so $U_b - U_0$
vanishes to $C^2$ order at $r_0$ for every orientation.

## 2. The double well $U_b(r)$

**The endpoints.** The outer minimum is that of the core: $r_0 = 2^{1/6} =
1.122462$, $u_0 = -\epsilon_0 - U_\text{shift} = -0.983683$, curvature $k_0 =
72\epsilon_0/r_0^2 = 57.1464$. The inner minimum is a Lennard-Jones bond with
$\sigma_b = r_b/2^{1/6}$ and depth $\epsilon_b$: at $r_b$ = 0.60, $\sigma_b$ =
0.534539, $u_b = -\epsilon_b$, $k_b = 72\epsilon_b/r_b^2 = 200\,\epsilon_b$.

**The S-curve.** Between a minimum (value 0, slope 0, curvature $\alpha$ at
$x = 0$) and a flat barrier top (value 1, slope 0, curvature 0 at $x = 1$)
the quintic of the six conditions is

$$
f(x;\alpha) = S(x) + \tfrac{\alpha}{2}x^2(1 - x)^3,\qquad
f'(x;\alpha) = x(1 - x)^2\,[\alpha(1 - x) + (30 - 3\alpha/2)x],
$$

$$
f''(x;\alpha) = \alpha + (60 - 9\alpha)x + (18\alpha - 180)x^2 + (120 - 10\alpha)x^3 .
$$

$f$ is strictly increasing with a single inflection point if and only if
$0 < \alpha < 20$.

**The four regions.** With the barrier at $r_h \in (r_b, r_0)$ and the
barrier-top energy $u_h > \max(-\epsilon_b, u_0)$:

$$
L_1 = r_h - r_b,\quad \Delta U_1 = u_h + \epsilon_b,\quad
\alpha_1 = \frac{k_b L_1^2}{\Delta U_1} = \frac{72\epsilon_b (r_h - r_b)^2}{r_b^2(u_h + \epsilon_b)},
$$

$$
L_2 = r_0 - r_h,\quad \Delta U_2 = u_h - u_0,\quad
\alpha_2 = \frac{k_0 L_2^2}{\Delta U_2} = \frac{72\epsilon_0 (r_0 - r_h)^2}{r_0^2(u_h - u_0)},
$$

| region | $U_b(r)$ | $U_b'(r)$ |
|---|---|---|
| I, $r \le r_b$ | $4\epsilon_b[(\sigma_b/r)^{12} - (\sigma_b/r)^6]$ | $(4\epsilon_b/r)[-12(\sigma_b/r)^{12} + 6(\sigma_b/r)^6]$ |
| II, $r_b < r \le r_h$, $x = (r - r_b)/L_1$ | $-\epsilon_b + \Delta U_1 f(x;\alpha_1)$ | $(\Delta U_1/L_1) f'(x;\alpha_1)$ |
| III, $r_h < r < r_0$, $z = (r_0 - r)/L_2$ | $u_0 + \Delta U_2 f(z;\alpha_2)$ | $-(\Delta U_2/L_2) f'(z;\alpha_2)$ |
| IV, $r \ge r_0$ | $U_0(r)$ | $U_0'(r)$ |

The joins are $C^2$: at $r_b$ value $-\epsilon_b$, slope 0, curvature
$(\Delta U_1/L_1^2)\alpha_1 = k_b$; at $r_h$ value $u_h$, slope 0, curvature
0; at $r_0$ value $u_0$, slope 0, curvature $(\Delta U_2/L_2^2)\alpha_2 =
k_0$.

In the code `BondDistance` is $r_b$, `BarrierDistance` $r_h$, `BondEpsilon`
$\epsilon_b$ and `BarrierEnergy` $u_h$; the constructor refuses
$\alpha_1$ or $\alpha_2 \ge 20$, $u_h$ below either minimum and
$\theta_\max + \Delta\theta \ge 180°$. $u_0$ is the core as cut: with
`Shifted` (and `Truncated`) $\epsilon_b$ and $u_h$ are the exact facing
energies; `ShiftedForce` adds its small linear term to $U_0$ and with it to
region III.

![The double well and the trimer cliff](figures/double_well_and_trimers.png)

*Figure 1. (a) The core $U_0$, the facing double well $U_b$ and the PMF at
$k_BT$ = 0.5 and 1 for $r_b$ = 0.60, $r_h$ = 0.85, $\theta_\max$ = 27°,
$\Delta\theta$ = 3°, $\epsilon_b$ = 9.2444, $u_h$ = -0.0900 ($w_1 = -3$,
$\Delta W = 7$ at $k_BT = 1$). (b) The equilateral trimer energy at $r$ =
0.60 (red) against a dimer plus a monomer (blue, dashed) and the lowest
achievable PMF barrier (teal) as functions of $\theta_\max$ at $\Delta\theta$
= 3°: the trimers collapse once $\theta_\text{in}$ passes 30°.*

## 3. Patch angles without trimers at $r_b$ = 0.60

A monomer must make at most one bond. Two trimer geometries have to be
excluded:

- **Open (V-shaped) trimers.** Two partners $j$, $k$ of $i$ at $r_b$, both
  inside $i$'s patch, are at most $r_{jk} = 2r_b\sin\theta_\text{out}$ apart.
  Steric overlap ($r_{jk} \le \sigma_0$) needs $\theta_\text{out} \le
  \arcsin(\sigma_0/2r_b)$ = 56.44° at $r_b$ = 0.60.
- **Closed (equilateral) trimers: the binding constraint.** Three monomers
  on an equilateral triangle of side $r_b$, each patch along the bisector of
  its two neighbours, make 30° with both bonds. If $\theta_\text{in} \ge
  30°$, all three pairs have $g = 1$, the cores vanish and the triangle is a
  three-bond cluster of $-3\epsilon_b$. The angles of any triangle sum to
  180°, so one vertex has an angle of at least 60° and one patch angle of
  at least 30°.

Hence

$$
\theta_\text{out} = \theta_\max + \Delta\theta \le \min[30°, \arcsin(\sigma_0/2r_b)] = 30°
$$

makes $g(\cos 30°) = 0$ and closed trimers impossible for every
$\epsilon_b$, and an open trimer has $r_{jk} \le 2(0.60)\sin 30° = 0.60$,
where $U_0(0.60) = +1752\,\epsilon_0$. A minimisation over all planar
three-body geometries (bonds up to 0.80) gives a lowest trimer energy of
$+26.0\,\epsilon_0$ even for the deepest model ($w_1 = -10$, $\epsilon_b$ =
16.24), over 44 $k_BT$ above a dimer plus a monomer (-18.2 $\epsilon_0$).

The models take the widest patch the constraint allows with a smooth,
MD-friendly edge: $\theta_\max$ = 27°, $\Delta\theta$ = 3° ($\theta_\text{in}$
= 24°, $\theta_\text{out}$ = 30°).

**The achievable barriers.** At $r_b$ = 0.60 and $r_h$ = 0.85 the
misaligned core is steep over the whole inner region ($U_0(0.60) \approx
1752$, $U_0(0.85) \approx 17.5$), so only aligned pairs reach the inner well
and the barrier. Aligning both patches costs $-2k_BT\ln[(1 - \cos 24°)/2]$
= 6.29 $k_BT$ (about 6.11 $k_BT$ at $r_h$ with the smooth edge), and
$\alpha_2 < 20$ needs $u_h - u_0 > 0.212$ at $r_h$ = 0.85. The lowest PMF
barrier is therefore $\Delta W_\text{min} \approx 6.33$ at $k_BT = 1$ (5.63
in the step limit $\Delta\theta \to 0$, $\theta_\text{in} \to 30°$): every
$\Delta W \ge 6.5$ is achievable without trimers. Lower barriers (3.5 to 5)
follow at lower temperatures, $k_BT$ = 0.5 for example (Figure 1a).

## 4. Table 2: the single-bond models at $k_BT = 1$

The PMF $w(r) = -k_BT\ln\langle e^{-U/k_BT}\rangle$ averages over two
independent uniformly oriented monomers: their cosines are independent and
uniform on $[-1, 1]$, so the average is a two-dimensional quadrature (inside
the patch, turned away, and 48-point Gauss-Legendre over the edge, with
log-sum-exp). $(\epsilon_b, u_h)$ were solved for the PMF inner minimum $w_1
\in \{-2, -3, -4, -10\}$ and the barrier $\Delta W = w(\bar r) - w(r_0) \in
\{6.5, 7, 8, 9\}$, $\bar r$ the barrier top, at $r_c$ = 2.5, $r_b$ = 0.60,
$r_h$ = 0.85, $\theta_\max$ = 27°, $\Delta\theta$ = 3°. The two parameters
decouple: $\epsilon_b = |w_1| + 6.2444$ sets the well and $u_h \approx
\Delta W - 7.09$ the barrier.

$K = 2\pi\int_0^{\bar r} r^2 e^{-w/k_BT}\,dr$ ($\sigma^3$) is the dilute
association constant $\rho_D/\rho_M^2$ with the bond criterion $r < \bar r$
(computed here; not in the note).

| $w_1$ | $\Delta W$ | $\epsilon_b$ | $u_h$ | $\alpha_1$ | $\alpha_2$ | $r_1$ | $\bar r$ | $K$ ($\sigma^3$) |
|---|---|---|---|---|---|---|---|---|
| -2 | 6.5 | 8.2444 | -0.5929 | 13.47 | 10.86 | 0.6002 | 0.8348 | 1.0658 |
| -2 | 7 | 8.2444 | -0.0907 | 12.64 | 4.75 | 0.6002 | 0.8358 | 1.0561 |
| -2 | 8 | 8.2444 | 0.9136 | 11.25 | 2.24 | 0.6002 | 0.8372 | 1.0393 |
| -2 | 9 | 8.2444 | 1.9179 | 10.14 | 1.46 | 0.6002 | 0.8380 | 1.0249 |
| -3 | 6.5 | 9.2444 | -0.5922 | 13.36 | 10.84 | 0.6001 | 0.8358 | 2.711 |
| -3 | 7 | 9.2444 | -0.0900 | 12.62 | 4.75 | 0.6001 | 0.8366 | 2.6921 |
| -3 | 8 | 9.2444 | 0.9141 | 11.38 | 2.24 | 0.6001 | 0.8377 | 2.6581 |
| -3 | 9 | 9.2444 | 1.9183 | 10.35 | 1.46 | 0.6001 | 0.8385 | 2.6282 |
| -4 | 6.5 | 10.2444 | -0.5916 | 13.27 | 10.82 | 0.6001 | 0.8366 | 6.955 |
| -4 | 7 | 10.2444 | -0.0895 | 12.61 | 4.74 | 0.6001 | 0.8372 | 6.9161 |
| -4 | 8 | 10.2444 | 0.9145 | 11.48 | 2.23 | 0.6001 | 0.8382 | 6.8448 |
| -4 | 9 | 10.2444 | 1.9186 | 10.53 | 1.46 | 0.6001 | 0.8388 | 6.7805 |
| -10 | 6.5 | 16.2445 | -0.5893 | 12.97 | 10.76 | 0.6001 | 0.8396 | 2189.9 |
| -10 | 7 | 16.2445 | -0.0875 | 12.57 | 4.73 | 0.6001 | 0.8399 | 2184.9 |
| -10 | 8 | 16.2445 | 0.9162 | 11.83 | 2.23 | 0.6001 | 0.8402 | 2175.3 |
| -10 | 9 | 16.2445 | 1.9201 | 11.18 | 1.46 | 0.6001 | 0.8405 | 2166.1 |

Every row has $\alpha_1, \alpha_2 < 14$ (strictly S-shaped) and hits both
targets within $5\times10^{-5}$.

![The PMF families](figures/pmf_families.png)

*Figure 2. The PMF of Table 2 at $k_BT = 1$. (a) $w_1$ = -2, -3, -4, -10 at
$\Delta W$ = 7. (b) $\Delta W$ = 6.5, 7, 8, 9 at $w_1 = -3$.*

## 5. In this repository

- **Input.** `"PatchModel": "W1=-3,DW=7"` selects a row of Table 2 (built
  into `src/potentials/patchy_lj.rs`; the bond criterion `BondCutoff`
  defaults to its $\bar r$); explicit parameters are `BondEpsilon`,
  `BondDistance`, `BarrierDistance`, `BarrierEnergy`, `PatchAngle`,
  `PatchWidth` ([docs/molecules.md](../../docs/molecules.md)).
- **Script.** `scripts/patchylj_model.py` (numpy) lists the models, computes
  the facing energy, the PMF and $K$, solves $(\epsilon_b, u_h)$ for new
  targets or another geometry (`solve`), and writes ready MD and MC inputs.
- **Verification** (`src/potentials/patchy_lj/tests.rs`): the Rust PMF
  reproduces $w_1$, $\Delta W$, $r_1$ and $\bar r$ of every row of Table 2
  (to $10^{-4}$ and $2\times10^{-4}\sigma$); $K$ agrees with the independent
  numpy quadrature to $10^{-5}$; $U_b$ is $C^2$ at $r_b$, $r_h$ and $r_0$;
  forces and torques are the gradients of the energy for every tail; the
  energy is continuous at the patch edges; no third monomer bonds at 30°.
  `solve --W1 -3 --DW 7` recovers $\epsilon_b$ = 9.24441, $u_h$ = -0.09004.
- **Monte Carlo against $K$** (NVT with AVBMC, December 2026): the bonded
  fraction of 256 monomers of $(w_1, \Delta W) = (-10, 7)$ at $\rho^*$ =
  0.001 is 0.6214 ± 0.0026 against 0.6226 of ideal association with
  $K$ = 2184.9 $\sigma^3$; 512 monomers of $(-4, 7)$ at $\rho^*$ = 0.005
  give 0.0625 ± 0.0004 against 0.0610 ($K$ = 6.92 $\sigma^3$; the 3 % is
  the attraction of the cores at that density). Note that $T^* = 1$ lies
  below the critical temperature of the cut Lennard-Jones core ($T_c^*
  \approx 1.08$ at $r_c = 2.5\sigma$): from $\rho^* \approx 0.05$ on, the
  vapour condenses and the dimer fraction no longer follows the ideal
  association.
- **Dynamics.** A monomer is one sphere with its centre of mass at the
  Lennard-Jones centre and the patch direction as a linear rotor
  ($I = 0.1\,m\sigma^2$), integrated by a symplectic splitting. The NVE
  energy error stays second order up to $\Delta t$ = 0.4 fs, the default
  time step. Torques act only inside the 24-30° patch edge, so translation
  and rotation exchange energy slowly; use `SeparateRotation` in the
  thermostat for equilibration.
- **Monte Carlo.** NVT with translations, rotations, reorientations and
  AVBMC. The 6.3 $k_BT$ orientational barrier makes local moves inefficient
  at making and breaking bonds; AVBMC does it.

Not (yet) implemented here, from the note's code and discussion: grand
canonical insertion and removal, Widom insertion and the ghost-volume
pressure for the patchy monomers, and the two-mass description of a monomer
(centre plus patch site, each $m/2$, held at a fixed distance with LINCS).
