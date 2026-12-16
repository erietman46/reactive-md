# Trimers of the single-bond PatchyLJ: three-molecule minima and K_3

scripts/patchylj_analysis.py trimers <model> --starts 200 --steps 3000 --samples 4000000 (8000000 at 35 and 40 deg), seed 1. Models `solve:` are solved on that geometry at K = 5 (r_b 0.6, r_h 0.85, dtheta 3 deg, ShiftedForce).

### patchy-K5-DW7 (theta_max = 27 deg, eps_b = 9.9793, r_bar = 0.8369)

| minima | count | lowest E (eps) | its distances (sigma) | its w_ij | E - (-eps_b) |
|---|---|---|---|---|---|
| free: all | 200 | -11.765 | 0.600, 1.123, 1.123 | 1, 0, 0 | -1.786 |
| free: one bond, no other w > 0.01 | 189 | -11.765 | 0.600, 1.123, 1.123 | 1, 0, 0 | -1.786 |
| free: two pairs with w > 0.01 (a shared patch) | 11 | -11.273 | 0.600, 1.100, 1.369 | 1, 0, 0.388 | -1.294 |
| one cluster (two distances < r_bar): all | 200 | 11.508 | 0.600, 0.837, 1.123 | 1, 0, 0 | 21.487 |
| one cluster (two distances < r_bar): one bond, no other w > 0.01 | 190 | 11.508 | 0.600, 0.837, 1.123 | 1, 0, 0 | 21.487 |
| one cluster (two distances < r_bar): two pairs with w > 0.01 (a shared patch) | 8 | 7521199.016 | 0.600, 0.600, 0.300 | 1, 1, 0 | 7521208.995 |

K_3 = [T] / ([D] [M]) = 9.015e-12 +- 2.4e-13 sigma^3 (a third molecule within r_bar of a bonded pair) against K = 5 sigma^3 of the pair: at rho* the trimers per dimer are K_3 rho_M.


### K5-DW5.5-th35-rh0.85 (theta_max = 35 deg, eps_b = 8.7858, r_bar = 0.8372)

| minima | count | lowest E (eps) | its distances (sigma) | its w_ij | E - (-eps_b) |
|---|---|---|---|---|---|
| free: all | 200 | -10.572 | 0.600, 1.123, 1.123 | 1, 0, 0 | -1.786 |
| free: one bond, no other w > 0.01 | 180 | -10.572 | 0.600, 1.123, 1.123 | 1, 0, 0 | -1.786 |
| free: two pairs with w > 0.01 (a shared patch) | 20 | -10.522 | 0.600, 1.103, 1.164 | 1, 0, 0.0256 | -1.737 |
| one cluster (two distances < r_bar): all | 200 | 12.558 | 0.600, 0.837, 1.123 | 1, 0, 0 | 21.344 |
| one cluster (two distances < r_bar): one bond, no other w > 0.01 | 186 | 12.558 | 0.600, 0.837, 1.123 | 1, 0, 0 | 21.344 |
| one cluster (two distances < r_bar): two pairs with w > 0.01 (a shared patch) | 14 | 12.559 | 0.600, 0.837, 1.123 | 1, 0, 0.0834 | 21.344 |

K_3 = [T] / ([D] [M]) = 7.333e-09 +- 7.3e-09 sigma^3 (a third molecule within r_bar of a bonded pair) against K = 5 sigma^3 of the pair: at rho* the trimers per dimer are K_3 rho_M.


### K5-DW5-th40-rh0.85 (theta_max = 40 deg, eps_b = 8.1871, r_bar = 0.8377)

| minima | count | lowest E (eps) | its distances (sigma) | its w_ij | E - (-eps_b) |
|---|---|---|---|---|---|
| free: all | 200 | -9.973 | 0.600, 1.123, 1.123 | 1, 0, 0 | -1.786 |
| free: one bond, no other w > 0.01 | 162 | -9.973 | 0.600, 1.123, 1.123 | 1, 0, 0 | -1.786 |
| free: two pairs with w > 0.01 (a shared patch) | 38 | -9.973 | 0.600, 1.123, 1.123 | 1, 0, 0.359 | -1.786 |
| one cluster (two distances < r_bar): all | 200 | 12.968 | 0.600, 0.838, 1.123 | 1, 0, 0 | 21.155 |
| one cluster (two distances < r_bar): one bond, no other w > 0.01 | 179 | 12.968 | 0.600, 0.838, 1.123 | 1, 0, 0 | 21.155 |
| one cluster (two distances < r_bar): two pairs with w > 0.01 (a shared patch) | 21 | 12.969 | 0.600, 0.838, 1.123 | 1, 0, 0.0204 | 21.156 |

K_3 = [T] / ([D] [M]) = 47.45 +- 21 sigma^3 (a third molecule within r_bar of a bonded pair) against K = 5 sigma^3 of the pair: at rho* the trimers per dimer are K_3 rho_M.


### K5-DW5-th45-rh0.85 (theta_max = 45 deg, eps_b = 7.6757, r_bar = 0.8389)

| minima | count | lowest E (eps) | its distances (sigma) | its w_ij | E - (-eps_b) |
|---|---|---|---|---|---|
| free: all | 200 | -9.462 | 0.600, 1.123, 1.123 | 1, 0, 0 | -1.786 |
| free: one bond, no other w > 0.01 | 149 | -9.462 | 0.600, 1.123, 1.123 | 1, 0, 0 | -1.786 |
| free: two pairs with w > 0.01 (a shared patch) | 51 | -9.462 | 0.600, 1.123, 1.123 | 1, 0, 1 | -1.786 |
| one cluster (two distances < r_bar): all | 200 | -4.795 | 0.620, 0.757, 0.930 | 1, 0.999, 0 | 2.881 |
| one cluster (two distances < r_bar): one bond, no other w > 0.01 | 156 | 13.015 | 0.600, 0.839, 1.123 | 1, 0, 0 | 20.691 |
| one cluster (two distances < r_bar): two pairs with w > 0.01 (a shared patch) | 44 | -4.795 | 0.620, 0.757, 0.930 | 1, 0.999, 0 | 2.881 |

K_3 = [T] / ([D] [M]) = 59.44 +- 17 sigma^3 (a third molecule within r_bar of a bonded pair) against K = 5 sigma^3 of the pair: at rho* the trimers per dimer are K_3 rho_M.


### K5-DW3-th65-rh0.85 (theta_max = 65 deg, eps_b = 6.0728, r_bar = 0.8385)

| minima | count | lowest E (eps) | its distances (sigma) | its w_ij | E - (-eps_b) |
|---|---|---|---|---|---|
| free: all | 200 | -12.778 | 0.604, 1.067, 0.604 | 1, 0, 1 | -6.706 |
| free: one bond, no other w > 0.01 | 97 | -7.859 | 0.600, 1.123, 1.123 | 1, 0, 0 | -1.786 |
| free: two pairs with w > 0.01 (a shared patch) | 103 | -12.778 | 0.604, 1.067, 0.604 | 1, 0, 1 | -6.706 |
| one cluster (two distances < r_bar): all | 200 | -17.996 | 0.600, 0.600, 0.600 | 1, 1, 1 | -11.923 |
| one cluster (two distances < r_bar): one bond, no other w > 0.01 | 78 | 14.756 | 0.600, 0.839, 1.123 | 1, 0, 0 | 20.829 |
| one cluster (two distances < r_bar): two pairs with w > 0.01 (a shared patch) | 122 | -17.996 | 0.600, 0.600, 0.600 | 1, 1, 1 | -11.923 |

K_3 = [T] / ([D] [M]) = 84.09 +- 4.7 sigma^3 (a third molecule within r_bar of a bonded pair) against K = 5 sigma^3 of the pair: at rho* the trimers per dimer are K_3 rho_M.

