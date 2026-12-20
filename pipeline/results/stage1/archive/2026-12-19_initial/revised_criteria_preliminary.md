# Stage 1 validation (revised criteria) — PRELIMINARY: first campaign, before the MC extension

Generated 2026-12-20 by `stage1.py gate` on the archived `summary.json` of the first DelftBlue campaign. This summary predates the convergence diagnostics (equilibration halves, error-estimate agreement), which therefore read "not evaluated", and the MC runs are not yet extended; the decisions are made on the extended campaign (`./full.sh extend-s1`).

Two questions are answered separately: is the realised potential the designed one (design validation), and is a state point close enough to the ideal associating gas for dilute-limit theory (dilute-gas validation)? Margins: design +-3%, match +-3%, dilute +-5%, finite_size +-3%. An interval decides, never the absence of a significant difference: equivalence means the 90 % confidence interval lies inside the margin (two one-sided tests at 5 %).

Readiness for Stage 2: **no**

## 1. Potential-design validation

### 1a. Zero-density extrapolation of K/K_design

Weighted linear fit of the replica values of K_app/K_design - 1 over rho* = 0.005, 0.01, 0.02 (N = 1000), covariance scaled by max(1, chi2/dof); cross-check: the measurements at rho* <= 0.01 divided by the second-virial K_app/K. Slopes: fitted, and the second-virial theory's straight line on the same points (its limiting slope 4 B_MM - 2 B_MD in brackets).

| model | K_design | intercept ± SE | 90 % CI | virial-corrected ± SE | slope (fit) | slope (theory) | fit chi2/dof | verdict |
|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 1.0561 | +0.0004 ± 0.0167 | [-0.030, +0.031] | +0.0032 ± 0.0075 | 4.16 ± 1.47 | 4.12 (3.71) | 6.4/10 | **inconclusive** |
| D2_dW7 | 1.0561 | -0.0003 ± 0.0146 | [-0.027, +0.026] | -0.0015 ± 0.0074 | 4.02 ± 1.01 | 4.17 (3.73) | 9.1/10 | **equivalent** |
| D2_dW8 | 1.0561 | +0.0027 ± 0.0134 | [-0.022, +0.027] | -0.0011 ± 0.0073 | 3.48 ± 1.11 | 4.16 (3.75) | 7.8/10 | **equivalent** |
| D2_dW9 | 1.0561 | +0.0080 ± 0.0110 | [-0.012, +0.028] | +0.0051 ± 0.0060 | 3.41 ± 0.92 | 4.17 (3.76) | 5.4/10 | **equivalent** |
| D3_dW6.5 | 2.6921 | -0.0267 ± 0.0174 | [-0.058, +0.005] | -0.0130 ± 0.0103 | 5.85 ± 1.16 | 4.46 (3.73) | 8.4/10 | **inconclusive** |
| D3_dW7 | 2.6921 | +0.0021 ± 0.0112 | [-0.018, +0.022] | +0.0084 ± 0.0066 | 4.92 ± 0.88 | 4.46 (3.74) | 4.4/10 | **equivalent** |
| D3_dW8 | 2.6921 | -0.0080 ± 0.0143 | [-0.034, +0.018] | -0.0056 ± 0.0074 | 4.76 ± 1.03 | 4.49 (3.76) | 13.0/10 | **inconclusive** |
| D3_dW9 | 2.6921 | -0.0092 ± 0.0169 | [-0.040, +0.021] | +0.0018 ± 0.0086 | 5.40 ± 1.15 | 4.54 (3.77) | 7.7/10 | **inconclusive** |
| D4_dW6.5 | 6.9162 | +0.0031 ± 0.0141 | [-0.022, +0.029] | +0.0093 ± 0.0066 | 5.26 ± 1.19 | 5.02 (3.74) | 11.0/10 | **equivalent** |
| D4_dW7 | 6.9162 | +0.0029 ± 0.0135 | [-0.021, +0.027] | +0.0077 ± 0.0080 | 4.86 ± 1.06 | 5.02 (3.75) | 6.3/10 | **equivalent** |
| D4_dW8 | 6.9162 | +0.0023 ± 0.0160 | [-0.027, +0.031] | +0.0037 ± 0.0085 | 4.64 ± 1.13 | 5.09 (3.77) | 9.8/10 | **inconclusive** |
| D4_dW9 | 6.9162 | -0.0004 ± 0.0139 | [-0.026, +0.025] | -0.0001 ± 0.0074 | 4.34 ± 1.29 | 5.02 (3.77) | 6.2/10 | **equivalent** |

### 1b. Barrier matching within each family

All six pairwise differences of K_app/K_design - 1 between the barriers 6.5, 7, 8, 9 at each density (N = 1000), Welch degrees of freedom. The family passes at a density only if every pair is equivalent (intersection-union test: no multiplicity correction is needed for 'all equivalent').

| family | rho* | chi2 (dof) | p | max - min | pairs equivalent | widest 90 % CI | verdict |
|---|---|---|---|---|---|---|---|
| D2 | 0.005 | 1.03 (3) | 0.79 | 0.019 | 1/6 | [-0.058, +0.021] | **not shown** |
| D2 | 0.01 | 2.33 (3) | 0.51 | 0.017 | 2/6 | [-0.041, +0.012] | **not shown** |
| D2 | 0.02 | 0.57 (3) | 0.90 | 0.010 | 0/6 | [-0.036, +0.050] | **not shown** |
| D3 | 0.005 | 1.90 (3) | 0.59 | 0.023 | 1/6 | [-0.063, +0.025] | **not shown** |
| D3 | 0.01 | 4.63 (3) | 0.20 | 0.032 | 0/6 | [+0.003, +0.061] | **not shown** |
| D3 | 0.02 | 0.81 (3) | 0.85 | 0.010 | 2/6 | [-0.036, +0.018] | **not shown** |
| D4 | 0.005 | 1.37 (3) | 0.71 | 0.016 | 1/6 | [-0.023, +0.045] | **not shown** |
| D4 | 0.01 | 0.85 (3) | 0.84 | 0.015 | 0/6 | [-0.018, +0.048] | **not shown** |
| D4 | 0.02 | 1.83 (3) | 0.61 | 0.027 | 0/6 | [-0.015, +0.069] | **not shown** |

<details><summary>All pairwise differences</summary>

| family | rho* | pair | difference ± SE | 90 % CI | 95 % CI | verdict |
|---|---|---|---|---|---|---|
| D2 | 0.005 | D2_dW6.5 - D2_dW7 | -0.0185 ± 0.0200 | [-0.058, +0.021] | [-0.068, +0.031] | inconclusive |
| D2 | 0.005 | D2_dW6.5 - D2_dW8 | -0.0041 ± 0.0170 | [-0.036, +0.028] | [-0.044, +0.036] | inconclusive |
| D2 | 0.005 | D2_dW6.5 - D2_dW9 | -0.0031 ± 0.0159 | [-0.034, +0.028] | [-0.043, +0.036] | inconclusive |
| D2 | 0.005 | D2_dW7 - D2_dW8 | +0.0145 ± 0.0181 | [-0.020, +0.049] | [-0.029, +0.058] | inconclusive |
| D2 | 0.005 | D2_dW7 - D2_dW9 | +0.0154 ± 0.0170 | [-0.019, +0.049] | [-0.028, +0.059] | inconclusive |
| D2 | 0.005 | D2_dW8 - D2_dW9 | +0.0010 ± 0.0133 | [-0.021, +0.023] | [-0.025, +0.027] | equivalent |
| D2 | 0.01 | D2_dW6.5 - D2_dW7 | +0.0134 ± 0.0129 | [-0.008, +0.035] | [-0.012, +0.039] | inconclusive |
| D2 | 0.01 | D2_dW6.5 - D2_dW8 | +0.0114 ± 0.0145 | [-0.015, +0.038] | [-0.022, +0.044] | inconclusive |
| D2 | 0.01 | D2_dW6.5 - D2_dW9 | -0.0034 ± 0.0131 | [-0.025, +0.018] | [-0.029, +0.023] | equivalent |
| D2 | 0.01 | D2_dW7 - D2_dW8 | -0.0020 ± 0.0142 | [-0.028, +0.024] | [-0.035, +0.031] | equivalent |
| D2 | 0.01 | D2_dW7 - D2_dW9 | -0.0168 ± 0.0128 | [-0.038, +0.005] | [-0.042, +0.009] | inconclusive |
| D2 | 0.01 | D2_dW8 - D2_dW9 | -0.0148 ± 0.0144 | [-0.041, +0.012] | [-0.048, +0.018] | inconclusive |
| D2 | 0.02 | D2_dW6.5 - D2_dW7 | -0.0015 ± 0.0198 | [-0.042, +0.039] | [-0.053, +0.050] | inconclusive |
| D2 | 0.02 | D2_dW6.5 - D2_dW8 | +0.0071 ± 0.0219 | [-0.036, +0.050] | [-0.048, +0.062] | inconclusive |
| D2 | 0.02 | D2_dW6.5 - D2_dW9 | +0.0080 ± 0.0208 | [-0.033, +0.049] | [-0.043, +0.059] | inconclusive |
| D2 | 0.02 | D2_dW7 - D2_dW8 | +0.0085 ± 0.0159 | [-0.022, +0.039] | [-0.030, +0.047] | inconclusive |
| D2 | 0.02 | D2_dW7 - D2_dW9 | +0.0095 ± 0.0143 | [-0.014, +0.033] | [-0.019, +0.038] | inconclusive |
| D2 | 0.02 | D2_dW8 - D2_dW9 | +0.0010 ± 0.0171 | [-0.031, +0.033] | [-0.038, +0.040] | inconclusive |
| D3 | 0.005 | D3_dW6.5 - D3_dW7 | -0.0226 ± 0.0171 | [-0.056, +0.011] | [-0.065, +0.020] | inconclusive |
| D3 | 0.005 | D3_dW6.5 - D3_dW8 | -0.0214 ± 0.0177 | [-0.055, +0.013] | [-0.064, +0.021] | inconclusive |
| D3 | 0.005 | D3_dW6.5 - D3_dW9 | -0.0191 ± 0.0226 | [-0.063, +0.025] | [-0.075, +0.037] | inconclusive |
| D3 | 0.005 | D3_dW7 - D3_dW8 | +0.0013 ± 0.0133 | [-0.021, +0.023] | [-0.025, +0.028] | equivalent |
| D3 | 0.005 | D3_dW7 - D3_dW9 | +0.0035 ± 0.0193 | [-0.036, +0.043] | [-0.047, +0.054] | inconclusive |
| D3 | 0.005 | D3_dW8 - D3_dW9 | +0.0022 ± 0.0199 | [-0.037, +0.042] | [-0.048, +0.052] | inconclusive |
| D3 | 0.01 | D3_dW6.5 - D3_dW7 | -0.0218 ± 0.0186 | [-0.058, +0.014] | [-0.067, +0.023] | inconclusive |
| D3 | 0.01 | D3_dW6.5 - D3_dW8 | +0.0103 ± 0.0194 | [-0.028, +0.048] | [-0.038, +0.059] | inconclusive |
| D3 | 0.01 | D3_dW6.5 - D3_dW9 | -0.0134 ± 0.0185 | [-0.049, +0.022] | [-0.058, +0.031] | inconclusive |
| D3 | 0.01 | D3_dW7 - D3_dW8 | +0.0321 ± 0.0159 | [+0.003, +0.061] | [-0.004, +0.068] | inconclusive |
| D3 | 0.01 | D3_dW7 - D3_dW9 | +0.0084 ± 0.0148 | [-0.016, +0.033] | [-0.021, +0.038] | inconclusive |
| D3 | 0.01 | D3_dW8 - D3_dW9 | -0.0237 ± 0.0157 | [-0.052, +0.005] | [-0.059, +0.012] | inconclusive |
| D3 | 0.02 | D3_dW6.5 - D3_dW7 | -0.0102 ± 0.0148 | [-0.035, +0.014] | [-0.039, +0.019] | inconclusive |
| D3 | 0.02 | D3_dW6.5 - D3_dW8 | -0.0010 ± 0.0145 | [-0.026, +0.024] | [-0.032, +0.030] | equivalent |
| D3 | 0.02 | D3_dW6.5 - D3_dW9 | -0.0091 ± 0.0151 | [-0.036, +0.018] | [-0.042, +0.024] | inconclusive |
| D3 | 0.02 | D3_dW7 - D3_dW8 | +0.0091 ± 0.0138 | [-0.015, +0.034] | [-0.021, +0.039] | inconclusive |
| D3 | 0.02 | D3_dW7 - D3_dW9 | +0.0010 ± 0.0144 | [-0.025, +0.027] | [-0.031, +0.033] | equivalent |
| D3 | 0.02 | D3_dW8 - D3_dW9 | -0.0081 ± 0.0141 | [-0.036, +0.019] | [-0.043, +0.027] | inconclusive |
| D4 | 0.005 | D4_dW6.5 - D4_dW7 | +0.0127 ± 0.0150 | [-0.014, +0.040] | [-0.021, +0.046] | inconclusive |
| D4 | 0.005 | D4_dW6.5 - D4_dW8 | +0.0049 ± 0.0182 | [-0.031, +0.041] | [-0.041, +0.050] | inconclusive |
| D4 | 0.005 | D4_dW6.5 - D4_dW9 | +0.0159 ± 0.0147 | [-0.011, +0.043] | [-0.017, +0.049] | inconclusive |
| D4 | 0.005 | D4_dW7 - D4_dW8 | -0.0078 ± 0.0178 | [-0.042, +0.026] | [-0.050, +0.035] | inconclusive |
| D4 | 0.005 | D4_dW7 - D4_dW9 | +0.0032 ± 0.0143 | [-0.021, +0.027] | [-0.025, +0.032] | equivalent |
| D4 | 0.005 | D4_dW8 - D4_dW9 | +0.0110 ± 0.0176 | [-0.023, +0.045] | [-0.032, +0.053] | inconclusive |
| D4 | 0.01 | D4_dW6.5 - D4_dW7 | -0.0078 ± 0.0162 | [-0.040, +0.025] | [-0.049, +0.034] | inconclusive |
| D4 | 0.01 | D4_dW6.5 - D4_dW8 | +0.0054 ± 0.0141 | [-0.022, +0.033] | [-0.030, +0.040] | inconclusive |
| D4 | 0.01 | D4_dW6.5 - D4_dW9 | +0.0071 ± 0.0145 | [-0.018, +0.032] | [-0.023, +0.037] | inconclusive |
| D4 | 0.01 | D4_dW7 - D4_dW8 | +0.0132 ± 0.0176 | [-0.021, +0.048] | [-0.030, +0.057] | inconclusive |
| D4 | 0.01 | D4_dW7 - D4_dW9 | +0.0149 ± 0.0180 | [-0.018, +0.048] | [-0.026, +0.056] | inconclusive |
| D4 | 0.01 | D4_dW8 - D4_dW9 | +0.0017 ± 0.0161 | [-0.027, +0.030] | [-0.033, +0.037] | inconclusive |
| D4 | 0.02 | D4_dW6.5 - D4_dW7 | +0.0160 ± 0.0180 | [-0.017, +0.049] | [-0.024, +0.056] | inconclusive |
| D4 | 0.02 | D4_dW6.5 - D4_dW8 | +0.0177 ± 0.0172 | [-0.016, +0.051] | [-0.025, +0.060] | inconclusive |
| D4 | 0.02 | D4_dW6.5 - D4_dW9 | +0.0268 ± 0.0214 | [-0.015, +0.069] | [-0.026, +0.080] | inconclusive |
| D4 | 0.02 | D4_dW7 - D4_dW8 | +0.0017 ± 0.0163 | [-0.027, +0.030] | [-0.033, +0.037] | inconclusive |
| D4 | 0.02 | D4_dW7 - D4_dW9 | +0.0108 ± 0.0207 | [-0.029, +0.050] | [-0.038, +0.060] | inconclusive |
| D4 | 0.02 | D4_dW8 - D4_dW9 | +0.0091 ± 0.0200 | [-0.031, +0.049] | [-0.042, +0.060] | inconclusive |

</details>

## 2. Dilute-gas validation and nonideality

Measured deviations from the ideal associating gas of the design K (90 % CI), against the second-virial theory of the monomer-dimer mixture (patchy/virial.py, coefficients in models/virial_mixture.json). Z = beta P / rho (molecular virial pressure); Z_ideal = (rho_M + rho_D) / rho; S(k_min) of the unit centres against the ideal 1 + f_units and the second-virial S(0). Verdict: dilute (both 90 % CIs inside the margin), not dilute (a point estimate outside), inconclusive (estimates inside, intervals not). 'theory/margin': the larger second-virial deviation as a fraction of the margin (>= 1: unattainable by more sampling).

| model | rho* | K_app/K - 1 | 90 % CI | 2nd virial | Z/Z_id - 1 | 90 % CI | 2nd virial | S/(1+f) | S/S_virial | theory/margin | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 0.005 | +0.019 | [-0.012, +0.051] | +0.019 | -0.021 | [-0.022, -0.020] | -0.021 | 1.05 | 1.00 | 0.42 | inconclusive |
| D2_dW6.5 | 0.01 | +0.043 | [+0.028, +0.059] | +0.039 | -0.043 | [-0.044, -0.041] | -0.043 | 1.10 | 1.00 | 0.86 | inconclusive |
| D2_dW6.5 | 0.02 | +0.082 | [+0.041, +0.123] | +0.081 | -0.087 | [-0.087, -0.086] | -0.088 | 1.21 | 0.99 | 1.77 | not dilute |
| D2_dW6.5 | 0.05 | +0.310 | [+0.271, +0.349] | +0.230 | -0.235 | [-0.242, -0.228] | -0.238 | 2.11 | 1.05 | 4.75 | not dilute |
| D2_dW7 | 0.005 | +0.038 | [+0.003, +0.073] | +0.019 | -0.021 | [-0.022, -0.021] | -0.021 | 1.04 | 0.99 | 0.42 | inconclusive |
| D2_dW7 | 0.01 | +0.030 | [+0.015, +0.045] | +0.039 | -0.043 | [-0.044, -0.042] | -0.043 | 1.10 | 1.00 | 0.86 | dilute |
| D2_dW7 | 0.02 | +0.083 | [+0.068, +0.099] | +0.081 | -0.088 | [-0.089, -0.087] | -0.088 | 1.22 | 1.00 | 1.77 | not dilute |
| D2_dW7 | 0.05 | +0.294 | [+0.251, +0.336] | +0.231 | -0.234 | [-0.237, -0.231] | -0.238 | 1.98 | 0.98 | 4.75 | not dilute |
| D2_dW8 | 0.005 | +0.023 | [+0.006, +0.041] | +0.019 | -0.021 | [-0.021, -0.021] | -0.021 | 1.04 | 1.00 | 0.42 | dilute |
| D2_dW8 | 0.01 | +0.032 | [+0.006, +0.058] | +0.039 | -0.042 | [-0.043, -0.042] | -0.043 | 1.09 | 0.99 | 0.86 | inconclusive |
| D2_dW8 | 0.02 | +0.075 | [+0.044, +0.106] | +0.081 | -0.088 | [-0.090, -0.086] | -0.088 | 1.22 | 1.00 | 1.76 | not dilute |
| D2_dW8 | 0.05 | +0.294 | [+0.275, +0.313] | +0.232 | -0.237 | [-0.248, -0.227] | -0.238 | 2.03 | 1.01 | 4.75 | not dilute |
| D2_dW9 | 0.005 | +0.022 | [+0.008, +0.036] | +0.019 | -0.021 | [-0.021, -0.021] | -0.021 | 1.05 | 1.00 | 0.42 | dilute |
| D2_dW9 | 0.01 | +0.047 | [+0.031, +0.062] | +0.039 | -0.043 | [-0.043, -0.042] | -0.043 | 1.09 | 1.00 | 0.86 | inconclusive |
| D2_dW9 | 0.02 | +0.074 | [+0.055, +0.092] | +0.082 | -0.087 | [-0.091, -0.084] | -0.088 | 1.21 | 0.99 | 1.76 | not dilute |
| D2_dW9 | 0.05 | +0.272 | [+0.240, +0.305] | +0.233 | -0.230 | [-0.239, -0.222] | -0.238 | 1.97 | 0.98 | 4.75 | not dilute |
| D3_dW6.5 | 0.005 | +0.005 | [-0.030, +0.039] | +0.019 | -0.022 | [-0.023, -0.020] | -0.022 | 1.05 | 1.00 | 0.43 | dilute |
| D3_dW6.5 | 0.01 | +0.028 | [-0.008, +0.064] | +0.040 | -0.045 | [-0.048, -0.042] | -0.045 | 1.10 | 1.00 | 0.89 | inconclusive |
| D3_dW6.5 | 0.02 | +0.091 | [+0.073, +0.109] | +0.086 | -0.092 | [-0.096, -0.088] | -0.095 | 1.24 | 0.99 | 1.89 | not dilute |
| D3_dW6.5 | 0.05 | +0.576 | [+0.396, +0.755] | +0.258 | -0.309 | [-0.359, -0.259] | -0.270 | 12.52 | 5.07 | 5.41 | not dilute |
| D3_dW7 | 0.005 | +0.027 | [+0.013, +0.042] | +0.019 | -0.022 | [-0.024, -0.020] | -0.022 | 1.05 | 1.00 | 0.43 | dilute |
| D3_dW7 | 0.01 | +0.050 | [+0.032, +0.068] | +0.040 | -0.045 | [-0.047, -0.043] | -0.045 | 1.10 | 1.00 | 0.89 | inconclusive |
| D3_dW7 | 0.02 | +0.101 | [+0.084, +0.118] | +0.086 | -0.093 | [-0.097, -0.089] | -0.095 | 1.23 | 0.99 | 1.89 | not dilute |
| D3_dW7 | 0.05 | +0.569 | [+0.392, +0.746] | +0.259 | -0.324 | [-0.361, -0.287] | -0.270 | 13.83 | 5.60 | 5.41 | not dilute |
| D3_dW8 | 0.005 | +0.026 | [+0.009, +0.043] | +0.020 | -0.022 | [-0.024, -0.020] | -0.022 | 1.04 | 1.00 | 0.43 | dilute |
| D3_dW8 | 0.01 | +0.018 | [-0.010, +0.046] | +0.040 | -0.043 | [-0.044, -0.042] | -0.045 | 1.10 | 1.00 | 0.89 | dilute |
| D3_dW8 | 0.02 | +0.092 | [+0.069, +0.114] | +0.087 | -0.093 | [-0.097, -0.090] | -0.095 | 1.23 | 0.99 | 1.89 | not dilute |
| D3_dW8 | 0.05 | +0.560 | [+0.336, +0.784] | +0.260 | -0.324 | [-0.358, -0.290] | -0.270 | 12.62 | 5.10 | 5.41 | not dilute |
| D3_dW9 | 0.005 | +0.024 | [-0.017, +0.064] | +0.020 | -0.021 | [-0.023, -0.020] | -0.022 | 1.05 | 1.00 | 0.43 | inconclusive |
| D3_dW9 | 0.01 | +0.041 | [+0.024, +0.059] | +0.041 | -0.044 | [-0.047, -0.042] | -0.045 | 1.11 | 1.01 | 0.89 | inconclusive |
| D3_dW9 | 0.02 | +0.100 | [+0.075, +0.124] | +0.087 | -0.097 | [-0.103, -0.091] | -0.095 | 1.23 | 0.98 | 1.89 | not dilute |
| D3_dW9 | 0.05 | +0.600 | [+0.432, +0.768] | +0.260 | -0.324 | [-0.372, -0.277] | -0.270 | 9.33 | 3.78 | 5.41 | not dilute |
| D4_dW6.5 | 0.005 | +0.039 | [+0.013, +0.064] | +0.020 | -0.022 | [-0.025, -0.020] | -0.023 | 1.04 | 1.00 | 0.45 | inconclusive |
| D4_dW6.5 | 0.01 | +0.047 | [+0.027, +0.067] | +0.043 | -0.045 | [-0.048, -0.042] | -0.049 | 1.11 | 1.00 | 0.97 | inconclusive |
| D4_dW6.5 | 0.02 | +0.115 | [+0.084, +0.146] | +0.095 | -0.114 | [-0.117, -0.110] | -0.107 | 1.27 | 0.97 | 2.15 | not dilute |
| D4_dW6.5 | 0.05 | +1.833 | [+1.424, +2.241] | +0.299 | -0.654 | [-0.709, -0.600] | -0.323 | 77.41 | 20.77 | 6.47 | not dilute |
| D4_dW7 | 0.005 | +0.026 | [+0.009, +0.043] | +0.020 | -0.024 | [-0.028, -0.020] | -0.023 | 1.06 | 1.01 | 0.45 | dilute |
| D4_dW7 | 0.01 | +0.055 | [+0.023, +0.087] | +0.043 | -0.052 | [-0.061, -0.044] | -0.049 | 1.12 | 1.00 | 0.97 | not dilute |
| D4_dW7 | 0.02 | +0.099 | [+0.079, +0.119] | +0.095 | -0.103 | [-0.111, -0.096] | -0.107 | 1.29 | 0.99 | 2.15 | not dilute |
| D4_dW7 | 0.05 | +1.809 | [+1.423, +2.194] | +0.300 | -0.602 | [-0.644, -0.560] | -0.323 | 51.85 | 13.89 | 6.47 | not dilute |
| D4_dW8 | 0.005 | +0.034 | [-0.000, +0.068] | +0.020 | -0.024 | [-0.027, -0.021] | -0.023 | 1.05 | 1.00 | 0.45 | inconclusive |
| D4_dW8 | 0.01 | +0.042 | [+0.016, +0.068] | +0.043 | -0.050 | [-0.058, -0.042] | -0.049 | 1.12 | 1.01 | 0.97 | not dilute |
| D4_dW8 | 0.02 | +0.098 | [+0.072, +0.123] | +0.096 | -0.107 | [-0.122, -0.092] | -0.107 | 1.28 | 0.98 | 2.15 | not dilute |
| D4_dW8 | 0.05 | +2.101 | [+1.074, +3.128] | +0.301 | -0.656 | [-0.828, -0.483] | -0.323 | 85.66 | 23.08 | 6.47 | not dilute |
| D4_dW9 | 0.005 | +0.023 | [+0.006, +0.039] | +0.020 | -0.024 | [-0.028, -0.020] | -0.023 | 1.05 | 1.00 | 0.45 | dilute |
| D4_dW9 | 0.01 | +0.040 | [+0.020, +0.059] | +0.043 | -0.048 | [-0.053, -0.043] | -0.049 | 1.12 | 1.00 | 0.97 | inconclusive |
| D4_dW9 | 0.02 | +0.088 | [+0.049, +0.128] | +0.096 | -0.105 | [-0.118, -0.092] | -0.107 | 1.35 | 1.03 | 2.15 | not dilute |
| D4_dW9 | 0.05 | +1.730 | [+1.046, +2.414] | +0.301 | -0.630 | [-0.760, -0.501] | -0.324 | 78.84 | 20.96 | 6.47 | not dilute |

## 3. Statistical convergence (N = 1000)

Per replica: n_eff >= 200 (smaller of the autocorrelation and blocking estimates), a blocking plateau, |z| <= 3.0 between the halves of the production, block-ratio and blocking-plateau errors within a factor 2.0; across replicas: chi-squared consistency p >= 0.01.

| model | rho* | min n_eff | max abs(halves z) | error ratio range | replica p | passed |
|---|---|---|---|---|---|---|
| D2_dW6.5 | 0.005 | 499 | - | - | 0.07 | no |
| D2_dW6.5 | 0.01 | 288 | - | - | 0.95 | no |
| D2_dW6.5 | 0.02 | 102 | - | - | 0.01 | no |
| D2_dW6.5 | 0.05 | 21 | - | - | 0.13 | no |
| D2_dW7 | 0.005 | 549 | - | - | 0.01 | no |
| D2_dW7 | 0.01 | 333 | - | - | 0.64 | no |
| D2_dW7 | 0.02 | 134 | - | - | 0.68 | no |
| D2_dW7 | 0.05 | 27 | - | - | 0.02 | no |
| D2_dW8 | 0.005 | 431 | - | - | 0.61 | no |
| D2_dW8 | 0.01 | 197 | - | - | 0.24 | no |
| D2_dW8 | 0.02 | 105 | - | - | 0.07 | no |
| D2_dW8 | 0.05 | 71 | - | - | 0.55 | no |
| D2_dW9 | 0.005 | 534 | - | - | 0.89 | no |
| D2_dW9 | 0.01 | 227 | - | - | 0.52 | no |
| D2_dW9 | 0.02 | 140 | - | - | 0.47 | no |
| D2_dW9 | 0.05 | 30 | - | - | 0.17 | no |
| D3_dW6.5 | 0.005 | 203 | - | - | 0.06 | no |
| D3_dW6.5 | 0.01 | 105 | - | - | 0.01 | no |
| D3_dW6.5 | 0.02 | 39 | - | - | 0.40 | no |
| D3_dW6.5 | 0.05 | 4 | - | - | 0.00 | no |
| D3_dW7 | 0.005 | 192 | - | - | 0.84 | no |
| D3_dW7 | 0.01 | 102 | - | - | 0.45 | no |
| D3_dW7 | 0.02 | 58 | - | - | 0.86 | no |
| D3_dW7 | 0.05 | 3 | - | - | 0.00 | no |
| D3_dW8 | 0.005 | 96 | - | - | 0.41 | no |
| D3_dW8 | 0.01 | 33 | - | - | 0.31 | no |
| D3_dW8 | 0.02 | 56 | - | - | 0.34 | no |
| D3_dW8 | 0.05 | 3 | - | - | 0.00 | no |
| D3_dW9 | 0.005 | 210 | - | - | 0.02 | no |
| D3_dW9 | 0.01 | 100 | - | - | 0.73 | no |
| D3_dW9 | 0.02 | 62 | - | - | 0.29 | no |
| D3_dW9 | 0.05 | 4 | - | - | 0.01 | no |
| D4_dW6.5 | 0.005 | 58 | - | - | 0.27 | no |
| D4_dW6.5 | 0.01 | 64 | - | - | 0.30 | no |
| D4_dW6.5 | 0.02 | 30 | - | - | 0.06 | no |
| D4_dW6.5 | 0.05 | 3 | - | - | 0.68 | no |
| D4_dW7 | 0.005 | 65 | - | - | 0.64 | no |
| D4_dW7 | 0.01 | 46 | - | - | 0.19 | no |
| D4_dW7 | 0.02 | 14 | - | - | 0.63 | no |
| D4_dW7 | 0.05 | 3 | - | - | 0.56 | no |
| D4_dW8 | 0.005 | 35 | - | - | 0.08 | no |
| D4_dW8 | 0.01 | 56 | - | - | 0.21 | no |
| D4_dW8 | 0.02 | 20 | - | - | 0.27 | no |
| D4_dW8 | 0.05 | 3 | - | - | 0.00 | no |
| D4_dW9 | 0.005 | 84 | - | - | 0.45 | no |
| D4_dW9 | 0.01 | 45 | - | - | 0.88 | no |
| D4_dW9 | 0.02 | 13 | - | - | 0.17 | no |
| D4_dW9 | 0.05 | 3 | - | - | 0.08 | no |

## 4. State-point acceptance (per family and density)

| family | rho* | role | design | matching | converged | homogeneous | dilute | verdict |
|---|---|---|---|---|---|---|---|---|
| D2 | 0.005 | dilute reference | no | no | no | yes | no | **rejected** |
| D2 | 0.01 | primary candidate | no | no | no | yes | no | **rejected** |
| D2 | 0.02 | finite-density sensitivity | no | no | no | yes | no | **rejected** |
| D2 | 0.05 | excluded | no | no | no | no | no | **excluded** |
| D3 | 0.005 | dilute reference | no | no | no | yes | no | **rejected** |
| D3 | 0.01 | primary candidate | no | no | no | yes | no | **rejected** |
| D3 | 0.02 | finite-density sensitivity | no | no | no | yes | no | **rejected** |
| D3 | 0.05 | excluded | no | no | no | no | no | **excluded** |
| D4 | 0.005 | dilute reference | no | no | no | yes | no | **rejected** |
| D4 | 0.01 | primary candidate | no | no | no | yes | no | **rejected** |
| D4 | 0.02 | finite-density sensitivity | no | no | no | yes | no | **rejected** |
| D4 | 0.05 | excluded | no | no | no | no | no | **excluded** |

## 5. Finite size

K_app/K - 1 at N against N = 1000 (difference, 90 % CI, equivalence margin +-3%).

| model | rho* | N | difference ± SE | 90 % CI | verdict |
|---|---|---|---|---|---|
| D3_dW7 | 0.005 | 256 | -0.0007 ± 0.0221 | [-0.037, +0.036] | inconclusive |
| D3_dW7 | 0.005 | 512 | -0.0053 ± 0.0155 | [-0.031, +0.020] | inconclusive |
| D3_dW7 | 0.005 | 2000 | -0.0123 ± 0.0114 | [-0.031, +0.007] | inconclusive |
| D3_dW7 | 0.01 | 256 | -0.0311 ± 0.0221 | [-0.076, +0.013] | inconclusive |
| D3_dW7 | 0.01 | 512 | -0.0373 ± 0.0184 | [-0.073, -0.002] | inconclusive |
| D3_dW7 | 0.01 | 2000 | -0.0065 ± 0.0148 | [-0.033, +0.020] | inconclusive |
| D3_dW7 | 0.02 | 256 | +0.0164 ± 0.0219 | [-0.020, +0.053] | inconclusive |
| D3_dW7 | 0.02 | 512 | -0.0313 ± 0.0184 | [-0.067, +0.004] | inconclusive |
| D3_dW7 | 0.02 | 2000 | -0.0091 ± 0.0128 | [-0.030, +0.012] | inconclusive |
| D3_dW7 | 0.05 | 256 | -0.0442 ± 0.1570 | [-0.367, +0.279] | inconclusive |
| D3_dW7 | 0.05 | 512 | -0.0322 ± 0.1142 | [-0.255, +0.191] | inconclusive |
| D3_dW7 | 0.05 | 2000 | +0.0746 ± 0.0835 | [-0.098, +0.247] | inconclusive |

## 6. Equilibrium reference for the MD validation (N = 1000)

The measured K_app(rho) (not the dilute-limit K) is the reference that the Stage-2 MD composition must reproduce at the same density (equilibrium_reference.json).

| model | rho* | role | K_design | K_app ± SE | 95 % CI | K_app (2nd virial) | f_units ± SE |
|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 0.005 | dilute reference | 1.0561 | 1.0765 ± 0.0143 | [1.0312, 1.1219] | 1.0761 | 0.0105 ± 0.0001 |
| D2_dW6.5 | 0.01 | primary candidate | 1.0561 | 1.1018 ± 0.0099 | [1.0820, 1.1216] | 1.0970 | 0.0211 ± 0.0001 |
| D2_dW6.5 | 0.02 | finite-density sensitivity | 1.0561 | 1.1427 ± 0.0185 | [1.0837, 1.2017] | 1.1414 | 0.0419 ± 0.0006 |
| D2_dW6.5 | 0.05 | excluded | 1.0561 | 1.3834 ± 0.0176 | [1.3275, 1.4394] | 1.2988 | 0.1096 ± 0.0011 |
| D2_dW7 | 0.005 | dilute reference | 1.0561 | 1.0961 ± 0.0156 | [1.0463, 1.1459] | 1.0762 | 0.0107 ± 0.0001 |
| D2_dW7 | 0.01 | primary candidate | 1.0561 | 1.0877 ± 0.0094 | [1.0688, 1.1066] | 1.0971 | 0.0208 ± 0.0001 |
| D2_dW7 | 0.02 | finite-density sensitivity | 1.0561 | 1.1442 ± 0.0096 | [1.1250, 1.1635] | 1.1417 | 0.0420 ± 0.0002 |
| D2_dW7 | 0.05 | excluded | 1.0561 | 1.3662 ± 0.0192 | [1.3051, 1.4272] | 1.2996 | 0.1085 ± 0.0012 |
| D2_dW8 | 0.005 | dilute reference | 1.0561 | 1.0808 ± 0.0109 | [1.0589, 1.1027] | 1.0763 | 0.0106 ± 0.0001 |
| D2_dW8 | 0.01 | primary candidate | 1.0561 | 1.0898 ± 0.0117 | [1.0527, 1.1269] | 1.0973 | 0.0209 ± 0.0002 |
| D2_dW8 | 0.02 | finite-density sensitivity | 1.0561 | 1.1352 ± 0.0138 | [1.0913, 1.1792] | 1.1421 | 0.0417 ± 0.0005 |
| D2_dW8 | 0.05 | excluded | 1.0561 | 1.3665 ± 0.0119 | [1.3426, 1.3904] | 1.3009 | 0.1085 ± 0.0006 |
| D2_dW9 | 0.005 | dilute reference | 1.0561 | 1.0798 ± 0.0088 | [1.0621, 1.0975] | 1.0763 | 0.0106 ± 0.0000 |
| D2_dW9 | 0.01 | primary candidate | 1.0561 | 1.1054 ± 0.0097 | [1.0860, 1.1248] | 1.0975 | 0.0212 ± 0.0001 |
| D2_dW9 | 0.02 | finite-density sensitivity | 1.0561 | 1.1342 ± 0.0117 | [1.1108, 1.1576] | 1.1424 | 0.0416 ± 0.0004 |
| D2_dW9 | 0.05 | excluded | 1.0561 | 1.3437 ± 0.0145 | [1.2974, 1.3900] | 1.3018 | 0.1070 ± 0.0009 |
| D3_dW6.5 | 0.005 | dilute reference | 2.6921 | 2.7048 ± 0.0394 | [2.5794, 2.8303] | 2.7442 | 0.0257 ± 0.0004 |
| D3_dW6.5 | 0.01 | primary candidate | 2.6921 | 2.7678 ± 0.0413 | [2.6364, 2.8991] | 2.8002 | 0.0499 ± 0.0007 |
| D3_dW6.5 | 0.02 | finite-density sensitivity | 2.6921 | 2.9366 ± 0.0294 | [2.8778, 2.9953] | 2.9233 | 0.0959 ± 0.0007 |
| D3_dW6.5 | 0.05 | excluded | 2.6921 | 4.2418 ± 0.2056 | [3.5876, 4.8959] | 3.3868 | 0.2427 ± 0.0074 |
| D3_dW7 | 0.005 | dilute reference | 2.6921 | 2.7657 ± 0.0236 | [2.7186, 2.8128] | 2.7443 | 0.0262 ± 0.0001 |
| D3_dW7 | 0.01 | primary candidate | 2.6921 | 2.8265 ± 0.0284 | [2.7696, 2.8834] | 2.8004 | 0.0509 ± 0.0005 |
| D3_dW7 | 0.02 | finite-density sensitivity | 2.6921 | 2.9639 ± 0.0268 | [2.9104, 3.0175] | 2.9238 | 0.0967 ± 0.0003 |
| D3_dW7 | 0.05 | excluded | 2.6921 | 4.2237 ± 0.2023 | [3.5799, 4.8675] | 3.3882 | 0.2421 ± 0.0072 |
| D3_dW8 | 0.005 | dilute reference | 2.6921 | 2.7623 ± 0.0269 | [2.7084, 2.8162] | 2.7446 | 0.0262 ± 0.0002 |
| D3_dW8 | 0.01 | primary candidate | 2.6921 | 2.7401 ± 0.0319 | [2.6386, 2.8416] | 2.8010 | 0.0495 ± 0.0005 |
| D3_dW8 | 0.02 | finite-density sensitivity | 2.6921 | 2.9393 ± 0.0257 | [2.8574, 3.0212] | 2.9250 | 0.0960 ± 0.0007 |
| D3_dW8 | 0.05 | excluded | 2.6921 | 4.2001 ± 0.2562 | [3.3849, 5.0154] | 3.3919 | 0.2411 ± 0.0089 |
| D3_dW9 | 0.005 | dilute reference | 2.6921 | 2.7564 ± 0.0463 | [2.6091, 2.9036] | 2.7447 | 0.0261 ± 0.0004 |
| D3_dW9 | 0.01 | primary candidate | 2.6921 | 2.8038 ± 0.0279 | [2.7480, 2.8596] | 2.8012 | 0.0505 ± 0.0003 |
| D3_dW9 | 0.02 | finite-density sensitivity | 2.6921 | 2.9611 ± 0.0280 | [2.8722, 3.0501] | 2.9255 | 0.0966 ± 0.0008 |
| D3_dW9 | 0.05 | excluded | 2.6921 | 4.3074 ± 0.1917 | [3.6973, 4.9175] | 3.3933 | 0.2450 ± 0.0065 |
| D4_dW6.5 | 0.005 | dilute reference | 6.9162 | 7.1835 ± 0.0753 | [6.9440, 7.4230] | 7.0557 | 0.0630 ± 0.0006 |
| D4_dW6.5 | 0.01 | primary candidate | 6.9162 | 7.2414 ± 0.0600 | [7.0505, 7.4322] | 7.2133 | 0.1137 ± 0.0007 |
| D4_dW6.5 | 0.02 | finite-density sensitivity | 6.9162 | 7.7131 ± 0.0917 | [7.4212, 8.0050] | 7.5744 | 0.1982 ± 0.0016 |
| D4_dW6.5 | 0.05 | excluded | 6.9162 | 19.5927 ± 1.6908 | [16.2093, 22.9761] | 8.9862 | 0.5005 ± 0.0110 |
| D4_dW7 | 0.005 | dilute reference | 6.9162 | 7.0958 ± 0.0714 | [6.9529, 7.2387] | 7.0561 | 0.0623 ± 0.0004 |
| D4_dW7 | 0.01 | primary candidate | 6.9162 | 7.2956 ± 0.0944 | [6.9951, 7.5961] | 7.2140 | 0.1143 ± 0.0012 |
| D4_dW7 | 0.02 | finite-density sensitivity | 6.9162 | 7.6025 ± 0.0839 | [7.4347, 7.7703] | 7.5757 | 0.1963 ± 0.0010 |
| D4_dW7 | 0.05 | excluded | 6.9162 | 19.4245 ± 1.5971 | [16.2287, 22.6204] | 8.9889 | 0.4989 ± 0.0113 |
| D4_dW8 | 0.005 | dilute reference | 6.9162 | 7.1495 ± 0.1005 | [6.8298, 7.4693] | 7.0567 | 0.0627 ± 0.0008 |
| D4_dW8 | 0.01 | primary candidate | 6.9162 | 7.2040 ± 0.0767 | [6.9599, 7.4482] | 7.2152 | 0.1132 ± 0.0010 |
| D4_dW8 | 0.02 | finite-density sensitivity | 6.9162 | 7.5906 ± 0.0753 | [7.3510, 7.8302] | 7.5783 | 0.1961 ± 0.0013 |
| D4_dW8 | 0.05 | excluded | 6.9162 | 21.4466 ± 3.0176 | [11.8445, 31.0487] | 8.9970 | 0.5109 ± 0.0248 |
| D4_dW9 | 0.005 | dilute reference | 6.9162 | 7.0736 ± 0.0688 | [6.9359, 7.2113] | 7.0569 | 0.0622 ± 0.0005 |
| D4_dW9 | 0.01 | primary candidate | 6.9162 | 7.1922 ± 0.0807 | [7.0307, 7.3537] | 7.2157 | 0.1131 ± 0.0004 |
| D4_dW9 | 0.02 | finite-density sensitivity | 6.9162 | 7.5279 ± 0.1160 | [7.1588, 7.8970] | 7.5795 | 0.1950 ± 0.0020 |
| D4_dW9 | 0.05 | excluded | 6.9162 | 18.8806 ± 2.0107 | [12.4825, 25.2788] | 9.0009 | 0.4922 ± 0.0180 |

## 7. Dilute-limit theory and finite-density equilibrium

* K_app/K = rho_D / (rho_M^2 K) rises linearly at low density with the second-virial slope 4 B_MM - 2 B_MD (+3.7 to +3.8 for all models; the bound pair is excluded from B_MM). Over rho* = 0.005-0.02 the theory's chord slope is 4.1-5.1 (it curves upwards: the dimer-dimer term).
* The physical attractions lower Z below the ideal associating gas and raise S(0) above 1 + f_units; the measured Z and S(k_min) follow the second-virial predictions (tables of section 2).
* Measured minus second-virial K_app/K (in standard errors) at each density:
  * rho* = 0.005: mean +0.53, range -1.00 to +1.70 (12 models)
  * rho* = 0.01: mean -0.09, range -1.91 to +0.92 (12 models)
  * rho* = 0.02: mean +0.37, range -0.70 to +1.51 (12 models)
  * rho* = 0.05: mean +4.56, range +2.88 to +6.53 (12 models)
* Consequence: dilute-limit expressions (with K_design) describe rho* = 0.005 to ~2 %, rho* = 0.01 to ~4-5 %, rho* = 0.02 to ~9-11 %; Stage 2 compares the MD composition with the measured K_app(rho), and the transport analysis carries the density of each state.

## 8. Production density and system size

| family | density | N | size validated | note | sensitivity density |
|---|---|---|---|---|---|
| D2 | - | - | no | no accepted dilute state point | - |
| D3 | - | - | no | no accepted dilute state point | - |
| D4 | - | - | no | no accepted dilute state point | - |

## 9. Time step

Common validated time step: dt* = 5e-05 (criteria of patchy/numerics.py, unchanged). Failures at dt* = 1e-4:

* D2_dW7: fluid: T 0.9939 vs 0.9843; monomer_dimer: max|dE| 2.40e-02
* D3_dW7: fluid: T 0.9986 vs 0.9935
* D3_dW8: dimer_dimer: max|dE| 2.18e-02
* D4_dW7: fluid: drift/particle |mean|+2SE 2.25e-07 (mean 1.05e-07)
* D4_dW8: dimer_dimer: max|dE| 2.38e-02; dimer_dimer: drift*duration 1.01e-02

Assessment of dt* = 1e-4 (halves the MD cost of Stages 2 and 3, the dominant cost: of order 10^5 core-hours at 5e-5 against half that at 1e-4, IMPLEMENTATION_REPORT.md section 7):

* The few-body failures (D2_dW7, D3_dW8, D4_dW8) are the largest energy excursion over fixed, deterministic trajectories (8 replicas, the same initial conditions at every dt). More or longer runs cannot lower a maximum over trajectories that already exceed 0.02 k_BT; only a relaxed threshold could, and the criteria are not relaxed.
* The fluid failures (temperature shift, drift) are statistical and could be decided by longer runs, but they would not rescue the families: every family (D2, D3, D4) has a model with a deterministic few-body failure at 1e-4, and all barriers of a family must share a time step for the barrier comparison.
* Conclusion: extended 1e-4 runs cannot change the decision under the unchanged criteria, so none are submitted; dt* = 5e-5 is the common production time step.

## 10. Changes to the validation criteria

The first DelftBlue evaluation (single criterion) is archived unchanged in `archive/2026-12-19_initial/`.

| date | before | after | reason |
|---|---|---|---|
| 2026-12-20 | Single criterion per model and density: every MC replica within max(5 %, 3 SE) of K_design, at every density including 0.05 | Split into (1) potential-design validation: K/K_design - 1 extrapolated to rho* = 0 (90 % CI within +-3%) and barrier matching within each family at each density (all six pairwise differences, 90 % CI within +-3%, chi-squared reported); (2) dilute-gas validation per state point: K_app/K - 1 and Z/Z_ideal - 1 with 90 % CI within +-5% | The old criterion compared a finite-density measurement with the dilute-limit K: it mixed the design question with the nonideality of the state, and a non-significant deviation was taken as agreement. |
| 2026-12-20 | Replicas judged one by one | Replicas pooled; error = max(replica scatter, block errors); t intervals; replica consistency chi-squared (p >= 0.01) | Four replicas of one state are one measurement; agreement must be shown with an interval, not by the absence of a significant difference. |
| 2026-12-20 | Convergence: n_eff >= 200 (autocorrelation) and a blocking plateau | Unchanged threshold, applied to min(autocorrelation, blocking) n_eff per replica, plus equilibration (first vs second half, |z| <= 3.0) and error-estimate agreement (block-ratio vs blocking-plateau error within a factor 2.0); undersampled runs are extended (stage1.py extend-mc), not accepted | Requested: >= 200 effective samples per replica, equilibration, replica consistency, stable errors. |
| 2026-12-20 | Homogeneity: S(k_min) and dispersion below 2 (1 + f_units) | Unchanged, plus S(k_min) within 15% of the second-virial S(0) of the associating gas | The ideal-gas normalisation 1 + f_units ignores the attractive physical interactions, which raise S(0) by 5-25 % at rho* = 0.005-0.02. |
| 2026-12-20 | Densities 0.005, 0.01, 0.02, 0.05 treated alike | 0.005 dilute reference, 0.01 primary candidate, 0.02 optional finite-density sensitivity, 0.05 excluded from Stages 2 and 3 | rho* = 0.05 condenses (S(k_min) grows with N); 0.02 deviates ~9 % from ideal. |
| 2026-12-20 | Finite size on D3_dW7 only | D2_dW7, D3_dW7 and D4_dW7 at N = 512, 2000 against N = 1000 (D3_dW7 also N = 256); difference within +-3% (90 % CI) | Requested. |
| 2026-12-20 | Time step: largest common dt passing numerics.CRITERIA | Unchanged criteria; dt* = 5e-5 kept | dt* = 1e-4 fails deterministic few-body energy criteria in every family (see below). |

Superseded criterion on the same data: approved 5, rejected 43 (model, density) combinations.
