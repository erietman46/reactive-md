# Stage 1 validation (revised criteria)

Two questions are answered separately: is the realised potential the designed one (design validation), and is a state point close enough to the ideal associating gas for dilute-limit theory (dilute-gas validation)? Margins: design +-3%, match +-3%, dilute +-5%, finite_size +-3%. An interval decides, never the absence of a significant difference: equivalence means the 90 % confidence interval lies inside the margin (two one-sided tests at 5 %).

Readiness for Stage 2: **no**

## 1. Potential-design validation

### 1a. Zero-density extrapolation of K/K_design

Weighted linear fit of the replica values of K_app/K_design - 1 over rho* = 0.005, 0.01, 0.02 (N = 1000), covariance scaled by max(1, chi2/dof); cross-check: the measurements at rho* <= 0.01 divided by the second-virial K_app/K. Slopes: fitted, and the second-virial theory's straight line on the same points (its limiting slope 4 B_MM - 2 B_MD in brackets).

| model | K_design | intercept ± SE | 90 % CI | virial-corrected ± SE | slope (fit) | slope (theory) | fit chi2/dof | verdict |
|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 1.0561 | +0.0003 ± 0.0077 | [-0.013, +0.013] | +0.0037 ± 0.0039 | 4.40 ± 0.58 | 4.14 (3.71) | 25.8/32 | **equivalent** |
| D2_dW7 | 1.0561 | +0.0093 ± 0.0077 | [-0.004, +0.022] | +0.0063 ± 0.0044 | 3.53 ± 0.58 | 4.15 (3.73) | 30.2/31 | **equivalent** |
| D2_dW8 | 1.0561 | -0.0010 ± 0.0066 | [-0.012, +0.010] | -0.0009 ± 0.0035 | 3.84 ± 0.56 | 4.16 (3.75) | 34.2/35 | **equivalent** |
| D2_dW9 | 1.0561 | +0.0010 ± 0.0061 | [-0.009, +0.011] | +0.0030 ± 0.0035 | 4.21 ± 0.44 | 4.19 (3.76) | 25.4/33 | **equivalent** |
| D3_dW6.5 | 2.6921 | -0.0044 ± 0.0084 | [-0.019, +0.010] | +0.0018 ± 0.0050 | 4.91 ± 0.63 | 4.45 (3.73) | 21.2/22 | **equivalent** |
| D3_dW7 | 2.6921 | +0.0060 ± 0.0076 | [-0.007, +0.019] | +0.0076 ± 0.0045 | 4.27 ± 0.59 | 4.46 (3.74) | 17.2/18 | **equivalent** |
| D3_dW8 | 2.6921 | +0.0075 ± 0.0057 | [-0.003, +0.018] | +0.0067 ± 0.0033 | 3.95 ± 0.42 | 4.49 (3.76) | 10.4/15 | **equivalent** |
| D3_dW9 | 2.6921 | +0.0020 ± 0.0083 | [-0.012, +0.016] | +0.0024 ± 0.0041 | 4.07 ± 0.56 | 4.54 (3.77) | 16.9/19 | **equivalent** |
| D4_dW6.5 | 6.9162 | -0.0129 ± 0.0069 | [-0.025, -0.000] | +0.0032 ± 0.0032 | 6.14 ± 0.49 | 5.11 (3.74) | 10.2/10 | **equivalent** |
| D4_dW7 | 6.9162 | -0.0086 ± 0.0054 | [-0.018, +0.001] | +0.0029 ± 0.0031 | 5.65 ± 0.36 | 5.06 (3.75) | 11.2/13 | **equivalent** |
| D4_dW8 | 6.9162 | -0.0064 ± 0.0083 | [-0.021, +0.009] | +0.0032 ± 0.0042 | 5.42 ± 0.51 | 5.16 (3.77) | 5.3/10 | **equivalent** |
| D4_dW9 | 6.9162 | -0.0047 ± 0.0078 | [-0.019, +0.009] | +0.0025 ± 0.0046 | 5.41 ± 0.49 | 5.08 (3.77) | 11.8/11 | **equivalent** |

### 1b. Barrier matching within each family

All six pairwise differences of K_app/K_design - 1 between the barriers 6.5, 7, 8, 9 at each density (N = 1000), Welch degrees of freedom. The family passes at a density only if every pair is equivalent (intersection-union test: no multiplicity correction is needed for 'all equivalent').

| family | rho* | chi2 (dof) | p | max - min | pairs equivalent | widest 90 % CI | verdict |
|---|---|---|---|---|---|---|---|
| D2 | 0.005 | 2.52 (3) | 0.47 | 0.011 | 6/6 | [-0.002, +0.025] | **passed** |
| D2 | 0.01 | 0.18 (3) | 0.98 | 0.003 | 6/6 | [-0.011, +0.017] | **passed** |
| D2 | 0.02 | 3.42 (3) | 0.33 | 0.016 | 5/6 | [-0.001, +0.032] | **not shown** |
| D3 | 0.005 | 1.18 (3) | 0.76 | 0.008 | 6/6 | [-0.011, +0.026] | **passed** |
| D3 | 0.01 | 0.25 (3) | 0.97 | 0.004 | 6/6 | [-0.024, +0.015] | **passed** |
| D3 | 0.02 | 2.37 (3) | 0.50 | 0.011 | 6/6 | [-0.005, +0.028] | **passed** |
| D4 | 0.005 | 2.19 (3) | 0.53 | 0.010 | 5/6 | [-0.031, +0.014] | **not shown** |
| D4 | 0.01 | 2.06 (3) | 0.56 | 0.011 | 6/6 | [-0.006, +0.027] | **passed** |
| D4 | 0.02 | 2.60 (3) | 0.46 | 0.009 | 6/6 | [-0.002, +0.020] | **passed** |

<details><summary>All pairwise differences</summary>

| family | rho* | pair | difference ± SE | 90 % CI | 95 % CI | verdict |
|---|---|---|---|---|---|---|
| D2 | 0.005 | D2_dW6.5 - D2_dW7 | -0.0011 ± 0.0093 | [-0.017, +0.015] | [-0.020, +0.018] | equivalent |
| D2 | 0.005 | D2_dW6.5 - D2_dW8 | +0.0104 ± 0.0086 | [-0.004, +0.025] | [-0.007, +0.028] | equivalent |
| D2 | 0.005 | D2_dW6.5 - D2_dW9 | +0.0040 ± 0.0085 | [-0.010, +0.018] | [-0.013, +0.021] | equivalent |
| D2 | 0.005 | D2_dW7 - D2_dW8 | +0.0115 ± 0.0081 | [-0.002, +0.025] | [-0.005, +0.028] | equivalent |
| D2 | 0.005 | D2_dW7 - D2_dW9 | +0.0050 ± 0.0081 | [-0.009, +0.019] | [-0.011, +0.021] | equivalent |
| D2 | 0.005 | D2_dW8 - D2_dW9 | -0.0064 ± 0.0073 | [-0.019, +0.006] | [-0.021, +0.008] | equivalent |
| D2 | 0.01 | D2_dW6.5 - D2_dW7 | -0.0022 ± 0.0081 | [-0.016, +0.012] | [-0.019, +0.014] | equivalent |
| D2 | 0.01 | D2_dW6.5 - D2_dW8 | +0.0010 ± 0.0070 | [-0.011, +0.013] | [-0.013, +0.015] | equivalent |
| D2 | 0.01 | D2_dW6.5 - D2_dW9 | -0.0010 ± 0.0071 | [-0.013, +0.011] | [-0.015, +0.013] | equivalent |
| D2 | 0.01 | D2_dW7 - D2_dW8 | +0.0032 ± 0.0081 | [-0.011, +0.017] | [-0.014, +0.020] | equivalent |
| D2 | 0.01 | D2_dW7 - D2_dW9 | +0.0012 ± 0.0082 | [-0.013, +0.015] | [-0.015, +0.018] | equivalent |
| D2 | 0.01 | D2_dW8 - D2_dW9 | -0.0020 ± 0.0070 | [-0.014, +0.010] | [-0.016, +0.012] | equivalent |
| D2 | 0.02 | D2_dW6.5 - D2_dW7 | +0.0096 ± 0.0088 | [-0.006, +0.025] | [-0.009, +0.029] | equivalent |
| D2 | 0.02 | D2_dW6.5 - D2_dW8 | +0.0155 ± 0.0090 | [-0.001, +0.032] | [-0.004, +0.035] | inconclusive |
| D2 | 0.02 | D2_dW6.5 - D2_dW9 | +0.0045 ± 0.0076 | [-0.009, +0.018] | [-0.012, +0.021] | equivalent |
| D2 | 0.02 | D2_dW7 - D2_dW8 | +0.0059 ± 0.0092 | [-0.010, +0.022] | [-0.014, +0.026] | equivalent |
| D2 | 0.02 | D2_dW7 - D2_dW9 | -0.0052 ± 0.0077 | [-0.019, +0.009] | [-0.022, +0.012] | equivalent |
| D2 | 0.02 | D2_dW8 - D2_dW9 | -0.0111 ± 0.0081 | [-0.026, +0.003] | [-0.029, +0.007] | equivalent |
| D3 | 0.005 | D3_dW6.5 - D3_dW7 | -0.0071 ± 0.0089 | [-0.023, +0.008] | [-0.026, +0.011] | equivalent |
| D3 | 0.005 | D3_dW6.5 - D3_dW8 | -0.0065 ± 0.0081 | [-0.020, +0.007] | [-0.023, +0.010] | equivalent |
| D3 | 0.005 | D3_dW6.5 - D3_dW9 | +0.0005 ± 0.0110 | [-0.018, +0.020] | [-0.022, +0.024] | equivalent |
| D3 | 0.005 | D3_dW7 - D3_dW8 | +0.0006 ± 0.0075 | [-0.012, +0.014] | [-0.015, +0.016] | equivalent |
| D3 | 0.005 | D3_dW7 - D3_dW9 | +0.0077 ± 0.0106 | [-0.011, +0.026] | [-0.015, +0.030] | equivalent |
| D3 | 0.005 | D3_dW8 - D3_dW9 | +0.0071 ± 0.0098 | [-0.010, +0.024] | [-0.014, +0.028] | equivalent |
| D3 | 0.01 | D3_dW6.5 - D3_dW7 | -0.0043 ± 0.0108 | [-0.024, +0.015] | [-0.028, +0.020] | equivalent |
| D3 | 0.01 | D3_dW6.5 - D3_dW8 | -0.0037 ± 0.0096 | [-0.021, +0.014] | [-0.026, +0.018] | equivalent |
| D3 | 0.01 | D3_dW6.5 - D3_dW9 | -0.0017 ± 0.0094 | [-0.019, +0.016] | [-0.023, +0.020] | equivalent |
| D3 | 0.01 | D3_dW7 - D3_dW8 | +0.0006 ± 0.0088 | [-0.016, +0.017] | [-0.020, +0.021] | equivalent |
| D3 | 0.01 | D3_dW7 - D3_dW9 | +0.0026 ± 0.0087 | [-0.013, +0.018] | [-0.017, +0.022] | equivalent |
| D3 | 0.01 | D3_dW8 - D3_dW9 | +0.0021 ± 0.0071 | [-0.010, +0.015] | [-0.013, +0.017] | equivalent |
| D3 | 0.02 | D3_dW6.5 - D3_dW7 | +0.0024 ± 0.0095 | [-0.016, +0.021] | [-0.021, +0.026] | equivalent |
| D3 | 0.02 | D3_dW6.5 - D3_dW8 | +0.0077 ± 0.0082 | [-0.008, +0.024] | [-0.012, +0.028] | equivalent |
| D3 | 0.02 | D3_dW6.5 - D3_dW9 | +0.0114 ± 0.0084 | [-0.005, +0.028] | [-0.010, +0.033] | equivalent |
| D3 | 0.02 | D3_dW7 - D3_dW8 | +0.0053 ± 0.0080 | [-0.010, +0.021] | [-0.014, +0.025] | equivalent |
| D3 | 0.02 | D3_dW7 - D3_dW9 | +0.0091 ± 0.0082 | [-0.007, +0.025] | [-0.011, +0.030] | equivalent |
| D3 | 0.02 | D3_dW8 - D3_dW9 | +0.0038 ± 0.0067 | [-0.008, +0.016] | [-0.011, +0.019] | equivalent |
| D4 | 0.005 | D4_dW6.5 - D4_dW7 | +0.0090 ± 0.0089 | [-0.009, +0.027] | [-0.013, +0.031] | equivalent |
| D4 | 0.005 | D4_dW6.5 - D4_dW8 | +0.0002 ± 0.0125 | [-0.024, +0.025] | [-0.031, +0.031] | equivalent |
| D4 | 0.005 | D4_dW6.5 - D4_dW9 | -0.0010 ± 0.0099 | [-0.020, +0.018] | [-0.025, +0.023] | equivalent |
| D4 | 0.005 | D4_dW7 - D4_dW8 | -0.0088 ± 0.0109 | [-0.031, +0.014] | [-0.038, +0.020] | inconclusive |
| D4 | 0.005 | D4_dW7 - D4_dW9 | -0.0100 ± 0.0079 | [-0.024, +0.004] | [-0.028, +0.008] | equivalent |
| D4 | 0.005 | D4_dW8 - D4_dW9 | -0.0012 ± 0.0117 | [-0.025, +0.022] | [-0.031, +0.028] | equivalent |
| D4 | 0.01 | D4_dW6.5 - D4_dW7 | -0.0063 ± 0.0058 | [-0.016, +0.003] | [-0.018, +0.005] | equivalent |
| D4 | 0.01 | D4_dW6.5 - D4_dW8 | -0.0004 ± 0.0060 | [-0.010, +0.010] | [-0.012, +0.012] | equivalent |
| D4 | 0.01 | D4_dW6.5 - D4_dW9 | +0.0045 ± 0.0079 | [-0.012, +0.021] | [-0.016, +0.025] | equivalent |
| D4 | 0.01 | D4_dW7 - D4_dW8 | +0.0059 ± 0.0066 | [-0.005, +0.017] | [-0.007, +0.019] | equivalent |
| D4 | 0.01 | D4_dW7 - D4_dW9 | +0.0108 ± 0.0084 | [-0.006, +0.027] | [-0.010, +0.031] | equivalent |
| D4 | 0.01 | D4_dW8 - D4_dW9 | +0.0049 ± 0.0085 | [-0.012, +0.021] | [-0.016, +0.026] | equivalent |
| D4 | 0.02 | D4_dW6.5 - D4_dW7 | +0.0076 ± 0.0056 | [-0.003, +0.018] | [-0.006, +0.021] | equivalent |
| D4 | 0.02 | D4_dW6.5 - D4_dW8 | +0.0088 ± 0.0058 | [-0.002, +0.020] | [-0.005, +0.022] | equivalent |
| D4 | 0.02 | D4_dW6.5 - D4_dW9 | +0.0069 ± 0.0061 | [-0.005, +0.019] | [-0.008, +0.022] | equivalent |
| D4 | 0.02 | D4_dW7 - D4_dW8 | +0.0012 ± 0.0050 | [-0.007, +0.010] | [-0.009, +0.011] | equivalent |
| D4 | 0.02 | D4_dW7 - D4_dW9 | -0.0007 ± 0.0053 | [-0.011, +0.009] | [-0.013, +0.012] | equivalent |
| D4 | 0.02 | D4_dW8 - D4_dW9 | -0.0020 ± 0.0056 | [-0.012, +0.008] | [-0.015, +0.011] | equivalent |

</details>

## 2. Dilute-gas validation and nonideality

Measured deviations from the ideal associating gas of the design K (90 % CI), against the second-virial theory of the monomer-dimer mixture (patchy/virial.py, coefficients in models/virial_mixture.json). Z = beta P / rho (molecular virial pressure); Z_ideal = (rho_M + rho_D) / rho; S(k_min) of the unit centres against the ideal 1 + f_units and the second-virial S(0). Verdict: dilute (both 90 % CIs inside the margin), not dilute (a point estimate outside), inconclusive (estimates inside, intervals not). 'theory/margin': the larger second-virial deviation as a fraction of the margin (>= 1: unattainable by more sampling).

| model | rho* | K_app/K - 1 | 90 % CI | 2nd virial | Z/Z_id - 1 | 90 % CI | 2nd virial | S/(1+f) | S/S_virial | theory/margin | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 0.005 | +0.027 | [+0.015, +0.039] | +0.019 | -0.021 | [-0.022, -0.021] | -0.021 | 1.05 | 1.00 | 0.42 | dilute |
| D2_dW6.5 | 0.01 | +0.040 | [+0.032, +0.048] | +0.039 | -0.043 | [-0.043, -0.042] | -0.043 | 1.09 | 1.00 | 0.86 | dilute |
| D2_dW6.5 | 0.02 | +0.090 | [+0.079, +0.102] | +0.081 | -0.087 | [-0.088, -0.087] | -0.088 | 1.21 | 0.99 | 1.77 | not dilute |
| D2_dW6.5 | 0.05 | +0.310 | [+0.271, +0.349] | +0.230 | -0.235 | [-0.242, -0.228] | -0.238 | 2.11 | 1.05 | 4.75 | not dilute |
| D2_dW7 | 0.005 | +0.028 | [+0.017, +0.039] | +0.019 | -0.021 | [-0.021, -0.021] | -0.021 | 1.04 | 1.00 | 0.42 | dilute |
| D2_dW7 | 0.01 | +0.042 | [+0.031, +0.054] | +0.039 | -0.043 | [-0.043, -0.042] | -0.043 | 1.09 | 1.00 | 0.86 | inconclusive |
| D2_dW7 | 0.02 | +0.081 | [+0.068, +0.093] | +0.081 | -0.087 | [-0.088, -0.086] | -0.088 | 1.21 | 0.99 | 1.77 | not dilute |
| D2_dW7 | 0.05 | +0.294 | [+0.251, +0.336] | +0.231 | -0.234 | [-0.237, -0.231] | -0.238 | 1.98 | 0.98 | 4.75 | not dilute |
| D2_dW8 | 0.005 | +0.017 | [+0.008, +0.026] | +0.019 | -0.021 | [-0.021, -0.021] | -0.021 | 1.04 | 1.00 | 0.42 | dilute |
| D2_dW8 | 0.01 | +0.039 | [+0.031, +0.048] | +0.039 | -0.042 | [-0.042, -0.042] | -0.043 | 1.09 | 1.00 | 0.86 | dilute |
| D2_dW8 | 0.02 | +0.075 | [+0.062, +0.088] | +0.081 | -0.087 | [-0.088, -0.086] | -0.088 | 1.21 | 0.99 | 1.76 | not dilute |
| D2_dW8 | 0.05 | +0.294 | [+0.275, +0.313] | +0.232 | -0.237 | [-0.248, -0.227] | -0.238 | 2.03 | 1.01 | 4.75 | not dilute |
| D2_dW9 | 0.005 | +0.023 | [+0.015, +0.032] | +0.019 | -0.021 | [-0.021, -0.021] | -0.021 | 1.05 | 1.00 | 0.42 | dilute |
| D2_dW9 | 0.01 | +0.041 | [+0.033, +0.050] | +0.039 | -0.043 | [-0.043, -0.042] | -0.043 | 1.09 | 1.00 | 0.86 | dilute |
| D2_dW9 | 0.02 | +0.086 | [+0.078, +0.094] | +0.082 | -0.087 | [-0.088, -0.087] | -0.088 | 1.21 | 0.99 | 1.76 | not dilute |
| D2_dW9 | 0.05 | +0.272 | [+0.240, +0.305] | +0.233 | -0.230 | [-0.239, -0.222] | -0.238 | 1.97 | 0.98 | 4.75 | not dilute |
| D3_dW6.5 | 0.005 | +0.022 | [+0.010, +0.033] | +0.019 | -0.022 | [-0.022, -0.021] | -0.022 | 1.04 | 1.00 | 0.43 | dilute |
| D3_dW6.5 | 0.01 | +0.042 | [+0.025, +0.058] | +0.040 | -0.045 | [-0.046, -0.045] | -0.045 | 1.10 | 1.00 | 0.89 | inconclusive |
| D3_dW6.5 | 0.02 | +0.095 | [+0.078, +0.111] | +0.086 | -0.093 | [-0.094, -0.091] | -0.095 | 1.24 | 0.99 | 1.89 | not dilute |
| D3_dW6.5 | 0.05 | +0.576 | [+0.396, +0.755] | +0.258 | -0.309 | [-0.359, -0.259] | -0.270 | 12.52 | 5.07 | 5.41 | not dilute |
| D3_dW7 | 0.005 | +0.029 | [+0.018, +0.040] | +0.019 | -0.022 | [-0.022, -0.021] | -0.022 | 1.05 | 1.00 | 0.43 | dilute |
| D3_dW7 | 0.01 | +0.046 | [+0.032, +0.060] | +0.040 | -0.045 | [-0.046, -0.044] | -0.045 | 1.10 | 1.00 | 0.89 | inconclusive |
| D3_dW7 | 0.02 | +0.092 | [+0.077, +0.108] | +0.086 | -0.093 | [-0.094, -0.092] | -0.095 | 1.24 | 0.99 | 1.89 | not dilute |
| D3_dW7 | 0.05 | +0.569 | [+0.392, +0.746] | +0.259 | -0.324 | [-0.361, -0.287] | -0.270 | 13.83 | 5.60 | 5.41 | not dilute |
| D3_dW8 | 0.005 | +0.028 | [+0.020, +0.036] | +0.020 | -0.022 | [-0.023, -0.021] | -0.022 | 1.04 | 1.00 | 0.43 | dilute |
| D3_dW8 | 0.01 | +0.045 | [+0.034, +0.056] | +0.040 | -0.045 | [-0.046, -0.044] | -0.045 | 1.10 | 1.00 | 0.89 | inconclusive |
| D3_dW8 | 0.02 | +0.087 | [+0.079, +0.095] | +0.087 | -0.093 | [-0.096, -0.090] | -0.095 | 1.24 | 0.99 | 1.89 | not dilute |
| D3_dW8 | 0.05 | +0.560 | [+0.336, +0.784] | +0.260 | -0.324 | [-0.358, -0.290] | -0.270 | 12.62 | 5.10 | 5.41 | not dilute |
| D3_dW9 | 0.005 | +0.021 | [+0.005, +0.037] | +0.020 | -0.021 | [-0.022, -0.020] | -0.022 | 1.05 | 1.00 | 0.43 | dilute |
| D3_dW9 | 0.01 | +0.043 | [+0.035, +0.051] | +0.041 | -0.044 | [-0.045, -0.044] | -0.045 | 1.10 | 1.00 | 0.89 | inconclusive |
| D3_dW9 | 0.02 | +0.083 | [+0.072, +0.095] | +0.087 | -0.096 | [-0.099, -0.092] | -0.095 | 1.24 | 0.99 | 1.89 | not dilute |
| D3_dW9 | 0.05 | +0.600 | [+0.432, +0.768] | +0.260 | -0.324 | [-0.372, -0.277] | -0.270 | 9.33 | 3.78 | 5.41 | not dilute |
| D4_dW6.5 | 0.005 | +0.026 | [+0.008, +0.044] | +0.020 | -0.022 | [-0.023, -0.021] | -0.023 | 1.05 | 1.00 | 0.45 | dilute |
| D4_dW6.5 | 0.01 | +0.046 | [+0.040, +0.052] | +0.043 | -0.048 | [-0.052, -0.044] | -0.049 | 1.11 | 1.00 | 0.97 | inconclusive |
| D4_dW6.5 | 0.02 | +0.111 | [+0.101, +0.122] | +0.095 | -0.107 | [-0.111, -0.103] | -0.107 | 1.31 | 1.00 | 2.15 | not dilute |
| D4_dW6.5 | 0.05 | +1.833 | [+1.424, +2.241] | +0.299 | -0.654 | [-0.709, -0.600] | -0.323 | 77.41 | 20.77 | 6.47 | not dilute |
| D4_dW7 | 0.005 | +0.017 | [+0.009, +0.024] | +0.020 | -0.023 | [-0.024, -0.022] | -0.023 | 1.05 | 1.00 | 0.45 | dilute |
| D4_dW7 | 0.01 | +0.052 | [+0.045, +0.060] | +0.043 | -0.050 | [-0.052, -0.048] | -0.049 | 1.11 | 1.00 | 0.97 | not dilute |
| D4_dW7 | 0.02 | +0.104 | [+0.098, +0.109] | +0.095 | -0.107 | [-0.110, -0.103] | -0.107 | 1.32 | 1.01 | 2.15 | not dilute |
| D4_dW7 | 0.05 | +1.809 | [+1.423, +2.194] | +0.300 | -0.602 | [-0.644, -0.560] | -0.323 | 51.85 | 13.89 | 6.47 | not dilute |
| D4_dW8 | 0.005 | +0.025 | [+0.002, +0.049] | +0.020 | -0.024 | [-0.025, -0.023] | -0.023 | 1.05 | 1.00 | 0.45 | dilute |
| D4_dW8 | 0.01 | +0.046 | [+0.038, +0.054] | +0.043 | -0.050 | [-0.052, -0.048] | -0.049 | 1.11 | 1.00 | 0.97 | inconclusive |
| D4_dW8 | 0.02 | +0.102 | [+0.096, +0.109] | +0.096 | -0.107 | [-0.110, -0.103] | -0.107 | 1.29 | 0.99 | 2.15 | not dilute |
| D4_dW8 | 0.05 | +2.101 | [+1.074, +3.128] | +0.301 | -0.656 | [-0.828, -0.483] | -0.323 | 85.66 | 23.08 | 6.47 | not dilute |
| D4_dW9 | 0.005 | +0.027 | [+0.013, +0.040] | +0.020 | -0.025 | [-0.027, -0.023] | -0.023 | 1.05 | 1.00 | 0.45 | dilute |
| D4_dW9 | 0.01 | +0.041 | [+0.025, +0.058] | +0.043 | -0.046 | [-0.048, -0.044] | -0.049 | 1.11 | 1.00 | 0.97 | inconclusive |
| D4_dW9 | 0.02 | +0.104 | [+0.095, +0.114] | +0.096 | -0.106 | [-0.109, -0.103] | -0.107 | 1.31 | 1.00 | 2.15 | not dilute |
| D4_dW9 | 0.05 | +1.730 | [+1.046, +2.414] | +0.301 | -0.630 | [-0.760, -0.501] | -0.324 | 78.84 | 20.96 | 6.47 | not dilute |

## 3. Statistical convergence (N = 1000)

Per replica: n_eff >= 200 (smaller of the autocorrelation and blocking estimates), a blocking plateau, |z| <= 3.0 between the halves of the production, block-ratio and blocking-plateau errors within a factor 2.0; across replicas: chi-squared consistency p >= 0.01.

| model | rho* | min n_eff | max abs(halves z) | error ratio range | replica p | passed |
|---|---|---|---|---|---|---|
| D2_dW6.5 | 0.005 | 430 | 1.6 | 0.76-1.22 | 0.02 | yes |
| D2_dW6.5 | 0.01 | 227 | 1.6 | 0.85-1.22 | 0.92 | no |
| D2_dW6.5 | 0.02 | 204 | 2.8 | 0.89-1.06 | 0.21 | yes |
| D2_dW6.5 | 0.05 | 21 | 3.6 | 0.83-0.95 | 0.13 | no |
| D2_dW7 | 0.005 | 393 | 2.1 | 0.58-1.16 | 0.04 | yes |
| D2_dW7 | 0.01 | 231 | 2.9 | 0.61-1.58 | 0.01 | no |
| D2_dW7 | 0.02 | 261 | 1.7 | 0.60-1.07 | 0.02 | yes |
| D2_dW7 | 0.05 | 27 | 1.3 | 0.93-1.10 | 0.02 | no |
| D2_dW8 | 0.005 | 338 | 2.0 | 0.84-1.39 | 0.18 | yes |
| D2_dW8 | 0.01 | 208 | 2.4 | 0.75-1.20 | 0.40 | yes |
| D2_dW8 | 0.02 | 214 | 1.6 | 0.94-1.24 | 0.08 | no |
| D2_dW8 | 0.05 | 41 | 2.0 | 0.82-1.12 | 0.55 | no |
| D2_dW9 | 0.005 | 347 | 1.8 | 0.66-1.15 | 0.18 | yes |
| D2_dW9 | 0.01 | 223 | 1.8 | 0.74-1.11 | 0.80 | no |
| D2_dW9 | 0.02 | 217 | 1.4 | 0.82-1.20 | 0.19 | yes |
| D2_dW9 | 0.05 | 30 | 0.7 | 0.82-1.04 | 0.17 | no |
| D3_dW6.5 | 0.005 | 203 | 1.6 | 0.70-1.21 | 0.00 | no |
| D3_dW6.5 | 0.01 | 234 | 1.8 | 0.67-1.11 | 0.06 | yes |
| D3_dW6.5 | 0.02 | 221 | 0.8 | 0.79-0.98 | 0.12 | yes |
| D3_dW6.5 | 0.05 | 4 | 5.1 | 0.92-0.99 | 0.00 | no |
| D3_dW7 | 0.005 | 222 | 1.3 | 0.76-1.22 | 0.07 | yes |
| D3_dW7 | 0.01 | 219 | 0.8 | 0.81-1.21 | 0.11 | yes |
| D3_dW7 | 0.02 | 232 | 1.5 | 0.79-1.10 | 0.08 | yes |
| D3_dW7 | 0.05 | 3 | 5.5 | 0.94-0.97 | 0.00 | no |
| D3_dW8 | 0.005 | 265 | 1.6 | 0.86-1.06 | 0.81 | yes |
| D3_dW8 | 0.01 | 301 | 1.6 | 0.96-1.15 | 0.28 | yes |
| D3_dW8 | 0.02 | 265 | 1.8 | 0.87-1.08 | 0.51 | yes |
| D3_dW8 | 0.05 | 3 | 7.7 | 0.91-1.11 | 0.00 | no |
| D3_dW9 | 0.005 | 203 | 1.5 | 0.69-1.13 | 0.00 | no |
| D3_dW9 | 0.01 | 223 | 1.2 | 0.88-1.05 | 0.39 | yes |
| D3_dW9 | 0.02 | 236 | 0.7 | 0.74-1.09 | 0.16 | yes |
| D3_dW9 | 0.05 | 4 | 5.2 | 0.87-0.94 | 0.01 | no |
| D4_dW6.5 | 0.005 | 204 | 3.2 | 0.65-0.93 | 0.03 | no |
| D4_dW6.5 | 0.01 | 234 | 2.4 | 0.67-0.98 | 0.44 | no |
| D4_dW6.5 | 0.02 | 205 | 0.9 | 0.86-1.16 | 0.39 | yes |
| D4_dW6.5 | 0.05 | 3 | 8.4 | 0.90-1.14 | 0.68 | no |
| D4_dW7 | 0.005 | 247 | 1.1 | 0.79-1.21 | 0.57 | yes |
| D4_dW7 | 0.01 | 203 | 1.7 | 0.97-1.19 | 0.53 | yes |
| D4_dW7 | 0.02 | 229 | 1.2 | 0.68-1.08 | 0.31 | yes |
| D4_dW7 | 0.05 | 3 | 7.6 | 0.94-1.12 | 0.56 | no |
| D4_dW8 | 0.005 | 203 | 2.3 | 0.77-1.44 | 0.01 | no |
| D4_dW8 | 0.01 | 226 | 2.1 | 0.85-1.15 | 0.82 | yes |
| D4_dW8 | 0.02 | 207 | 0.8 | 0.72-0.98 | 0.71 | yes |
| D4_dW8 | 0.05 | 3 | 8.7 | 0.84-1.00 | 0.00 | no |
| D4_dW9 | 0.005 | 249 | 0.7 | 0.84-1.11 | 0.14 | yes |
| D4_dW9 | 0.01 | 270 | 1.3 | 0.67-1.02 | 0.01 | no |
| D4_dW9 | 0.02 | 249 | 1.9 | 0.82-1.09 | 0.27 | yes |
| D4_dW9 | 0.05 | 3 | 6.5 | 0.98-1.22 | 0.08 | no |

## 4. State-point acceptance (per family and density)

| family | rho* | role | design | matching | converged | homogeneous | dilute | verdict |
|---|---|---|---|---|---|---|---|---|
| D2 | 0.005 | dilute reference | yes | yes | yes | yes | yes | **accepted (dilute)** |
| D2 | 0.01 | primary candidate | yes | yes | no | yes | no | **rejected** |
| D2 | 0.02 | finite-density sensitivity | yes | no | no | yes | no | **rejected** |
| D2 | 0.05 | excluded | yes | no | no | no | no | **excluded** |
| D3 | 0.005 | dilute reference | yes | yes | no | yes | yes | **rejected** |
| D3 | 0.01 | primary candidate | yes | yes | yes | yes | no | **dilute-gas test inconclusive** |
| D3 | 0.02 | finite-density sensitivity | yes | yes | yes | yes | no | **accepted (finite-density sensitivity)** |
| D3 | 0.05 | excluded | yes | no | no | no | no | **excluded** |
| D4 | 0.005 | dilute reference | yes | no | no | yes | yes | **rejected** |
| D4 | 0.01 | primary candidate | yes | yes | no | yes | no | **rejected** |
| D4 | 0.02 | finite-density sensitivity | yes | yes | yes | yes | no | **accepted (finite-density sensitivity)** |
| D4 | 0.05 | excluded | yes | no | no | no | no | **excluded** |

## 5. Finite size

K_app/K - 1 at N against N = 1000 (difference, 90 % CI, equivalence margin +-3%).

| model | rho* | N | difference ± SE | 90 % CI | verdict |
|---|---|---|---|---|---|
| D2_dW7 | 0.005 | 512 | -0.0149 ± 0.0084 | [-0.029, -0.001] | equivalent |
| D2_dW7 | 0.005 | 2000 | -0.0045 ± 0.0080 | [-0.018, +0.009] | equivalent |
| D2_dW7 | 0.01 | 512 | -0.0019 ± 0.0081 | [-0.016, +0.012] | equivalent |
| D2_dW7 | 0.01 | 2000 | -0.0089 ± 0.0088 | [-0.024, +0.006] | equivalent |
| D2_dW7 | 0.02 | 512 | +0.0032 ± 0.0079 | [-0.011, +0.017] | equivalent |
| D2_dW7 | 0.02 | 2000 | +0.0060 ± 0.0077 | [-0.008, +0.020] | equivalent |
| D3_dW7 | 0.005 | 256 | -0.0133 ± 0.0076 | [-0.026, -0.000] | equivalent |
| D3_dW7 | 0.005 | 512 | -0.0082 ± 0.0076 | [-0.021, +0.005] | equivalent |
| D3_dW7 | 0.005 | 2000 | -0.0138 ± 0.0076 | [-0.027, -0.001] | equivalent |
| D3_dW7 | 0.01 | 256 | -0.0135 ± 0.0088 | [-0.029, +0.002] | equivalent |
| D3_dW7 | 0.01 | 512 | -0.0107 ± 0.0093 | [-0.027, +0.006] | equivalent |
| D3_dW7 | 0.01 | 2000 | -0.0073 ± 0.0108 | [-0.028, +0.013] | equivalent |
| D3_dW7 | 0.02 | 256 | +0.0061 ± 0.0080 | [-0.009, +0.021] | equivalent |
| D3_dW7 | 0.02 | 512 | -0.0113 ± 0.0104 | [-0.031, +0.008] | inconclusive |
| D3_dW7 | 0.02 | 2000 | -0.0022 ± 0.0074 | [-0.017, +0.013] | equivalent |
| D3_dW7 | 0.05 | 256 | -0.0442 ± 0.1570 | [-0.367, +0.279] | inconclusive |
| D3_dW7 | 0.05 | 512 | -0.0322 ± 0.1142 | [-0.255, +0.191] | inconclusive |
| D3_dW7 | 0.05 | 2000 | +0.0746 ± 0.0835 | [-0.098, +0.247] | inconclusive |
| D4_dW7 | 0.005 | 512 | +0.0025 ± 0.0073 | [-0.010, +0.015] | equivalent |
| D4_dW7 | 0.005 | 2000 | -0.0022 ± 0.0062 | [-0.013, +0.009] | equivalent |
| D4_dW7 | 0.01 | 512 | -0.0100 ± 0.0067 | [-0.021, +0.001] | equivalent |
| D4_dW7 | 0.01 | 2000 | -0.0092 ± 0.0056 | [-0.018, +0.000] | equivalent |
| D4_dW7 | 0.02 | 512 | -0.0033 ± 0.0050 | [-0.012, +0.005] | equivalent |
| D4_dW7 | 0.02 | 2000 | -0.0006 ± 0.0041 | [-0.007, +0.006] | equivalent |

## 6. Equilibrium reference for the MD validation (N = 1000)

The measured K_app(rho) (not the dilute-limit K) is the reference that the Stage-2 MD composition must reproduce at the same density (equilibrium_reference.json).

| model | rho* | role | K_design | K_app ± SE | 95 % CI | K_app (2nd virial) | f_units ± SE |
|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 0.005 | dilute reference | 1.0561 | 1.0849 ± 0.0072 | [1.0692, 1.1006] | 1.0761 | 0.0106 ± 0.0001 |
| D2_dW6.5 | 0.01 | primary candidate | 1.0561 | 1.0986 ± 0.0053 | [1.0882, 1.1090] | 1.0970 | 0.0210 ± 0.0001 |
| D2_dW6.5 | 0.02 | finite-density sensitivity | 1.0561 | 1.1513 ± 0.0064 | [1.1362, 1.1665] | 1.1414 | 0.0422 ± 0.0002 |
| D2_dW6.5 | 0.05 | excluded | 1.0561 | 1.3834 ± 0.0176 | [1.3275, 1.4394] | 1.2988 | 0.1096 ± 0.0011 |
| D2_dW7 | 0.005 | dilute reference | 1.0561 | 1.0860 ± 0.0066 | [1.0716, 1.1004] | 1.0762 | 0.0106 ± 0.0001 |
| D2_dW7 | 0.01 | primary candidate | 1.0561 | 1.1009 ± 0.0068 | [1.0861, 1.1157] | 1.0971 | 0.0211 ± 0.0001 |
| D2_dW7 | 0.02 | finite-density sensitivity | 1.0561 | 1.1412 ± 0.0067 | [1.1249, 1.1575] | 1.1417 | 0.0419 ± 0.0002 |
| D2_dW7 | 0.05 | excluded | 1.0561 | 1.3662 ± 0.0192 | [1.3051, 1.4272] | 1.2996 | 0.1085 ± 0.0012 |
| D2_dW8 | 0.005 | dilute reference | 1.0561 | 1.0739 ± 0.0055 | [1.0623, 1.0855] | 1.0763 | 0.0105 ± 0.0001 |
| D2_dW8 | 0.01 | primary candidate | 1.0561 | 1.0975 ± 0.0052 | [1.0863, 1.1088] | 1.0973 | 0.0210 ± 0.0001 |
| D2_dW8 | 0.02 | finite-density sensitivity | 1.0561 | 1.1349 ± 0.0071 | [1.1176, 1.1522] | 1.1421 | 0.0417 ± 0.0002 |
| D2_dW8 | 0.05 | excluded | 1.0561 | 1.3665 ± 0.0119 | [1.3426, 1.3904] | 1.3009 | 0.1085 ± 0.0006 |
| D2_dW9 | 0.005 | dilute reference | 1.0561 | 1.0807 ± 0.0054 | [1.0700, 1.0913] | 1.0763 | 0.0106 ± 0.0000 |
| D2_dW9 | 0.01 | primary candidate | 1.0561 | 1.0996 ± 0.0054 | [1.0890, 1.1102] | 1.0975 | 0.0211 ± 0.0001 |
| D2_dW9 | 0.02 | finite-density sensitivity | 1.0561 | 1.1466 ± 0.0047 | [1.1360, 1.1572] | 1.1424 | 0.0420 ± 0.0002 |
| D2_dW9 | 0.05 | excluded | 1.0561 | 1.3437 ± 0.0145 | [1.2974, 1.3900] | 1.3018 | 0.1070 ± 0.0009 |
| D3_dW6.5 | 0.005 | dilute reference | 2.6921 | 2.7501 ± 0.0179 | [2.7114, 2.7888] | 2.7442 | 0.0261 ± 0.0002 |
| D3_dW6.5 | 0.01 | primary candidate | 2.6921 | 2.8041 ± 0.0217 | [2.7484, 2.8599] | 2.8002 | 0.0505 ± 0.0004 |
| D3_dW6.5 | 0.02 | finite-density sensitivity | 2.6921 | 2.9467 ± 0.0185 | [2.8879, 3.0055] | 2.9233 | 0.0962 ± 0.0005 |
| D3_dW6.5 | 0.05 | excluded | 2.6921 | 4.2418 ± 0.2056 | [3.5876, 4.8959] | 3.3868 | 0.2427 ± 0.0074 |
| D3_dW7 | 0.005 | dilute reference | 2.6921 | 2.7693 ± 0.0161 | [2.7329, 2.8057] | 2.7443 | 0.0262 ± 0.0001 |
| D3_dW7 | 0.01 | primary candidate | 2.6921 | 2.8158 ± 0.0192 | [2.7663, 2.8653] | 2.8004 | 0.0507 ± 0.0003 |
| D3_dW7 | 0.02 | finite-density sensitivity | 2.6921 | 2.9404 ± 0.0176 | [2.8842, 2.9965] | 2.9238 | 0.0960 ± 0.0005 |
| D3_dW7 | 0.05 | excluded | 2.6921 | 4.2237 ± 0.2023 | [3.5799, 4.8675] | 3.3882 | 0.2421 ± 0.0072 |
| D3_dW8 | 0.005 | dilute reference | 2.6921 | 2.7677 ± 0.0124 | [2.7432, 2.7922] | 2.7446 | 0.0262 ± 0.0001 |
| D3_dW8 | 0.01 | primary candidate | 2.6921 | 2.8142 ± 0.0139 | [2.7757, 2.8528] | 2.8010 | 0.0507 ± 0.0002 |
| D3_dW8 | 0.02 | finite-density sensitivity | 2.6921 | 2.9260 ± 0.0123 | [2.9015, 2.9506] | 2.9250 | 0.0956 ± 0.0003 |
| D3_dW8 | 0.05 | excluded | 2.6921 | 4.2001 ± 0.2562 | [3.3849, 5.0154] | 3.3919 | 0.2411 ± 0.0089 |
| D3_dW9 | 0.005 | dilute reference | 2.6921 | 2.7487 ± 0.0234 | [2.6957, 2.8017] | 2.7447 | 0.0260 ± 0.0002 |
| D3_dW9 | 0.01 | primary candidate | 2.6921 | 2.8087 ± 0.0133 | [2.7824, 2.8350] | 2.8012 | 0.0506 ± 0.0002 |
| D3_dW9 | 0.02 | finite-density sensitivity | 2.6921 | 2.9159 ± 0.0132 | [2.8739, 2.9579] | 2.9255 | 0.0954 ± 0.0004 |
| D3_dW9 | 0.05 | excluded | 2.6921 | 4.3074 ± 0.1917 | [3.6973, 4.9175] | 3.3933 | 0.2450 ± 0.0065 |
| D4_dW6.5 | 0.005 | dilute reference | 6.9162 | 7.0935 ± 0.0527 | [6.9258, 7.2612] | 7.0557 | 0.0623 ± 0.0004 |
| D4_dW6.5 | 0.01 | primary candidate | 6.9162 | 7.2330 ± 0.0252 | [7.1827, 7.2833] | 7.2133 | 0.1136 ± 0.0003 |
| D4_dW6.5 | 0.02 | finite-density sensitivity | 6.9162 | 7.6855 ± 0.0309 | [7.5870, 7.7840] | 7.5744 | 0.1977 ± 0.0005 |
| D4_dW6.5 | 0.05 | excluded | 6.9162 | 19.5927 ± 1.6908 | [16.2093, 22.9761] | 8.9862 | 0.5005 ± 0.0110 |
| D4_dW7 | 0.005 | dilute reference | 6.9162 | 7.0312 ± 0.0324 | [6.9667, 7.0956] | 7.0561 | 0.0618 ± 0.0002 |
| D4_dW7 | 0.01 | primary candidate | 6.9162 | 7.2764 ± 0.0312 | [7.2143, 7.3386] | 7.2140 | 0.1141 ± 0.0004 |
| D4_dW7 | 0.02 | finite-density sensitivity | 6.9162 | 7.6331 ± 0.0229 | [7.5872, 7.6790] | 7.5757 | 0.1968 ± 0.0004 |
| D4_dW7 | 0.05 | excluded | 6.9162 | 19.4245 ± 1.5971 | [16.2287, 22.6204] | 8.9889 | 0.4989 ± 0.0113 |
| D4_dW8 | 0.005 | dilute reference | 6.9162 | 7.0919 ± 0.0683 | [6.8746, 7.3093] | 7.0567 | 0.0623 ± 0.0005 |
| D4_dW8 | 0.01 | primary candidate | 6.9162 | 7.2358 ± 0.0332 | [7.1693, 7.3022] | 7.2152 | 0.1136 ± 0.0002 |
| D4_dW8 | 0.02 | finite-density sensitivity | 6.9162 | 7.6245 ± 0.0258 | [7.5729, 7.6761] | 7.5783 | 0.1967 ± 0.0003 |
| D4_dW8 | 0.05 | excluded | 6.9162 | 21.4466 ± 3.0176 | [11.8445, 31.0487] | 8.9970 | 0.5109 ± 0.0248 |
| D4_dW9 | 0.005 | dilute reference | 6.9162 | 7.1006 ± 0.0437 | [6.9792, 7.2219] | 7.0569 | 0.0624 ± 0.0003 |
| D4_dW9 | 0.01 | primary candidate | 6.9162 | 7.2019 ± 0.0488 | [7.0465, 7.3573] | 7.2157 | 0.1132 ± 0.0006 |
| D4_dW9 | 0.02 | finite-density sensitivity | 6.9162 | 7.6380 ± 0.0288 | [7.5463, 7.7297] | 7.5795 | 0.1969 ± 0.0005 |
| D4_dW9 | 0.05 | excluded | 6.9162 | 18.8806 ± 2.0107 | [12.4825, 25.2788] | 9.0009 | 0.4922 ± 0.0180 |

## 7. Dilute-limit theory and finite-density equilibrium

* K_app/K = rho_D / (rho_M^2 K) rises linearly at low density with the second-virial slope 4 B_MM - 2 B_MD (+3.7 to +3.8 for all models; the bound pair is excluded from B_MM). Over rho* = 0.005-0.02 the theory's chord slope is 4.1-5.1 (it curves upwards: the dimer-dimer term).
* The physical attractions lower Z below the ideal associating gas and raise S(0) above 1 + f_units; the measured Z and S(k_min) follow the second-virial predictions (tables of section 2).
* Measured minus second-virial K_app/K (in standard errors) at each density:
  * rho* = 0.005: mean +0.70, range -0.77 to +1.86 (12 models)
  * rho* = 0.01: mean +0.58, range -0.28 to +2.00 (12 models)
  * rho* = 0.02: mean +1.07, range -1.02 to +3.59 (12 models)
  * rho* = 0.05: mean +4.56, range +2.88 to +6.53 (12 models)
* Consequence: dilute-limit expressions (with K_design) describe rho* = 0.005 to ~2 %, rho* = 0.01 to ~4-5 %, rho* = 0.02 to ~9-11 %; Stage 2 compares the MD composition with the measured K_app(rho), and the transport analysis carries the density of each state.

## 8. Production density and system size

| family | density | N | size validated | note | sensitivity density |
|---|---|---|---|---|---|
| D2 | 0.005 | 1000 | yes | N > 1000 equivalent within 3% | - |
| D3 | - | - | no | no accepted dilute state point | 0.02 |
| D4 | - | - | no | no accepted dilute state point | 0.02 |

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
| 2026-12-20 | Convergence: n_eff >= 200 (autocorrelation) and a blocking plateau | Unchanged threshold, applied to min(autocorrelation, blocking) n_eff per replica, plus equilibration (first vs second half, |z| <= 3.0) and error-estimate agreement (block-ratio vs blocking-plateau error within a factor 2.0); undersampled runs are extended (stage1.py extend-mc), not accepted; states whose pooled error exceeds 0.005 get more replicas (up to 24) | Requested: >= 200 effective samples per replica, equilibration, replica consistency, stable errors. |
| 2026-12-20 | Homogeneity: S(k_min) and dispersion below 2 (1 + f_units) | Unchanged, plus S(k_min) within 15% of the second-virial S(0) of the associating gas | The ideal-gas normalisation 1 + f_units ignores the attractive physical interactions, which raise S(0) by 5-25 % at rho* = 0.005-0.02. |
| 2026-12-20 | Densities 0.005, 0.01, 0.02, 0.05 treated alike | 0.005 dilute reference, 0.01 primary candidate, 0.02 optional finite-density sensitivity, 0.05 excluded from Stages 2 and 3 | rho* = 0.05 condenses (S(k_min) grows with N); 0.02 deviates ~9 % from ideal. |
| 2026-12-20 | Finite size on D3_dW7 only | D2_dW7, D3_dW7 and D4_dW7 at N = 512, 2000 against N = 1000 (D3_dW7 also N = 256); difference within +-3% (90 % CI) | Requested. |
| 2026-12-20 | Time step: largest common dt passing numerics.CRITERIA | Unchanged criteria; dt* = 5e-5 kept | dt* = 1e-4 fails deterministic few-body energy criteria in every family (see below). |

Superseded criterion on the same data: approved 6, rejected 42 (model, density) combinations.
