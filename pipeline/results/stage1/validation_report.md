# Stage 1 validation (revised criteria)

Two questions are answered separately: is the realised potential the designed one (design validation), and is a state point close enough to the ideal associating gas for dilute-limit theory (dilute-gas validation)? Margins: design +-3%, match +-3%, dilute +-5%, finite_size +-3%. An interval decides, never the absence of a significant difference: equivalence means the 90 % confidence interval lies inside the margin (two one-sided tests at 5 %).

Readiness for Stage 2: **no**

## 1. Potential-design validation

### 1a. Zero-density extrapolation of K/K_design

Weighted linear fit of the replica values of K_app/K_design - 1 over rho* = 0.005, 0.01, 0.02 (N = 1000), covariance scaled by max(1, chi2/dof); cross-check: the measurements at rho* <= 0.01 divided by the second-virial K_app/K. Slopes: fitted, and the second-virial theory's straight line on the same points (its limiting slope 4 B_MM - 2 B_MD in brackets).

| model | K_design | intercept ± SE | 90 % CI | virial-corrected ± SE | slope (fit) | slope (theory) | fit chi2/dof | verdict |
|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 1.0561 | +0.0007 ± 0.0056 | [-0.009, +0.010] | +0.0030 ± 0.0033 | 4.23 ± 0.36 | 4.14 (3.71) | 42.8/50 | **equivalent** |
| D2_dW7 | 1.0561 | +0.0025 ± 0.0058 | [-0.007, +0.012] | +0.0017 ± 0.0031 | 3.80 ± 0.44 | 4.15 (3.73) | 47.1/48 | **equivalent** |
| D2_dW8 | 1.0561 | -0.0005 ± 0.0058 | [-0.010, +0.009] | +0.0001 ± 0.0034 | 3.95 ± 0.36 | 4.18 (3.75) | 46.1/48 | **equivalent** |
| D2_dW9 | 1.0561 | +0.0014 ± 0.0064 | [-0.009, +0.012] | +0.0035 ± 0.0036 | 4.20 ± 0.46 | 4.19 (3.76) | 24.2/33 | **equivalent** |
| D3_dW6.5 | 2.6921 | -0.0087 ± 0.0052 | [-0.018, +0.000] | -0.0007 ± 0.0027 | 4.99 ± 0.39 | 4.48 (3.73) | 43.6/44 | **equivalent** |
| D3_dW7 | 2.6921 | +0.0014 ± 0.0058 | [-0.008, +0.011] | +0.0042 ± 0.0032 | 4.45 ± 0.43 | 4.47 (3.74) | 29.5/30 | **equivalent** |
| D3_dW8 | 2.6921 | +0.0074 ± 0.0060 | [-0.003, +0.018] | +0.0066 ± 0.0034 | 3.95 ± 0.45 | 4.49 (3.76) | 9.8/15 | **equivalent** |
| D3_dW9 | 2.6921 | +0.0033 ± 0.0049 | [-0.005, +0.012] | +0.0033 ± 0.0029 | 3.99 ± 0.41 | 4.48 (3.77) | 30.4/33 | **equivalent** |
| D4_dW6.5 | 6.9162 | -0.0130 ± 0.0044 | [-0.021, -0.005] | +0.0003 ± 0.0023 | 6.11 ± 0.38 | 5.00 (3.74) | 15.4/15 | **equivalent** |
| D4_dW7 | 6.9162 | -0.0086 ± 0.0057 | [-0.019, +0.002] | +0.0029 ± 0.0033 | 5.65 ± 0.38 | 5.06 (3.75) | 10.1/13 | **equivalent** |
| D4_dW8 | 6.9162 | -0.0059 ± 0.0038 | [-0.012, +0.001] | +0.0015 ± 0.0024 | 5.40 ± 0.32 | 5.03 (3.77) | 16.0/21 | **equivalent** |
| D4_dW9 | 6.9162 | -0.0095 ± 0.0054 | [-0.019, -0.000] | -0.0002 ± 0.0026 | 5.57 ± 0.42 | 5.08 (3.77) | 21.0/18 | **equivalent** |

### 1b. Barrier matching within each family

All six pairwise differences of K_app/K_design - 1 between the barriers 6.5, 7, 8, 9 at each density (N = 1000), Welch degrees of freedom. The family passes at a density only if every pair is equivalent (intersection-union test: no multiplicity correction is needed for 'all equivalent').

| family | rho* | chi2 (dof) | p | max - min | pairs equivalent | widest 90 % CI | verdict |
|---|---|---|---|---|---|---|---|
| D2 | 0.005 | 0.52 (3) | 0.91 | 0.004 | 6/6 | [-0.016, +0.008] | **passed** |
| D2 | 0.01 | 0.22 (3) | 0.98 | 0.003 | 6/6 | [-0.015, +0.009] | **passed** |
| D2 | 0.02 | 3.76 (3) | 0.29 | 0.007 | 6/6 | [-0.018, +0.004] | **passed** |
| D3 | 0.005 | 2.20 (3) | 0.53 | 0.009 | 6/6 | [-0.021, +0.002] | **passed** |
| D3 | 0.01 | 1.12 (3) | 0.77 | 0.006 | 6/6 | [-0.018, +0.005] | **passed** |
| D3 | 0.02 | 2.53 (3) | 0.47 | 0.009 | 6/6 | [-0.003, +0.021] | **passed** |
| D4 | 0.005 | 1.32 (3) | 0.73 | 0.007 | 6/6 | [-0.018, +0.004] | **passed** |
| D4 | 0.01 | 3.64 (3) | 0.30 | 0.011 | 6/6 | [+0.001, +0.021] | **passed** |
| D4 | 0.02 | 2.37 (3) | 0.50 | 0.009 | 6/6 | [-0.001, +0.019] | **passed** |

<details><summary>All pairwise differences</summary>

| family | rho* | pair | difference ± SE | 90 % CI | 95 % CI | verdict |
|---|---|---|---|---|---|---|
| D2 | 0.005 | D2_dW6.5 - D2_dW7 | +0.0012 ± 0.0068 | [-0.010, +0.013] | [-0.013, +0.015] | equivalent |
| D2 | 0.005 | D2_dW6.5 - D2_dW8 | +0.0045 ± 0.0068 | [-0.007, +0.016] | [-0.009, +0.018] | equivalent |
| D2 | 0.005 | D2_dW6.5 - D2_dW9 | +0.0002 ± 0.0071 | [-0.012, +0.012] | [-0.014, +0.014] | equivalent |
| D2 | 0.005 | D2_dW7 - D2_dW8 | +0.0033 ± 0.0070 | [-0.009, +0.015] | [-0.011, +0.017] | equivalent |
| D2 | 0.005 | D2_dW7 - D2_dW9 | -0.0010 ± 0.0073 | [-0.013, +0.011] | [-0.016, +0.014] | equivalent |
| D2 | 0.005 | D2_dW8 - D2_dW9 | -0.0042 ± 0.0073 | [-0.016, +0.008] | [-0.019, +0.010] | equivalent |
| D2 | 0.01 | D2_dW6.5 - D2_dW7 | +0.0005 ± 0.0065 | [-0.010, +0.011] | [-0.012, +0.013] | equivalent |
| D2 | 0.01 | D2_dW6.5 - D2_dW8 | +0.0009 ± 0.0072 | [-0.011, +0.013] | [-0.013, +0.015] | equivalent |
| D2 | 0.01 | D2_dW6.5 - D2_dW9 | -0.0021 ± 0.0072 | [-0.014, +0.010] | [-0.016, +0.012] | equivalent |
| D2 | 0.01 | D2_dW7 - D2_dW8 | +0.0004 ± 0.0065 | [-0.010, +0.011] | [-0.013, +0.013] | equivalent |
| D2 | 0.01 | D2_dW7 - D2_dW9 | -0.0026 ± 0.0065 | [-0.013, +0.008] | [-0.016, +0.010] | equivalent |
| D2 | 0.01 | D2_dW8 - D2_dW9 | -0.0030 ± 0.0072 | [-0.015, +0.009] | [-0.017, +0.011] | equivalent |
| D2 | 0.02 | D2_dW6.5 - D2_dW7 | +0.0069 ± 0.0057 | [-0.003, +0.017] | [-0.005, +0.019] | equivalent |
| D2 | 0.02 | D2_dW6.5 - D2_dW8 | +0.0073 ± 0.0045 | [-0.000, +0.015] | [-0.002, +0.016] | equivalent |
| D2 | 0.02 | D2_dW6.5 - D2_dW9 | +0.0001 ± 0.0057 | [-0.009, +0.010] | [-0.011, +0.011] | equivalent |
| D2 | 0.02 | D2_dW7 - D2_dW8 | +0.0004 ± 0.0056 | [-0.009, +0.010] | [-0.011, +0.012] | equivalent |
| D2 | 0.02 | D2_dW7 - D2_dW9 | -0.0068 ± 0.0066 | [-0.018, +0.004] | [-0.020, +0.007] | equivalent |
| D2 | 0.02 | D2_dW8 - D2_dW9 | -0.0073 ± 0.0056 | [-0.017, +0.002] | [-0.018, +0.004] | equivalent |
| D3 | 0.005 | D3_dW6.5 - D3_dW7 | -0.0078 ± 0.0069 | [-0.019, +0.004] | [-0.022, +0.006] | equivalent |
| D3 | 0.005 | D3_dW6.5 - D3_dW8 | -0.0093 ± 0.0068 | [-0.021, +0.002] | [-0.023, +0.004] | equivalent |
| D3 | 0.005 | D3_dW6.5 - D3_dW9 | -0.0044 ± 0.0060 | [-0.015, +0.006] | [-0.017, +0.008] | equivalent |
| D3 | 0.005 | D3_dW7 - D3_dW8 | -0.0015 ± 0.0069 | [-0.013, +0.010] | [-0.015, +0.012] | equivalent |
| D3 | 0.005 | D3_dW7 - D3_dW9 | +0.0033 ± 0.0062 | [-0.007, +0.014] | [-0.009, +0.016] | equivalent |
| D3 | 0.005 | D3_dW8 - D3_dW9 | +0.0049 ± 0.0061 | [-0.005, +0.015] | [-0.007, +0.017] | equivalent |
| D3 | 0.01 | D3_dW6.5 - D3_dW7 | -0.0031 ± 0.0056 | [-0.013, +0.007] | [-0.015, +0.009] | equivalent |
| D3 | 0.01 | D3_dW6.5 - D3_dW8 | -0.0061 ± 0.0062 | [-0.018, +0.005] | [-0.020, +0.008] | equivalent |
| D3 | 0.01 | D3_dW6.5 - D3_dW9 | -0.0040 ± 0.0062 | [-0.014, +0.006] | [-0.016, +0.008] | equivalent |
| D3 | 0.01 | D3_dW7 - D3_dW8 | -0.0030 ± 0.0068 | [-0.015, +0.009] | [-0.018, +0.012] | equivalent |
| D3 | 0.01 | D3_dW7 - D3_dW9 | -0.0009 ± 0.0068 | [-0.012, +0.011] | [-0.015, +0.013] | equivalent |
| D3 | 0.01 | D3_dW8 - D3_dW9 | +0.0021 ± 0.0073 | [-0.011, +0.015] | [-0.013, +0.018] | equivalent |
| D3 | 0.02 | D3_dW6.5 - D3_dW7 | +0.0005 ± 0.0059 | [-0.010, +0.011] | [-0.012, +0.013] | equivalent |
| D3 | 0.02 | D3_dW6.5 - D3_dW8 | +0.0051 ± 0.0062 | [-0.005, +0.016] | [-0.008, +0.018] | equivalent |
| D3 | 0.02 | D3_dW6.5 - D3_dW9 | +0.0089 ± 0.0063 | [-0.003, +0.021] | [-0.006, +0.024] | equivalent |
| D3 | 0.02 | D3_dW7 - D3_dW8 | +0.0046 ± 0.0065 | [-0.006, +0.015] | [-0.008, +0.018] | equivalent |
| D3 | 0.02 | D3_dW7 - D3_dW9 | +0.0084 ± 0.0066 | [-0.004, +0.020] | [-0.006, +0.023] | equivalent |
| D3 | 0.02 | D3_dW8 - D3_dW9 | +0.0038 ± 0.0069 | [-0.009, +0.016] | [-0.011, +0.019] | equivalent |
| D4 | 0.005 | D4_dW6.5 - D4_dW7 | +0.0029 ± 0.0059 | [-0.007, +0.013] | [-0.009, +0.015] | equivalent |
| D4 | 0.005 | D4_dW6.5 - D4_dW8 | -0.0019 ± 0.0043 | [-0.009, +0.005] | [-0.011, +0.007] | equivalent |
| D4 | 0.005 | D4_dW6.5 - D4_dW9 | -0.0040 ± 0.0054 | [-0.014, +0.005] | [-0.016, +0.008] | equivalent |
| D4 | 0.005 | D4_dW7 - D4_dW8 | -0.0048 ± 0.0057 | [-0.014, +0.005] | [-0.016, +0.006] | equivalent |
| D4 | 0.005 | D4_dW7 - D4_dW9 | -0.0069 ± 0.0065 | [-0.018, +0.004] | [-0.020, +0.006] | equivalent |
| D4 | 0.005 | D4_dW8 - D4_dW9 | -0.0021 ± 0.0051 | [-0.011, +0.007] | [-0.013, +0.009] | equivalent |
| D4 | 0.01 | D4_dW6.5 - D4_dW7 | -0.0077 ± 0.0059 | [-0.018, +0.002] | [-0.019, +0.004] | equivalent |
| D4 | 0.01 | D4_dW6.5 - D4_dW8 | -0.0019 ± 0.0062 | [-0.012, +0.008] | [-0.014, +0.010] | equivalent |
| D4 | 0.01 | D4_dW6.5 - D4_dW9 | +0.0034 ± 0.0050 | [-0.005, +0.012] | [-0.007, +0.014] | equivalent |
| D4 | 0.01 | D4_dW7 - D4_dW8 | +0.0059 ± 0.0069 | [-0.006, +0.017] | [-0.008, +0.020] | equivalent |
| D4 | 0.01 | D4_dW7 - D4_dW9 | +0.0111 ± 0.0059 | [+0.001, +0.021] | [-0.001, +0.023] | equivalent |
| D4 | 0.01 | D4_dW8 - D4_dW9 | +0.0052 ± 0.0062 | [-0.005, +0.016] | [-0.007, +0.018] | equivalent |
| D4 | 0.02 | D4_dW6.5 - D4_dW7 | +0.0076 ± 0.0058 | [-0.002, +0.017] | [-0.004, +0.019] | equivalent |
| D4 | 0.02 | D4_dW6.5 - D4_dW8 | +0.0088 ± 0.0061 | [-0.001, +0.019] | [-0.003, +0.021] | equivalent |
| D4 | 0.02 | D4_dW6.5 - D4_dW9 | +0.0069 ± 0.0063 | [-0.004, +0.018] | [-0.007, +0.020] | equivalent |
| D4 | 0.02 | D4_dW7 - D4_dW8 | +0.0012 ± 0.0053 | [-0.007, +0.010] | [-0.009, +0.012] | equivalent |
| D4 | 0.02 | D4_dW7 - D4_dW9 | -0.0007 ± 0.0054 | [-0.011, +0.009] | [-0.013, +0.012] | equivalent |
| D4 | 0.02 | D4_dW8 - D4_dW9 | -0.0020 ± 0.0057 | [-0.012, +0.008] | [-0.015, +0.011] | equivalent |

</details>

## 2. Dilute-gas validation and nonideality

Measured deviations from the ideal associating gas of the design K (90 % CI), against the second-virial theory of the monomer-dimer mixture (patchy/virial.py, coefficients in models/virial_mixture.json). Z = beta P / rho (molecular virial pressure); Z_ideal = (rho_M + rho_D) / rho; S(k_min) of the unit centres against the ideal 1 + f_units and the second-virial S(0). Verdict: dilute (both 90 % CIs inside the margin), not dilute (a point estimate outside), inconclusive (estimates inside, intervals not). 'theory/margin': the larger second-virial deviation as a fraction of the margin (>= 1: unattainable by more sampling).

| model | rho* | K_app/K - 1 | 90 % CI | 2nd virial | Z/Z_id - 1 | 90 % CI | 2nd virial | S/(1+f) | S/S_virial | theory/margin | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 0.005 | +0.024 | [+0.016, +0.032] | +0.019 | -0.021 | [-0.021, -0.021] | -0.021 | 1.04 | 1.00 | 0.42 | dilute |
| D2_dW6.5 | 0.01 | +0.040 | [+0.032, +0.049] | +0.039 | -0.043 | [-0.043, -0.042] | -0.043 | 1.09 | 1.00 | 0.86 | dilute |
| D2_dW6.5 | 0.02 | +0.086 | [+0.080, +0.091] | +0.081 | -0.087 | [-0.087, -0.086] | -0.088 | 1.21 | 0.99 | 1.77 | not dilute |
| D2_dW6.5 | 0.05 | +0.310 | [+0.271, +0.349] | +0.230 | -0.235 | [-0.242, -0.228] | -0.238 | 2.11 | 1.05 | 4.75 | not dilute |
| D2_dW7 | 0.005 | +0.022 | [+0.014, +0.031] | +0.019 | -0.021 | [-0.021, -0.021] | -0.021 | 1.04 | 1.00 | 0.42 | dilute |
| D2_dW7 | 0.01 | +0.040 | [+0.033, +0.047] | +0.039 | -0.042 | [-0.043, -0.042] | -0.043 | 1.09 | 1.00 | 0.86 | dilute |
| D2_dW7 | 0.02 | +0.079 | [+0.070, +0.088] | +0.081 | -0.087 | [-0.088, -0.087] | -0.088 | 1.21 | 0.99 | 1.77 | not dilute |
| D2_dW7 | 0.05 | +0.294 | [+0.251, +0.336] | +0.231 | -0.234 | [-0.237, -0.231] | -0.238 | 1.98 | 0.98 | 4.75 | not dilute |
| D2_dW8 | 0.005 | +0.019 | [+0.010, +0.028] | +0.019 | -0.021 | [-0.021, -0.021] | -0.021 | 1.04 | 1.00 | 0.42 | dilute |
| D2_dW8 | 0.01 | +0.039 | [+0.031, +0.048] | +0.039 | -0.042 | [-0.042, -0.042] | -0.043 | 1.09 | 1.00 | 0.86 | dilute |
| D2_dW8 | 0.02 | +0.078 | [+0.073, +0.084] | +0.081 | -0.087 | [-0.087, -0.086] | -0.088 | 1.21 | 0.99 | 1.76 | not dilute |
| D2_dW8 | 0.05 | +0.294 | [+0.274, +0.314] | +0.232 | -0.237 | [-0.248, -0.227] | -0.238 | 2.03 | 1.01 | 4.75 | not dilute |
| D2_dW9 | 0.005 | +0.023 | [+0.014, +0.032] | +0.019 | -0.021 | [-0.021, -0.021] | -0.021 | 1.05 | 1.00 | 0.42 | dilute |
| D2_dW9 | 0.01 | +0.042 | [+0.034, +0.051] | +0.039 | -0.043 | [-0.043, -0.042] | -0.043 | 1.09 | 1.00 | 0.86 | inconclusive |
| D2_dW9 | 0.02 | +0.086 | [+0.078, +0.093] | +0.082 | -0.087 | [-0.088, -0.087] | -0.088 | 1.21 | 0.99 | 1.76 | not dilute |
| D2_dW9 | 0.05 | +0.272 | [+0.240, +0.305] | +0.233 | -0.230 | [-0.239, -0.222] | -0.238 | 1.97 | 0.98 | 4.75 | not dilute |
| D3_dW6.5 | 0.005 | +0.019 | [+0.011, +0.027] | +0.019 | -0.022 | [-0.022, -0.021] | -0.022 | 1.04 | 1.00 | 0.43 | dilute |
| D3_dW6.5 | 0.01 | +0.039 | [+0.033, +0.045] | +0.040 | -0.045 | [-0.045, -0.044] | -0.045 | 1.10 | 1.00 | 0.89 | dilute |
| D3_dW6.5 | 0.02 | +0.092 | [+0.084, +0.100] | +0.086 | -0.092 | [-0.093, -0.091] | -0.095 | 1.24 | 0.99 | 1.89 | not dilute |
| D3_dW6.5 | 0.05 | +0.576 | [+0.396, +0.755] | +0.258 | -0.309 | [-0.359, -0.259] | -0.270 | 12.52 | 5.07 | 5.41 | not dilute |
| D3_dW7 | 0.005 | +0.027 | [+0.018, +0.035] | +0.019 | -0.022 | [-0.022, -0.021] | -0.022 | 1.05 | 1.00 | 0.43 | dilute |
| D3_dW7 | 0.01 | +0.042 | [+0.034, +0.050] | +0.040 | -0.044 | [-0.045, -0.044] | -0.045 | 1.10 | 1.00 | 0.89 | inconclusive |
| D3_dW7 | 0.02 | +0.092 | [+0.084, +0.099] | +0.086 | -0.093 | [-0.094, -0.092] | -0.095 | 1.24 | 1.00 | 1.89 | not dilute |
| D3_dW7 | 0.05 | +0.569 | [+0.392, +0.746] | +0.259 | -0.324 | [-0.361, -0.287] | -0.270 | 13.83 | 5.60 | 5.41 | not dilute |
| D3_dW8 | 0.005 | +0.028 | [+0.020, +0.036] | +0.020 | -0.022 | [-0.023, -0.021] | -0.022 | 1.04 | 1.00 | 0.43 | dilute |
| D3_dW8 | 0.01 | +0.045 | [+0.034, +0.056] | +0.040 | -0.045 | [-0.046, -0.044] | -0.045 | 1.10 | 1.00 | 0.89 | inconclusive |
| D3_dW8 | 0.02 | +0.087 | [+0.079, +0.095] | +0.087 | -0.093 | [-0.096, -0.090] | -0.095 | 1.24 | 0.99 | 1.89 | not dilute |
| D3_dW8 | 0.05 | +0.560 | [+0.336, +0.784] | +0.260 | -0.324 | [-0.358, -0.290] | -0.270 | 12.62 | 5.10 | 5.41 | not dilute |
| D3_dW9 | 0.005 | +0.023 | [+0.017, +0.029] | +0.020 | -0.021 | [-0.022, -0.021] | -0.022 | 1.05 | 1.00 | 0.43 | dilute |
| D3_dW9 | 0.01 | +0.043 | [+0.035, +0.052] | +0.041 | -0.044 | [-0.045, -0.044] | -0.045 | 1.10 | 1.00 | 0.89 | inconclusive |
| D3_dW9 | 0.02 | +0.083 | [+0.072, +0.095] | +0.087 | -0.096 | [-0.099, -0.092] | -0.095 | 1.24 | 0.99 | 1.89 | not dilute |
| D3_dW9 | 0.05 | +0.600 | [+0.432, +0.768] | +0.260 | -0.324 | [-0.372, -0.277] | -0.270 | 9.33 | 3.78 | 5.41 | not dilute |
| D4_dW6.5 | 0.005 | +0.020 | [+0.014, +0.026] | +0.020 | -0.023 | [-0.023, -0.022] | -0.023 | 1.05 | 1.00 | 0.45 | dilute |
| D4_dW6.5 | 0.01 | +0.044 | [+0.038, +0.050] | +0.043 | -0.047 | [-0.050, -0.044] | -0.049 | 1.11 | 1.00 | 0.97 | inconclusive |
| D4_dW6.5 | 0.02 | +0.111 | [+0.103, +0.119] | +0.095 | -0.107 | [-0.111, -0.103] | -0.107 | 1.31 | 1.00 | 2.15 | not dilute |
| D4_dW6.5 | 0.05 | +1.833 | [+1.403, +2.263] | +0.299 | -0.654 | [-0.709, -0.600] | -0.323 | 77.41 | 20.77 | 6.47 | not dilute |
| D4_dW7 | 0.005 | +0.017 | [+0.008, +0.025] | +0.020 | -0.023 | [-0.024, -0.022] | -0.023 | 1.05 | 1.00 | 0.45 | dilute |
| D4_dW7 | 0.01 | +0.052 | [+0.044, +0.060] | +0.043 | -0.050 | [-0.052, -0.048] | -0.049 | 1.11 | 1.00 | 0.97 | not dilute |
| D4_dW7 | 0.02 | +0.104 | [+0.098, +0.109] | +0.095 | -0.107 | [-0.110, -0.103] | -0.107 | 1.32 | 1.01 | 2.15 | not dilute |
| D4_dW7 | 0.05 | +1.809 | [+1.402, +2.215] | +0.300 | -0.602 | [-0.644, -0.560] | -0.323 | 51.85 | 13.89 | 6.47 | not dilute |
| D4_dW8 | 0.005 | +0.021 | [+0.017, +0.026] | +0.020 | -0.023 | [-0.024, -0.022] | -0.023 | 1.05 | 1.00 | 0.45 | dilute |
| D4_dW8 | 0.01 | +0.046 | [+0.038, +0.055] | +0.043 | -0.050 | [-0.052, -0.048] | -0.049 | 1.11 | 1.00 | 0.97 | inconclusive |
| D4_dW8 | 0.02 | +0.102 | [+0.096, +0.109] | +0.096 | -0.107 | [-0.110, -0.103] | -0.107 | 1.29 | 0.99 | 2.15 | not dilute |
| D4_dW8 | 0.05 | +2.101 | [+1.074, +3.128] | +0.301 | -0.656 | [-0.828, -0.483] | -0.323 | 85.66 | 23.08 | 6.47 | not dilute |
| D4_dW9 | 0.005 | +0.024 | [+0.015, +0.032] | +0.020 | -0.024 | [-0.025, -0.022] | -0.023 | 1.05 | 1.00 | 0.45 | dilute |
| D4_dW9 | 0.01 | +0.041 | [+0.034, +0.048] | +0.043 | -0.047 | [-0.048, -0.046] | -0.049 | 1.11 | 1.00 | 0.97 | dilute |
| D4_dW9 | 0.02 | +0.104 | [+0.095, +0.114] | +0.096 | -0.106 | [-0.109, -0.103] | -0.107 | 1.31 | 1.00 | 2.15 | not dilute |
| D4_dW9 | 0.05 | +1.730 | [+1.046, +2.414] | +0.301 | -0.630 | [-0.760, -0.501] | -0.324 | 78.84 | 20.96 | 6.47 | not dilute |

## 3. Statistical convergence (N = 1000)

Per replica: n_eff >= 200 (smaller of the autocorrelation and blocking estimates), a blocking plateau, |z| <= 3.0 between the halves of the production, block-ratio and blocking-plateau errors within a factor 2.0; across replicas: Cochran's Q consistency p >= 0.01, its null distribution simulated with the per-run block errors treated as the 15-degree-of-freedom estimates they are.

Global calibration over all states (rho* <= 0.02): Q/dof = 1.265 against 1.140 expected for consistent replicas (593 dof, p = 0.0485): the replica scatter exceeds the per-run block errors by a variance factor 1.110; every block error is therefore scaled by 1.053 (never below 1) before pooling and testing.

| model | rho* | min n_eff | max abs(halves z) | error ratio range | replica p | passed |
|---|---|---|---|---|---|---|
| D2_dW6.5 | 0.005 | 430 | 2.7 | 0.76-1.47 | 0.20 | yes |
| D2_dW6.5 | 0.01 | 227 | 1.6 | 0.85-1.19 | 0.95 | yes |
| D2_dW6.5 | 0.02 | 204 | 2.8 | 0.81-1.06 | 0.73 | yes |
| D2_dW6.5 | 0.05 | 21 | 3.6 | 0.83-0.95 | 0.20 | no |
| D2_dW7 | 0.005 | 352 | 2.1 | 0.58-1.16 | 0.03 | yes |
| D2_dW7 | 0.01 | 231 | 2.9 | 0.61-1.28 | 0.45 | yes |
| D2_dW7 | 0.02 | 254 | 1.7 | 0.60-1.07 | 0.21 | yes |
| D2_dW7 | 0.05 | 27 | 1.3 | 0.93-1.10 | 0.07 | no |
| D2_dW8 | 0.005 | 338 | 2.0 | 0.84-1.39 | 0.39 | yes |
| D2_dW8 | 0.01 | 208 | 2.4 | 0.75-1.20 | 0.59 | yes |
| D2_dW8 | 0.02 | 208 | 1.8 | 0.84-1.24 | 0.61 | yes |
| D2_dW8 | 0.05 | 41 | 2.0 | 0.82-1.12 | 0.63 | no |
| D2_dW9 | 0.005 | 347 | 1.8 | 0.66-1.15 | 0.36 | yes |
| D2_dW9 | 0.01 | 223 | 1.8 | 0.74-1.11 | 0.82 | yes |
| D2_dW9 | 0.02 | 217 | 1.4 | 0.82-1.20 | 0.36 | yes |
| D2_dW9 | 0.05 | 30 | 0.7 | 0.82-1.04 | 0.26 | no |
| D3_dW6.5 | 0.005 | 203 | 1.6 | 0.70-1.27 | 0.01 | no |
| D3_dW6.5 | 0.01 | 230 | 1.8 | 0.67-1.11 | 0.46 | yes |
| D3_dW6.5 | 0.02 | 221 | 0.8 | 0.79-1.01 | 0.50 | yes |
| D3_dW6.5 | 0.05 | 4 | 5.1 | 0.92-0.99 | 0.00 | no |
| D3_dW7 | 0.005 | 222 | 1.5 | 0.76-1.22 | 0.20 | yes |
| D3_dW7 | 0.01 | 219 | 1.3 | 0.57-1.22 | 0.19 | yes |
| D3_dW7 | 0.02 | 209 | 2.4 | 0.79-1.12 | 0.35 | yes |
| D3_dW7 | 0.05 | 3 | 5.5 | 0.94-0.97 | 0.00 | no |
| D3_dW8 | 0.005 | 265 | 1.6 | 0.86-1.06 | 0.88 | yes |
| D3_dW8 | 0.01 | 301 | 1.6 | 0.96-1.15 | 0.41 | yes |
| D3_dW8 | 0.02 | 265 | 1.8 | 0.87-1.08 | 0.58 | yes |
| D3_dW8 | 0.05 | 3 | 7.7 | 0.91-1.11 | 0.02 | no |
| D3_dW9 | 0.005 | 203 | 2.8 | 0.62-1.28 | 0.51 | yes |
| D3_dW9 | 0.01 | 223 | 1.2 | 0.88-1.05 | 0.53 | yes |
| D3_dW9 | 0.02 | 236 | 0.7 | 0.74-1.09 | 0.25 | yes |
| D3_dW9 | 0.05 | 4 | 5.2 | 0.87-0.94 | 0.08 | no |
| D4_dW6.5 | 0.005 | 204 | 1.3 | 0.64-1.06 | 0.39 | yes |
| D4_dW6.5 | 0.01 | 234 | 2.4 | 0.67-1.02 | 0.52 | yes |
| D4_dW6.5 | 0.02 | 205 | 0.9 | 0.86-1.16 | 0.47 | yes |
| D4_dW6.5 | 0.05 | 3 | 8.4 | 0.90-1.14 | 0.78 | no |
| D4_dW7 | 0.005 | 247 | 1.1 | 0.79-1.21 | 0.69 | yes |
| D4_dW7 | 0.01 | 203 | 1.7 | 0.97-1.19 | 0.61 | yes |
| D4_dW7 | 0.02 | 229 | 1.2 | 0.68-1.08 | 0.40 | yes |
| D4_dW7 | 0.05 | 3 | 7.6 | 0.94-1.12 | 0.64 | no |
| D4_dW8 | 0.005 | 265 | 2.7 | 0.72-1.34 | 0.32 | yes |
| D4_dW8 | 0.01 | 226 | 2.1 | 0.85-1.15 | 0.86 | yes |
| D4_dW8 | 0.02 | 207 | 0.8 | 0.72-0.98 | 0.76 | yes |
| D4_dW8 | 0.05 | 3 | 8.7 | 0.84-1.00 | 0.02 | no |
| D4_dW9 | 0.005 | 249 | 0.7 | 0.84-1.11 | 0.37 | yes |
| D4_dW9 | 0.01 | 256 | 2.3 | 0.67-1.05 | 0.17 | yes |
| D4_dW9 | 0.02 | 249 | 1.9 | 0.82-1.09 | 0.35 | yes |
| D4_dW9 | 0.05 | 3 | 6.5 | 0.98-1.22 | 0.31 | no |

## 4. State-point acceptance (per family and density)

| family | rho* | role | design | matching | converged | homogeneous | dilute | verdict |
|---|---|---|---|---|---|---|---|---|
| D2 | 0.005 | common production density | yes | yes | yes | yes | yes | **accepted (dilute)** |
| D2 | 0.01 | finite-density sensitivity | yes | yes | yes | yes | no | **accepted (finite-density sensitivity)** |
| D2 | 0.02 | finite-density sensitivity | yes | yes | yes | yes | no | **accepted (finite-density sensitivity)** |
| D2 | 0.05 | excluded | yes | no | no | no | no | **excluded** |
| D3 | 0.005 | common production density | yes | yes | no | yes | yes | **rejected** |
| D3 | 0.01 | finite-density sensitivity | yes | yes | yes | yes | no | **accepted (finite-density sensitivity)** |
| D3 | 0.02 | finite-density sensitivity | yes | yes | yes | yes | no | **accepted (finite-density sensitivity)** |
| D3 | 0.05 | excluded | yes | no | no | no | no | **excluded** |
| D4 | 0.005 | common production density | yes | yes | yes | yes | yes | **accepted (dilute)** |
| D4 | 0.01 | finite-density sensitivity | yes | yes | yes | yes | no | **accepted (finite-density sensitivity)** |
| D4 | 0.02 | finite-density sensitivity | yes | yes | yes | yes | no | **accepted (finite-density sensitivity)** |
| D4 | 0.05 | excluded | yes | no | no | no | no | **excluded** |

## 5. Finite size

K_app/K - 1 at N against N = 1000 (difference, 90 % CI, equivalence margin +-3%).

| model | rho* | N | difference ± SE | 90 % CI | verdict |
|---|---|---|---|---|---|
| D2_dW7 | 0.005 | 512 | -0.0089 ± 0.0076 | [-0.022, +0.004] | equivalent |
| D2_dW7 | 0.005 | 2000 | +0.0015 ± 0.0071 | [-0.010, +0.013] | equivalent |
| D2_dW7 | 0.01 | 512 | +0.0009 ± 0.0065 | [-0.010, +0.012] | equivalent |
| D2_dW7 | 0.01 | 2000 | -0.0056 ± 0.0060 | [-0.016, +0.005] | equivalent |
| D2_dW7 | 0.02 | 512 | +0.0043 ± 0.0068 | [-0.007, +0.016] | equivalent |
| D2_dW7 | 0.02 | 2000 | +0.0077 ± 0.0063 | [-0.003, +0.019] | equivalent |
| D3_dW7 | 0.005 | 256 | -0.0107 ± 0.0070 | [-0.022, +0.001] | equivalent |
| D3_dW7 | 0.005 | 512 | -0.0066 ± 0.0069 | [-0.018, +0.005] | equivalent |
| D3_dW7 | 0.005 | 2000 | -0.0117 ± 0.0070 | [-0.023, +0.000] | equivalent |
| D3_dW7 | 0.01 | 256 | -0.0089 ± 0.0069 | [-0.020, +0.003] | equivalent |
| D3_dW7 | 0.01 | 512 | -0.0048 ± 0.0062 | [-0.015, +0.006] | equivalent |
| D3_dW7 | 0.01 | 2000 | +0.0013 ± 0.0056 | [-0.008, +0.011] | equivalent |
| D3_dW7 | 0.02 | 256 | +0.0068 ± 0.0066 | [-0.004, +0.018] | equivalent |
| D3_dW7 | 0.02 | 512 | -0.0057 ± 0.0061 | [-0.016, +0.005] | equivalent |
| D3_dW7 | 0.02 | 2000 | -0.0015 ± 0.0055 | [-0.011, +0.008] | equivalent |
| D3_dW7 | 0.05 | 256 | -0.0442 ± 0.1570 | [-0.367, +0.279] | inconclusive |
| D3_dW7 | 0.05 | 512 | -0.0322 ± 0.1142 | [-0.255, +0.191] | inconclusive |
| D3_dW7 | 0.05 | 2000 | +0.0746 ± 0.0843 | [-0.098, +0.247] | inconclusive |
| D4_dW7 | 0.005 | 512 | +0.0018 ± 0.0067 | [-0.009, +0.013] | equivalent |
| D4_dW7 | 0.005 | 2000 | -0.0022 ± 0.0064 | [-0.013, +0.009] | equivalent |
| D4_dW7 | 0.01 | 512 | -0.0100 ± 0.0070 | [-0.022, +0.002] | equivalent |
| D4_dW7 | 0.01 | 2000 | -0.0092 ± 0.0059 | [-0.019, +0.001] | equivalent |
| D4_dW7 | 0.02 | 512 | -0.0033 ± 0.0053 | [-0.012, +0.006] | equivalent |
| D4_dW7 | 0.02 | 2000 | -0.0006 ± 0.0043 | [-0.008, +0.007] | equivalent |

## 6. Equilibrium reference for the MD validation (N = 1000)

The measured K_app(rho) (not the dilute-limit K) is the reference that the Stage-2 MD composition must reproduce at the same density (equilibrium_reference.json).

| model | rho* | role | K_design | K_app ± SE | 95 % CI | K_app (2nd virial) | f_units ± SE |
|---|---|---|---|---|---|---|---|
| D2_dW6.5 | 0.005 | common production density | 1.0561 | 1.0809 ± 0.0049 | [1.0707, 1.0911] | 1.0761 | 0.0106 ± 0.0000 |
| D2_dW6.5 | 0.01 | finite-density sensitivity | 1.0561 | 1.0985 ± 0.0054 | [1.0879, 1.1091] | 1.0970 | 0.0210 ± 0.0001 |
| D2_dW6.5 | 0.02 | finite-density sensitivity | 1.0561 | 1.1467 ± 0.0034 | [1.1393, 1.1540] | 1.1414 | 0.0420 ± 0.0001 |
| D2_dW6.5 | 0.05 | excluded | 1.0561 | 1.3834 ± 0.0176 | [1.3275, 1.4394] | 1.2988 | 0.1096 ± 0.0011 |
| D2_dW7 | 0.005 | common production density | 1.0561 | 1.0796 ± 0.0053 | [1.0686, 1.0907] | 1.0762 | 0.0106 ± 0.0001 |
| D2_dW7 | 0.01 | finite-density sensitivity | 1.0561 | 1.0980 ± 0.0043 | [1.0890, 1.1070] | 1.0971 | 0.0210 ± 0.0001 |
| D2_dW7 | 0.02 | finite-density sensitivity | 1.0561 | 1.1394 ± 0.0050 | [1.1281, 1.1507] | 1.1417 | 0.0418 ± 0.0002 |
| D2_dW7 | 0.05 | excluded | 1.0561 | 1.3662 ± 0.0192 | [1.3051, 1.4272] | 1.2996 | 0.1085 ± 0.0012 |
| D2_dW8 | 0.005 | common production density | 1.0561 | 1.0762 ± 0.0052 | [1.0653, 1.0872] | 1.0763 | 0.0105 ± 0.0000 |
| D2_dW8 | 0.01 | finite-density sensitivity | 1.0561 | 1.0975 ± 0.0054 | [1.0870, 1.1081] | 1.0973 | 0.0210 ± 0.0001 |
| D2_dW8 | 0.02 | finite-density sensitivity | 1.0561 | 1.1389 ± 0.0032 | [1.1321, 1.1458] | 1.1421 | 0.0418 ± 0.0001 |
| D2_dW8 | 0.05 | excluded | 1.0561 | 1.3665 ± 0.0126 | [1.3413, 1.3916] | 1.3009 | 0.1085 ± 0.0006 |
| D2_dW9 | 0.005 | common production density | 1.0561 | 1.0807 ± 0.0057 | [1.0695, 1.0919] | 1.0763 | 0.0106 ± 0.0000 |
| D2_dW9 | 0.01 | finite-density sensitivity | 1.0561 | 1.1007 ± 0.0054 | [1.0901, 1.1114] | 1.0975 | 0.0211 ± 0.0001 |
| D2_dW9 | 0.02 | finite-density sensitivity | 1.0561 | 1.1466 ± 0.0049 | [1.1369, 1.1563] | 1.1424 | 0.0420 ± 0.0002 |
| D2_dW9 | 0.05 | excluded | 1.0561 | 1.3437 ± 0.0145 | [1.2974, 1.3900] | 1.3018 | 0.1070 ± 0.0009 |
| D3_dW6.5 | 0.005 | common production density | 2.6921 | 2.7427 ± 0.0129 | [2.7160, 2.7693] | 2.7442 | 0.0260 ± 0.0001 |
| D3_dW6.5 | 0.01 | finite-density sensitivity | 2.6921 | 2.7979 ± 0.0091 | [2.7784, 2.8175] | 2.8002 | 0.0504 ± 0.0001 |
| D3_dW6.5 | 0.02 | finite-density sensitivity | 2.6921 | 2.9398 ± 0.0105 | [2.9141, 2.9654] | 2.9233 | 0.0960 ± 0.0003 |
| D3_dW6.5 | 0.05 | excluded | 2.6921 | 4.2418 ± 0.2056 | [3.5876, 4.8959] | 3.3868 | 0.2427 ± 0.0074 |
| D3_dW7 | 0.005 | common production density | 2.6921 | 2.7636 ± 0.0133 | [2.7347, 2.7924] | 2.7443 | 0.0262 ± 0.0001 |
| D3_dW7 | 0.01 | finite-density sensitivity | 2.6921 | 2.8062 ± 0.0120 | [2.7798, 2.8326] | 2.8004 | 0.0505 ± 0.0002 |
| D3_dW7 | 0.02 | finite-density sensitivity | 2.6921 | 2.9384 ± 0.0119 | [2.9148, 2.9621] | 2.9238 | 0.0960 ± 0.0003 |
| D3_dW7 | 0.05 | excluded | 2.6921 | 4.2237 ± 0.2023 | [3.5799, 4.8675] | 3.3882 | 0.2421 ± 0.0072 |
| D3_dW8 | 0.005 | common production density | 2.6921 | 2.7677 ± 0.0130 | [2.7419, 2.7935] | 2.7446 | 0.0262 ± 0.0001 |
| D3_dW8 | 0.01 | finite-density sensitivity | 2.6921 | 2.8142 ± 0.0139 | [2.7757, 2.8528] | 2.8010 | 0.0507 ± 0.0002 |
| D3_dW8 | 0.02 | finite-density sensitivity | 2.6921 | 2.9260 ± 0.0129 | [2.9002, 2.9519] | 2.9250 | 0.0956 ± 0.0003 |
| D3_dW8 | 0.05 | excluded | 2.6921 | 4.2001 ± 0.2562 | [3.3849, 5.0154] | 3.3919 | 0.2411 ± 0.0089 |
| D3_dW9 | 0.005 | common production density | 2.6921 | 2.7546 ± 0.0098 | [2.7343, 2.7749] | 2.7447 | 0.0261 ± 0.0001 |
| D3_dW9 | 0.01 | finite-density sensitivity | 2.6921 | 2.8087 ± 0.0140 | [2.7810, 2.8364] | 2.8012 | 0.0506 ± 0.0002 |
| D3_dW9 | 0.02 | finite-density sensitivity | 2.6921 | 2.9159 ± 0.0132 | [2.8739, 2.9579] | 2.9255 | 0.0954 ± 0.0004 |
| D3_dW9 | 0.05 | excluded | 2.6921 | 4.3074 ± 0.1917 | [3.6973, 4.9175] | 3.3933 | 0.2450 ± 0.0065 |
| D4_dW6.5 | 0.005 | common production density | 6.9162 | 7.0513 ± 0.0224 | [6.9998, 7.1029] | 7.0557 | 0.0620 ± 0.0002 |
| D4_dW6.5 | 0.01 | finite-density sensitivity | 6.9162 | 7.2230 ± 0.0247 | [7.1736, 7.2723] | 7.2133 | 0.1134 ± 0.0003 |
| D4_dW6.5 | 0.02 | finite-density sensitivity | 6.9162 | 7.6855 ± 0.0324 | [7.6207, 7.7503] | 7.5744 | 0.1977 ± 0.0005 |
| D4_dW6.5 | 0.05 | excluded | 6.9162 | 19.5927 ± 1.7812 | [16.0286, 23.1568] | 8.9862 | 0.5005 ± 0.0110 |
| D4_dW7 | 0.005 | common production density | 6.9162 | 7.0312 ± 0.0342 | [6.9633, 7.0991] | 7.0561 | 0.0618 ± 0.0002 |
| D4_dW7 | 0.01 | finite-density sensitivity | 6.9162 | 7.2764 ± 0.0328 | [7.2110, 7.3419] | 7.2140 | 0.1141 ± 0.0004 |
| D4_dW7 | 0.02 | finite-density sensitivity | 6.9162 | 7.6331 ± 0.0242 | [7.5848, 7.6815] | 7.5757 | 0.1968 ± 0.0004 |
| D4_dW7 | 0.05 | excluded | 6.9162 | 19.4245 ± 1.6824 | [16.0580, 22.7911] | 8.9889 | 0.4989 ± 0.0113 |
| D4_dW8 | 0.005 | common production density | 6.9162 | 7.0644 ± 0.0192 | [7.0233, 7.1056] | 7.0567 | 0.0621 ± 0.0001 |
| D4_dW8 | 0.01 | finite-density sensitivity | 6.9162 | 7.2358 ± 0.0350 | [7.1658, 7.3058] | 7.2152 | 0.1136 ± 0.0002 |
| D4_dW8 | 0.02 | finite-density sensitivity | 6.9162 | 7.6245 ± 0.0272 | [7.5701, 7.6789] | 7.5783 | 0.1967 ± 0.0003 |
| D4_dW8 | 0.05 | excluded | 6.9162 | 21.4466 ± 3.0176 | [11.8445, 31.0487] | 8.9970 | 0.5109 ± 0.0248 |
| D4_dW9 | 0.005 | common production density | 6.9162 | 7.0791 ± 0.0297 | [7.0089, 7.1493] | 7.0569 | 0.0622 ± 0.0002 |
| D4_dW9 | 0.01 | finite-density sensitivity | 6.9162 | 7.1995 ± 0.0243 | [7.1421, 7.2569] | 7.2157 | 0.1131 ± 0.0003 |
| D4_dW9 | 0.02 | finite-density sensitivity | 6.9162 | 7.6380 ± 0.0288 | [7.5463, 7.7297] | 7.5795 | 0.1969 ± 0.0005 |
| D4_dW9 | 0.05 | excluded | 6.9162 | 18.8806 ± 2.0107 | [12.4825, 25.2788] | 9.0009 | 0.4922 ± 0.0180 |

## 7. Dilute-limit theory and finite-density equilibrium

* K_app/K = rho_D / (rho_M^2 K) rises linearly at low density with the second-virial slope 4 B_MM - 2 B_MD (+3.7 to +3.8 for all models; the bound pair is excluded from B_MM). Over rho* = 0.005-0.02 the theory's chord slope is 4.1-5.1 (it curves upwards: the dimer-dimer term).
* The physical attractions lower Z below the ideal associating gas and raise S(0) above 1 + f_units; the measured Z and S(k_min) follow the second-virial predictions (tables of section 2).
* Measured minus second-virial K_app/K (in standard errors) at each density:
  * rho* = 0.005: mean +0.56, range -0.73 to +1.77 (12 models)
  * rho* = 0.01: mean +0.42, range -0.67 to +1.90 (12 models)
  * rho* = 0.02: mean +1.05, range -0.99 to +3.43 (12 models)
  * rho* = 0.05: mean +4.48, range +2.88 to +6.20 (12 models)
* Consequence: dilute-limit expressions (with K_design) describe rho* = 0.005 to ~2 %, rho* = 0.01 to ~4-5 %, rho* = 0.02 to ~9-11 %; Stage 2 compares the MD composition with the measured K_app(rho), and the transport analysis carries the density of each state.

## 8. Production density and system size

Density policy **common**: rho* = 0.005 is the production density of all 12 models (D2, D3, D4 at every barrier), so that transport properties are compared across barrier heights and well depths without density as a confounding variable. Stage 2 requires every family to be accepted at this density; rho* = 0.01 and 0.02 are optional finite-density sensitivity studies, listed below when their state points pass every check but the dilute gas.

| family | density | N | size validated | note | sensitivity densities |
|---|---|---|---|---|---|
| D2 | 0.005 | 1000 | yes | N > 1000 equivalent within 3% | 0.01, 0.02 |
| D3 | - | - | no | rho* = 0.005 not accepted as dilute for this family | - |
| D4 | 0.005 | 1000 | yes | N > 1000 equivalent within 3% | 0.01, 0.02 |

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
| 2026-12-21 | Replica consistency: chi-squared test of the replicas against their block errors (p >= {replica_p}) | Cochran's Q with its null distribution simulated for block errors that are themselves 15-dof estimates (same threshold p >= 0.01) | Correction of a statistical error found in the first evaluation of the extended campaign (so decided after seeing the data): with estimated errors Q is not chi-squared (null mean ~15/13 per dof, heavier tail); the chi-squared p-values rejected 4 of 57 consistent-looking states at 1 %. |
| 2026-12-21 | Block errors used as estimated | Block errors scaled by the global calibration against the replica scatter (variance ratio, if above 1) | Stricter: over all states the replicas scatter ~19 % more (in variance) than the block errors predict. |
| 2026-12-21 | Runs with n_eff >= 200 but no blocking plateau, halves differing or error estimates disagreeing: rejected | Unchanged criteria; such runs are extended (production doubled) by extend-mc | More sampling, not a relaxed test. |
| 2026-12-21 | Production density: the densest accepted dilute state per family (0.01, else 0.005) | Common production density rho* = 0.005 for all 12 models (--density-policy common, the default); 0.01 and 0.02 only as optional finite-density sensitivity studies | Decision of the investigator: transport is compared across barriers and well depths at one density, so density is not a confounding variable (D4 cannot be dilute within 5 % at 0.01: Z/Z_ideal - 1 = -4.9 % by the second-virial theory). |
| 2026-12-21 | Replicas planned for a pooled error of 0.005 per state | Unchanged, and a state in a barrier pair not yet shown equivalent gets the error that gives the pair ~80 % power to be shown equivalent within the unchanged margin if its true difference equals the observed one (stage1.py matching_targets) | Planning of the sampling only (D4 at rho* = 0.005: dW7-dW8 inconclusive with 4 replicas); the margin, the test and the inflation of the block errors are unchanged. |
| 2026-12-20 | Time step: largest common dt passing numerics.CRITERIA | Unchanged criteria; dt* = 5e-5 kept | dt* = 1e-4 fails deterministic few-body energy criteria in every family (see below). |

Superseded criterion on the same data: approved 7, rejected 41 (model, density) combinations.
