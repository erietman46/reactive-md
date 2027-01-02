# Green-Kubo cutoff check (Stage 3, read-only)

Generated 2027-01-02T11:47:31, commit `5283091eae7b2b299a21e52421040bf8d8f53f46`. One procedure for every finished state; the frozen estimator (state-specific plateau cutoff t_cut) is unchanged. Changes are replica-paired (I(t) - I(t_cut) per replica), standard errors from the replica scatter.

## eta: change of the running integral beyond the cutoff

| state | reps | t_cut | I(t_cut) | 2 t_cut | 5 t_cut | 10 t_cut | 20 t_cut | frozen test |
|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 N1000 | 8 | 108 | 0.1151 +- 0.0018 | -0.1 % (z -0.1) | +3.8 % (z +1.4) | +7.3 % (z +2.6) | +6.3 % (z +1.2) | +7.3 % z +2.6 FLAG |
| D2_dW7 N1000 | 8 | 148 | 0.121 +- 0.0014 | +1.7 % (z +1.2) | -3.6 % (z -2.0) | -2.7 % (z -0.5) | +1.8 % (z +0.3) | -2.7 % z -0.5 |
| D2_dW8 N1000 | 8 | 143 | 0.122 +- 0.0022 | +0.4 % (z +0.4) | +0.9 % (z +0.3) | +4.6 % (z +1.0) | +4.1 % (z +0.6) | +4.6 % z +1.0 |
| D3_dW6.5 N1000 | 8 | 118 | 0.1201 +- 0.0019 | +0.9 % (z +0.6) | +2.3 % (z +1.1) | +8.3 % (z +1.8) | +13.4 % (z +1.8) | +8.3 % z +1.8 |
| D3_dW7 N1000 | 8 | 123 | 0.1173 +- 0.00089 | +0.3 % (z +0.2) | +1.2 % (z +0.5) | -4.1 % (z -0.7) | +2.0 % (z +0.3) | -4.1 % z -0.7 |
| D3_dW8 N1000 | 8 | 108 | 0.1175 +- 0.00094 | +0.7 % (z +0.4) | +0.4 % (z +0.2) | +0.5 % (z +0.1) | +4.1 % (z +0.7) | +0.5 % z +0.1 |
| D4_dW6.5 N1000 | 8 | 128 | 0.119 +- 0.00077 | +0.6 % (z +0.6) | +4.4 % (z +1.9) | +5.5 % (z +1.2) | +8.3 % (z +1.8) | +5.5 % z +1.2 |
| D4_dW7 N1000 | 6 | 108 | 0.1141 +- 0.0015 | +1.8 % (z +1.3) | +1.1 % (z +0.6) | +0.3 % (z +0.1) | +1.6 % (z +0.4) | +0.3 % z +0.1 |
| D4_dW8 N1000 | 8 | 138 | 0.1183 +- 0.0011 | -0.4 % (z -0.3) | +0.1 % (z +0.0) | +0.1 % (z +0.0) | +1.0 % (z +0.2) | +0.1 % z +0.0 |

Pooled over 9 states at 5 t_cut: mean relative change +1.17 +- 0.78 % (inverse-variance +0.86 +- 0.74 %); |z| > 2.576 in 0 (about 0.09 expected by chance).

Pooled over 9 states at 10 t_cut: mean relative change +2.20 +- 1.54 % (inverse-variance +3.27 +- 1.42 %); |z| > 2.576 in 1 (about 0.09 expected by chance).

### eta: per-replica changes at 10 t_cut and leave-one-out z

* D2_dW6.5 N1000: per replica (% of I(t_cut)) [-0.1, +11.9, +16.8, +6.3, +15.2, -3.8, -0.2, +12.3]; z without each replica [+2.8, +2.1, +2.1, +2.3, +2.1, +3.4, +2.8, +2.1]
* D2_dW7 N1000: per replica (% of I(t_cut)) [+2.2, +11.5, -9.8, +15.0, -26.5, +5.1, -4.3, -14.5]; z without each replica [-0.6, -0.9, -0.3, -1.1, +0.2, -0.7, -0.4, -0.2]
* D2_dW8 N1000: per replica (% of I(t_cut)) [+1.5, +2.1, -17.7, +1.7, +8.9, +8.1, +4.2, +28.0]; z without each replica [+1.0, +1.0, +2.2, +1.0, +0.8, +0.8, +0.9, +0.4]
* D3_dW6.5 N1000: per replica (% of I(t_cut)) [+24.9, -3.6, +8.8, -0.2, +16.1, +5.0, +25.4, -9.7]; z without each replica [+1.3, +2.0, +1.6, +1.9, +1.4, +1.7, +1.3, +2.5]
* D3_dW7 N1000: per replica (% of I(t_cut)) [+6.6, -3.6, -16.9, +8.2, +3.3, +19.6, -23.6, -26.3]; z without each replica [-0.9, -0.6, -0.4, -0.9, -0.8, -1.4, -0.2, -0.2]
* D3_dW8 N1000: per replica (% of I(t_cut)) [+1.4, +16.2, +12.1, +1.1, -20.0, -23.4, +16.2, +0.4]; z without each replica [+0.1, -0.3, -0.2, +0.1, +0.7, +0.8, -0.3, +0.1]
* D4_dW6.5 N1000: per replica (% of I(t_cut)) [+1.6, +1.2, +15.7, -4.2, +21.1, +6.9, +19.9, -18.3]; z without each replica [+1.1, +1.1, +0.8, +1.3, +0.7, +1.0, +0.7, +2.3]
* D4_dW7 N1000: per replica (% of I(t_cut)) [+4.8, -15.3, +8.1, -5.4, +0.3, +9.5]; z without each replica [-0.1, +1.3, -0.3, +0.3, +0.1, -0.4]
* D4_dW8 N1000: per replica (% of I(t_cut)) [-10.4, +13.5, +5.0, -5.8, -15.6, -5.4, +21.1, -2.0]; z without each replica [+0.3, -0.4, -0.1, +0.2, +0.5, +0.2, -0.8, +0.1]

### eta: difference from barrier 6.5 at common cutoffs (N = 1000)

| family | barrier | t=50 | t=75 | t=100 | t=150 | t=200 | t=300 | t=500 | t=750 | t=1000 | t=1500 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D2 | 7 | +1.0+-1.1 | +2.2+-1.5 | +3.4+-1.9 | +5.0+-2.3 | +6.2+-2.4 | +6.9+-3.5 | +2.5+-3.8 | -5.5+-3.6 | -8.4+-3.8 | -1.2+-6.2 |
| D2 | 8 | +2.3+-1.4 | +3.2+-1.8 | +4.1+-2.2 | +5.9+-2.8 | +6.6+-3.0 | +6.5+-3.7 | +6.0+-4.4 | -0.1+-4.8 | -0.0+-5.5 | +7.1+-6.5 |
| D3 | 7 | -2.4+-1.1 | -2.7+-1.3 | -2.7+-1.6 | -2.4+-2.1 | -2.7+-2.7 | -2.8+-3.3 | -2.4+-3.1 | -6.9+-3.8 | -11.1+-4.9 | -15.6+-6.5 |
| D3 | 8 | -1.2+-1.2 | -1.6+-1.3 | -1.7+-1.6 | -1.8+-2.3 | -1.9+-2.9 | -3.0+-4.0 | -2.5+-3.8 | -6.2+-4.9 | -7.5+-5.9 | -11.3+-5.9 |
| D4 | 7 | -2.2+-1.1 | -2.7+-1.1 | -3.3+-1.2 | -3.5+-1.8 | -2.8+-2.2 | -3.0+-3.0 | -5.8+-3.1 | -6.7+-3.6 | -6.8+-5.0 | -10.5+-5.3 |
| D4 | 8 | -0.6+-0.8 | -1.0+-0.8 | -1.1+-0.9 | -0.7+-1.3 | -0.9+-1.7 | -2.0+-2.5 | -3.7+-3.2 | -4.8+-3.8 | -3.8+-5.1 | -7.4+-6.0 |

### eta: grouped (barrier 6.5 against 7 and 8)

| m x t_cut | all states | positive | barrier 6.5 | barriers 7, 8 | z of the difference |
|---|---|---|---|---|---|
| 5 | +0.86 +- 0.74 % | 8/9 | +3.35 +- 1.30 % | -0.32 +- 0.89 % | +2.33 |
| 10 | +3.27 +- 1.42 % | 7/9 | +7.15 +- 2.13 % | +0.17 +- 1.90 % | +2.44 |
| 20 | +4.63 +- 1.89 % | 9/9 | +8.46 +- 3.06 % | +2.29 +- 2.40 % | +1.58 |

I(6.5) / mean(I(7), I(8)) - 1 at common cutoffs:

| t | D2 | D3 | D4 | pooled |
|---|---|---|---|---|
| 50 | -1.6 +- 1.1 | +1.9 +- 1.1 | +1.4 +- 0.8 | +0.73 +- 0.55 (z +1.3) |
| 75 | -2.6 +- 1.4 | +2.2 +- 1.3 | +1.9 +- 0.8 | +1.11 +- 0.60 (z +1.9) |
| 100 | -3.6 +- 1.7 | +2.2 +- 1.6 | +2.3 +- 0.9 | +1.28 +- 0.69 (z +1.9) |
| 150 | -5.2 +- 2.0 | +2.2 +- 2.2 | +2.2 +- 1.3 | +0.41 +- 0.99 (z +0.4) |
| 200 | -6.0 +- 2.1 | +2.3 +- 2.6 | +1.9 +- 1.7 | -0.42 +- 1.17 (z -0.4) |
| 300 | -6.3 +- 2.9 | +3.0 +- 3.5 | +2.6 +- 2.3 | -0.06 +- 1.60 (z -0.0) |
| 500 | -4.1 +- 3.2 | +2.5 +- 3.1 | +5.0 +- 3.0 | +1.41 +- 1.80 (z +0.8) |
| 750 | +2.9 +- 3.8 | +7.0 +- 4.2 | +6.1 +- 3.7 | +5.27 +- 2.24 (z +2.4) |
| 1000 | +4.4 +- 4.2 | +10.3 +- 5.4 | +5.6 +- 5.0 | +6.31 +- 2.76 (z +2.3) |
| 1500 | -2.9 +- 4.8 | +15.6 +- 6.8 | +9.8 +- 5.9 | +5.16 +- 3.26 (z +1.6) |
| 2000 | -0.0 +- 7.2 | +15.0 +- 7.4 | +10.5 +- 5.3 | +8.86 +- 3.70 (z +2.4) |
| 3000 | -2.3 +- 10.1 | +11.1 +- 8.5 | +8.2 +- 6.8 | +6.82 +- 4.72 (z +1.4) |
| 5000 | -5.6 +- 14.1 | +3.0 +- 7.7 | +18.7 +- 10.9 | +5.95 +- 5.75 (z +1.0) |

Relative standard error of I at the state's cutoff and at common cutoffs 300 and 1000: D2_dW6.5 N1000 1.6 / 2.8 / 2.9 %; D2_dW7 N1000 1.2 / 1.7 / 3.0 %; D2_dW8 N1000 1.8 / 2.2 / 4.7 %; D3_dW6.5 N1000 1.6 / 2.9 / 3.4 %; D3_dW7 N1000 0.8 / 1.7 / 4.4 %; D3_dW8 N1000 0.8 / 2.8 / 5.4 %; D4_dW6.5 N1000 0.6 / 1.4 / 4.0 %; D4_dW7 N1000 1.3 / 2.8 / 3.5 %; D4_dW8 N1000 1.0 / 2.1 / 3.4 %.

## eta: Einstein-Helfand analysis (--helfand)

From the stored running integrals of the traceless molecular stress (patchy/helfand.py). Same trajectories as Green-Kubo, so agreement checks the numerics (multiple-tau correlator, integration, restarts, mean handling); it is **not** independent statistical confirmation. Differences are replica-paired. 'Slope a-b' = least-squares slope of the Helfand mean square over [a, b] (intercept free); 'mean removed' = each replica's sample mean stress removed, bridge-corrected. The frozen Green-Kubo estimator remains the primary phase-1 estimator.

### D2_dW6.5 N1000 (8 replicas, t_cut 108, t_run 42000)

| estimator | eta | minus frozen | relative | z |
|---|---|---|---|---|
| GK frozen (t_cut) | 0.1151 +- 0.0018 | 0.0000 +- 0.0000 | +0.0 % | - |
| GK cutoff 300 | 0.1150 +- 0.0032 | -0.0001 +- 0.0024 | -0.1 % | -0.0 |
| GK cutoff 1000 | 0.1242 +- 0.0035 | 0.0091 +- 0.0034 | +7.9 % | +2.7 |
| Helfand slope 107.52-322.56 | 0.1151 +- 0.0024 | 0.0000 +- 0.0012 | +0.0 % | +0.0 |
| Helfand slope 107.52-322.56, mean removed | 0.1148 +- 0.0023 | -0.0004 +- 0.0012 | -0.3 % | -0.3 |
| Helfand slope 322.56-1075.2 | 0.1218 +- 0.0032 | 0.0067 +- 0.0031 | +5.8 % | +2.1 |
| Helfand slope 322.56-1075.2, mean removed | 0.1206 +- 0.0029 | 0.0055 +- 0.0029 | +4.7 % | +1.9 |
| Helfand slope 100-300 | 0.1151 +- 0.0023 | -0.0000 +- 0.0010 | -0.0 % | -0.0 |
| Helfand slope 100-300, mean removed | 0.1148 +- 0.0022 | -0.0004 +- 0.0010 | -0.3 % | -0.4 |
| Helfand slope 300-1000 | 0.1211 +- 0.0032 | 0.0060 +- 0.0031 | +5.2 % | +1.9 |
| Helfand slope 300-1000, mean removed | 0.1200 +- 0.0029 | 0.0049 +- 0.0029 | +4.3 % | +1.7 |
| Helfand slope 1000-3000 | 0.1210 +- 0.0074 | 0.0059 +- 0.0068 | +5.1 % | +0.9 |
| Helfand slope 1000-3000, mean removed | 0.1173 +- 0.0058 | 0.0022 +- 0.0051 | +1.9 % | +0.4 |
| Helfand coefficient MSD/2t at 1000 | 0.1165 +- 0.0026 | 0.0014 +- 0.0023 | +1.2 % | +0.6 |
| Helfand coefficient MSD/2t at 3000 | 0.1197 +- 0.0057 | 0.0046 +- 0.0052 | +4.0 % | +0.9 |

Green-Kubo running integral against the Helfand local slope at the same lag (the same quantity, multiple-tau correlator against exact integrals):

| t | GK I(t) | Helfand local slope | difference |
|---|---|---|---|
| 108 | 0.1151 +- 0.0018 | 0.1148 +- 0.0018 | -0.25 +- 0.04 % |
| 323 | 0.1148 +- 0.0033 | 0.1152 +- 0.0033 | +0.34 +- 0.12 % |
| 300 | 0.1150 +- 0.0032 | 0.1152 +- 0.0031 | +0.14 +- 0.12 % |
| 1000 | 0.1242 +- 0.0035 | 0.1233 +- 0.0033 | -0.81 +- 1.04 % |
| 3000 | 0.1224 +- 0.0112 | 0.1224 +- 0.0132 | -0.02 +- 2.39 % |

Helfand curves (replica mean +- SE; full curves in gkcheck.json):

| tau | pref <dG^2> | MSD/2tau | MSD/2tau, mean removed | local slope |
|---|---|---|---|---|
| 1 | 0.004953 | 0.0025 +- 0.0000 | 0.0025 +- 0.0000 | 0.0049 +- 0.0000 |
| 2.9 | 0.04 | 0.0069 +- 0.0001 | 0.0069 +- 0.0001 | 0.0139 +- 0.0001 |
| 9.5 | 0.3912 | 0.0206 +- 0.0002 | 0.0206 +- 0.0002 | 0.0392 +- 0.0003 |
| 31.2 | 3.243 | 0.0520 +- 0.0004 | 0.0519 +- 0.0004 | 0.0865 +- 0.0007 |
| 102 | 18.39 | 0.0901 +- 0.0009 | 0.0900 +- 0.0009 | 0.1147 +- 0.0017 |
| 281 | 59.65 | 0.1061 +- 0.0017 | 0.1058 +- 0.0017 | 0.1152 +- 0.0031 |
| 3e+03 | 717 | 0.1197 +- 0.0057 | 0.1169 +- 0.0045 | 0.1224 +- 0.0132 |

Checks:

* Stress offsets: sample means of the off-diagonal stresses against their expected spread 2 int C / t_run: chi^2 = 35.0 on 24 dof (p = 0.07); diagonal (traceless) ratio observed/expected 1.02; first against second half: chi^2 = 30.2 on 24 dof (p = 0.18). The sample-mean term pref sum w m^2 t at t = 1000 is 0.0072 +- 0.0021 (the size of the expected finite-run offset, removed in the 'mean removed' rows).
* Energy drift: max |dE| over the run 2.82e-05 per particle (max rate 6.7e-10; energy fluctuation 6.5e-06 per particle).
* Stored series: spacing 0.1, 420000-420000 rows, 0 non-uniform steps. Increments of G against the trapezoid of the stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the Rust test): largest 56.7 robust SD; above 10 / 20 / 30 SD: 46707 / 1631 / 84 (of 20160000 increments).
* Effect on eta of replacing every increment beyond 30 SD by the trapezoid: slope 107.52-322.56 -0.005 %; slope 322.56-1075.2 +0.001 %; slope 100-300 -0.005 %; slope 300-1000 +0.000 %; slope 1000-3000 +0.021 %.
* Sampling, slope 107.52-322.56: SE from replicas 0.0021, from 4 blocks per replica 0.0027; second minus first half +6.4 % (z +1.4).
* Sampling, slope 300-1000: SE from replicas 0.0032, from 4 blocks per replica 0.0052; second minus first half +5.3 % (z +0.5).

### D2_dW7 N1000 (8 replicas, t_cut 148, t_run 52000)

| estimator | eta | minus frozen | relative | z |
|---|---|---|---|---|
| GK frozen (t_cut) | 0.1210 +- 0.0014 | 0.0000 +- 0.0000 | +0.0 % | - |
| GK cutoff 300 | 0.1230 +- 0.0021 | 0.0020 +- 0.0017 | +1.7 % | +1.2 |
| GK cutoff 1000 | 0.1138 +- 0.0034 | -0.0071 +- 0.0030 | -5.9 % | -2.4 |
| Helfand slope 148.48-445.44 | 0.1225 +- 0.0020 | 0.0015 +- 0.0015 | +1.2 % | +1.0 |
| Helfand slope 148.48-445.44, mean removed | 0.1223 +- 0.0020 | 0.0013 +- 0.0017 | +1.1 % | +0.8 |
| Helfand slope 445.44-1484.8 | 0.1148 +- 0.0038 | -0.0062 +- 0.0032 | -5.1 % | -1.9 |
| Helfand slope 445.44-1484.8, mean removed | 0.1137 +- 0.0036 | -0.0072 +- 0.0032 | -6.0 % | -2.3 |
| Helfand slope 100-300 | 0.1218 +- 0.0013 | 0.0008 +- 0.0005 | +0.7 % | +1.7 |
| Helfand slope 100-300, mean removed | 0.1217 +- 0.0013 | 0.0007 +- 0.0006 | +0.6 % | +1.1 |
| Helfand slope 300-1000 | 0.1180 +- 0.0029 | -0.0029 +- 0.0022 | -2.4 % | -1.3 |
| Helfand slope 300-1000, mean removed | 0.1174 +- 0.0029 | -0.0036 +- 0.0023 | -3.0 % | -1.5 |
| Helfand slope 1000-3000 | 0.1186 +- 0.0086 | -0.0024 +- 0.0079 | -1.9 % | -0.3 |
| Helfand slope 1000-3000, mean removed | 0.1170 +- 0.0083 | -0.0039 +- 0.0076 | -3.2 % | -0.5 |
| Helfand coefficient MSD/2t at 1000 | 0.1159 +- 0.0022 | -0.0050 +- 0.0016 | -4.2 % | -3.2 |
| Helfand coefficient MSD/2t at 3000 | 0.1179 +- 0.0058 | -0.0030 +- 0.0050 | -2.5 % | -0.6 |

Green-Kubo running integral against the Helfand local slope at the same lag (the same quantity, multiple-tau correlator against exact integrals):

| t | GK I(t) | Helfand local slope | difference |
|---|---|---|---|
| 148 | 0.1210 +- 0.0014 | 0.1208 +- 0.0014 | -0.10 +- 0.12 % |
| 445 | 0.1218 +- 0.0031 | 0.1215 +- 0.0030 | -0.26 +- 0.29 % |
| 300 | 0.1230 +- 0.0021 | 0.1227 +- 0.0021 | -0.23 +- 0.21 % |
| 1000 | 0.1138 +- 0.0034 | 0.1131 +- 0.0040 | -0.58 +- 1.31 % |
| 3000 | 0.1231 +- 0.0082 | 0.1260 +- 0.0091 | +2.40 +- 1.71 % |

Helfand curves (replica mean +- SE; full curves in gkcheck.json):

| tau | pref <dG^2> | MSD/2tau | MSD/2tau, mean removed | local slope |
|---|---|---|---|---|
| 3.1 | 0.04547 | 0.0073 +- 0.0000 | 0.0073 +- 0.0000 | 0.0145 +- 0.0001 |
| 10.3 | 0.4546 | 0.0221 +- 0.0001 | 0.0220 +- 0.0001 | 0.0419 +- 0.0002 |
| 28.9 | 2.86 | 0.0495 +- 0.0003 | 0.0494 +- 0.0003 | 0.0838 +- 0.0005 |
| 96.2 | 17.3 | 0.0899 +- 0.0006 | 0.0898 +- 0.0006 | 0.1182 +- 0.0012 |
| 320 | 71.86 | 0.1122 +- 0.0011 | 0.1120 +- 0.0011 | 0.1227 +- 0.0024 |
| 1.07e+03 | 246.6 | 0.1157 +- 0.0023 | 0.1151 +- 0.0022 | 0.1134 +- 0.0042 |
| 2.99e+03 | 704.3 | 0.1179 +- 0.0057 | 0.1167 +- 0.0053 | 0.1259 +- 0.0090 |

Checks:

* Stress offsets: sample means of the off-diagonal stresses against their expected spread 2 int C / t_run: chi^2 = 24.3 on 24 dof (p = 0.44); diagonal (traceless) ratio observed/expected 1.31; first against second half: chi^2 = 23.3 on 24 dof (p = 0.50). The sample-mean term pref sum w m^2 t at t = 1000 is 0.0053 +- 0.0008 (the size of the expected finite-run offset, removed in the 'mean removed' rows).
* Energy drift: max |dE| over the run 4.76e-05 per particle (max rate 9.1e-10; energy fluctuation 8.3e-06 per particle).
* Stored series: spacing 0.1, 520000-520000 rows, 0 non-uniform steps. Increments of G against the trapezoid of the stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the Rust test): largest 40.2 robust SD; above 10 / 20 / 30 SD: 51506 / 1555 / 63 (of 24960000 increments).
* Effect on eta of replacing every increment beyond 30 SD by the trapezoid: slope 148.48-445.44 -0.000 %; slope 445.44-1484.8 +0.002 %; slope 100-300 +0.001 %; slope 300-1000 +0.001 %; slope 1000-3000 +0.006 %.
* Sampling, slope 148.48-445.44: SE from replicas 0.0019, from 4 blocks per replica 0.0027; second minus first half -4.2 % (z -1.1).
* Sampling, slope 300-1000: SE from replicas 0.0027, from 4 blocks per replica 0.0042; second minus first half -2.6 % (z -0.6).

### D2_dW8 N1000 (8 replicas, t_cut 143, t_run 75000)

| estimator | eta | minus frozen | relative | z |
|---|---|---|---|---|
| GK frozen (t_cut) | 0.1220 +- 0.0022 | 0.0000 +- 0.0000 | +0.0 % | - |
| GK cutoff 300 | 0.1226 +- 0.0027 | 0.0006 +- 0.0015 | +0.5 % | +0.4 |
| GK cutoff 1000 | 0.1242 +- 0.0059 | 0.0022 +- 0.0049 | +1.8 % | +0.5 |
| Helfand slope 143.36-430.08 | 0.1223 +- 0.0026 | 0.0004 +- 0.0013 | +0.3 % | +0.3 |
| Helfand slope 143.36-430.08, mean removed | 0.1222 +- 0.0025 | 0.0002 +- 0.0013 | +0.2 % | +0.2 |
| Helfand slope 430.08-1433.6 | 0.1236 +- 0.0055 | 0.0017 +- 0.0046 | +1.4 % | +0.4 |
| Helfand slope 430.08-1433.6, mean removed | 0.1232 +- 0.0054 | 0.0012 +- 0.0046 | +1.0 % | +0.3 |
| Helfand slope 100-300 | 0.1220 +- 0.0024 | 0.0001 +- 0.0006 | +0.1 % | +0.1 |
| Helfand slope 100-300, mean removed | 0.1219 +- 0.0024 | -0.0001 +- 0.0006 | -0.0 % | -0.1 |
| Helfand slope 300-1000 | 0.1234 +- 0.0044 | 0.0014 +- 0.0036 | +1.2 % | +0.4 |
| Helfand slope 300-1000, mean removed | 0.1231 +- 0.0043 | 0.0012 +- 0.0036 | +0.9 % | +0.3 |
| Helfand slope 1000-3000 | 0.1245 +- 0.0069 | 0.0025 +- 0.0060 | +2.0 % | +0.4 |
| Helfand slope 1000-3000, mean removed | 0.1236 +- 0.0068 | 0.0016 +- 0.0060 | +1.3 % | +0.3 |
| Helfand coefficient MSD/2t at 1000 | 0.1199 +- 0.0035 | -0.0020 +- 0.0025 | -1.7 % | -0.8 |
| Helfand coefficient MSD/2t at 3000 | 0.1231 +- 0.0057 | 0.0011 +- 0.0048 | +0.9 % | +0.2 |

Green-Kubo running integral against the Helfand local slope at the same lag (the same quantity, multiple-tau correlator against exact integrals):

| t | GK I(t) | Helfand local slope | difference |
|---|---|---|---|
| 143 | 0.1220 +- 0.0022 | 0.1216 +- 0.0022 | -0.28 +- 0.06 % |
| 430 | 0.1254 +- 0.0034 | 0.1244 +- 0.0035 | -0.80 +- 0.33 % |
| 300 | 0.1226 +- 0.0027 | 0.1222 +- 0.0027 | -0.26 +- 0.15 % |
| 1000 | 0.1242 +- 0.0059 | 0.1237 +- 0.0060 | -0.44 +- 0.52 % |
| 3000 | 0.1275 +- 0.0094 | 0.1259 +- 0.0094 | -1.31 +- 1.37 % |

Helfand curves (replica mean +- SE; full curves in gkcheck.json):

| tau | pref <dG^2> | MSD/2tau | MSD/2tau, mean removed | local slope |
|---|---|---|---|---|
| 3.1 | 0.04621 | 0.0075 +- 0.0001 | 0.0074 +- 0.0001 | 0.0148 +- 0.0001 |
| 10.3 | 0.462 | 0.0224 +- 0.0002 | 0.0224 +- 0.0002 | 0.0426 +- 0.0004 |
| 28.9 | 2.906 | 0.0503 +- 0.0004 | 0.0502 +- 0.0004 | 0.0850 +- 0.0008 |
| 96.2 | 17.51 | 0.0910 +- 0.0010 | 0.0910 +- 0.0010 | 0.1191 +- 0.0018 |
| 320 | 72.11 | 0.1126 +- 0.0019 | 0.1124 +- 0.0019 | 0.1223 +- 0.0027 |
| 1.07e+03 | 256.1 | 0.1201 +- 0.0036 | 0.1199 +- 0.0035 | 0.1241 +- 0.0061 |
| 2.99e+03 | 735.2 | 0.1231 +- 0.0057 | 0.1223 +- 0.0056 | 0.1258 +- 0.0093 |

Checks:

* Stress offsets: sample means of the off-diagonal stresses against their expected spread 2 int C / t_run: chi^2 = 32.3 on 24 dof (p = 0.12); diagonal (traceless) ratio observed/expected 1.07; first against second half: chi^2 = 28.4 on 24 dof (p = 0.24). The sample-mean term pref sum w m^2 t at t = 1000 is 0.0031 +- 0.0007 (the size of the expected finite-run offset, removed in the 'mean removed' rows).
* Energy drift: max |dE| over the run 5.90e-05 per particle (max rate 4.2e-10; energy fluctuation 1.2e-05 per particle).
* Stored series: spacing 0.1, 750000-1420000 rows, 0 non-uniform steps. Increments of G against the trapezoid of the stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the Rust test): largest 50.8 robust SD; above 10 / 20 / 30 SD: 122842 / 4553 / 261 (of 52080000 increments).
* Effect on eta of replacing every increment beyond 30 SD by the trapezoid: slope 143.36-430.08 +0.007 %; slope 430.08-1433.6 +0.007 %; slope 100-300 +0.005 %; slope 300-1000 +0.009 %; slope 1000-3000 +0.003 %.
* Sampling, slope 143.36-430.08: SE from replicas 0.0026, from 4 blocks per replica 0.0018; second minus first half +2.4 % (z +0.9).
* Sampling, slope 300-1000: SE from replicas 0.0044, from 4 blocks per replica 0.0033; second minus first half -2.4 % (z -0.4).

### D3_dW6.5 N1000 (8 replicas, t_cut 118, t_run 42000)

| estimator | eta | minus frozen | relative | z |
|---|---|---|---|---|
| GK frozen (t_cut) | 0.1201 +- 0.0019 | 0.0000 +- 0.0000 | +0.0 % | - |
| GK cutoff 300 | 0.1212 +- 0.0036 | 0.0011 +- 0.0025 | +0.9 % | +0.4 |
| GK cutoff 1000 | 0.1285 +- 0.0044 | 0.0084 +- 0.0043 | +7.0 % | +2.0 |
| Helfand slope 117.76-353.28 | 0.1206 +- 0.0030 | 0.0005 +- 0.0017 | +0.4 % | +0.3 |
| Helfand slope 117.76-353.28, mean removed | 0.1208 +- 0.0030 | 0.0007 +- 0.0016 | +0.6 % | +0.4 |
| Helfand slope 353.28-1177.6 | 0.1246 +- 0.0038 | 0.0045 +- 0.0036 | +3.7 % | +1.2 |
| Helfand slope 353.28-1177.6, mean removed | 0.1251 +- 0.0037 | 0.0050 +- 0.0035 | +4.2 % | +1.4 |
| Helfand slope 100-300 | 0.1204 +- 0.0027 | 0.0003 +- 0.0013 | +0.3 % | +0.3 |
| Helfand slope 100-300, mean removed | 0.1206 +- 0.0027 | 0.0005 +- 0.0012 | +0.4 % | +0.4 |
| Helfand slope 300-1000 | 0.1233 +- 0.0034 | 0.0032 +- 0.0031 | +2.7 % | +1.0 |
| Helfand slope 300-1000, mean removed | 0.1237 +- 0.0033 | 0.0036 +- 0.0030 | +3.0 % | +1.2 |
| Helfand slope 1000-3000 | 0.1335 +- 0.0059 | 0.0134 +- 0.0061 | +11.2 % | +2.2 |
| Helfand slope 1000-3000, mean removed | 0.1364 +- 0.0071 | 0.0162 +- 0.0073 | +13.5 % | +2.2 |
| Helfand coefficient MSD/2t at 1000 | 0.1196 +- 0.0029 | -0.0005 +- 0.0024 | -0.4 % | -0.2 |
| Helfand coefficient MSD/2t at 3000 | 0.1290 +- 0.0045 | 0.0088 +- 0.0045 | +7.4 % | +2.0 |

Green-Kubo running integral against the Helfand local slope at the same lag (the same quantity, multiple-tau correlator against exact integrals):

| t | GK I(t) | Helfand local slope | difference |
|---|---|---|---|
| 118 | 0.1201 +- 0.0019 | 0.1197 +- 0.0020 | -0.34 +- 0.09 % |
| 353 | 0.1212 +- 0.0036 | 0.1207 +- 0.0036 | -0.44 +- 0.30 % |
| 300 | 0.1212 +- 0.0036 | 0.1209 +- 0.0035 | -0.30 +- 0.14 % |
| 1000 | 0.1285 +- 0.0044 | 0.1272 +- 0.0049 | -1.10 +- 1.32 % |
| 3000 | 0.1411 +- 0.0084 | 0.1418 +- 0.0067 | +0.60 +- 2.91 % |

Helfand curves (replica mean +- SE; full curves in gkcheck.json):

| tau | pref <dG^2> | MSD/2tau | MSD/2tau, mean removed | local slope |
|---|---|---|---|---|
| 1 | 0.004976 | 0.0025 +- 0.0000 | 0.0025 +- 0.0000 | 0.0049 +- 0.0000 |
| 2.9 | 0.0401 | 0.0069 +- 0.0001 | 0.0069 +- 0.0001 | 0.0139 +- 0.0001 |
| 9.5 | 0.3924 | 0.0207 +- 0.0002 | 0.0206 +- 0.0002 | 0.0393 +- 0.0004 |
| 31.2 | 3.268 | 0.0524 +- 0.0005 | 0.0523 +- 0.0005 | 0.0876 +- 0.0008 |
| 102 | 18.82 | 0.0922 +- 0.0010 | 0.0922 +- 0.0010 | 0.1190 +- 0.0018 |
| 281 | 61.96 | 0.1102 +- 0.0020 | 0.1102 +- 0.0020 | 0.1209 +- 0.0035 |
| 3e+03 | 772.5 | 0.1289 +- 0.0045 | 0.1307 +- 0.0050 | 0.1418 +- 0.0067 |

Checks:

* Stress offsets: sample means of the off-diagonal stresses against their expected spread 2 int C / t_run: chi^2 = 13.1 on 24 dof (p = 0.96); diagonal (traceless) ratio observed/expected 1.38; first against second half: chi^2 = 26.1 on 24 dof (p = 0.35). The sample-mean term pref sum w m^2 t at t = 1000 is 0.0050 +- 0.0007 (the size of the expected finite-run offset, removed in the 'mean removed' rows).
* Energy drift: max |dE| over the run 6.83e-05 per particle (max rate 1.6e-09; energy fluctuation 1.1e-05 per particle).
* Stored series: spacing 0.1, 420000-420000 rows, 0 non-uniform steps. Increments of G against the trapezoid of the stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the Rust test): largest 26.1 robust SD; above 10 / 20 / 30 SD: 11784 / 62 / 0 (of 20160000 increments).
* Effect on eta of replacing every increment beyond 30 SD by the trapezoid: slope 117.76-353.28 -0.000 %; slope 353.28-1177.6 -0.000 %; slope 100-300 -0.000 %; slope 300-1000 -0.000 %; slope 1000-3000 -0.000 %.
* Sampling, slope 117.76-353.28: SE from replicas 0.0031, from 4 blocks per replica 0.0029; second minus first half -9.6 % (z -2.0).
* Sampling, slope 300-1000: SE from replicas 0.0031, from 4 blocks per replica 0.0045; second minus first half -0.1 % (z -0.0).

### D3_dW7 N1000 (8 replicas, t_cut 123, t_run 64000)

| estimator | eta | minus frozen | relative | z |
|---|---|---|---|---|
| GK frozen (t_cut) | 0.1173 +- 0.0009 | 0.0000 +- 0.0000 | +0.0 % | - |
| GK cutoff 300 | 0.1179 +- 0.0020 | 0.0006 +- 0.0018 | +0.5 % | +0.4 |
| GK cutoff 1000 | 0.1142 +- 0.0050 | -0.0031 +- 0.0052 | -2.6 % | -0.6 |
| Helfand slope 122.88-368.64 | 0.1173 +- 0.0019 | 0.0000 +- 0.0015 | +0.0 % | +0.0 |
| Helfand slope 122.88-368.64, mean removed | 0.1172 +- 0.0018 | -0.0000 +- 0.0014 | -0.0 % | -0.0 |
| Helfand slope 368.64-1228.8 | 0.1162 +- 0.0036 | -0.0011 +- 0.0037 | -0.9 % | -0.3 |
| Helfand slope 368.64-1228.8, mean removed | 0.1158 +- 0.0035 | -0.0015 +- 0.0037 | -1.3 % | -0.4 |
| Helfand slope 100-300 | 0.1172 +- 0.0016 | -0.0001 +- 0.0011 | -0.0 % | -0.0 |
| Helfand slope 100-300, mean removed | 0.1172 +- 0.0016 | -0.0001 +- 0.0011 | -0.1 % | -0.1 |
| Helfand slope 300-1000 | 0.1173 +- 0.0028 | 0.0000 +- 0.0029 | +0.0 % | +0.0 |
| Helfand slope 300-1000, mean removed | 0.1170 +- 0.0028 | -0.0002 +- 0.0029 | -0.2 % | -0.1 |
| Helfand slope 1000-3000 | 0.1162 +- 0.0077 | -0.0011 +- 0.0077 | -0.9 % | -0.1 |
| Helfand slope 1000-3000, mean removed | 0.1148 +- 0.0076 | -0.0025 +- 0.0078 | -2.1 % | -0.3 |
| Helfand coefficient MSD/2t at 1000 | 0.1142 +- 0.0022 | -0.0030 +- 0.0022 | -2.6 % | -1.4 |
| Helfand coefficient MSD/2t at 3000 | 0.1157 +- 0.0058 | -0.0015 +- 0.0058 | -1.3 % | -0.3 |

Green-Kubo running integral against the Helfand local slope at the same lag (the same quantity, multiple-tau correlator against exact integrals):

| t | GK I(t) | Helfand local slope | difference |
|---|---|---|---|
| 123 | 0.1173 +- 0.0009 | 0.1169 +- 0.0010 | -0.30 +- 0.08 % |
| 369 | 0.1175 +- 0.0022 | 0.1172 +- 0.0022 | -0.22 +- 0.13 % |
| 300 | 0.1179 +- 0.0020 | 0.1173 +- 0.0021 | -0.47 +- 0.18 % |
| 1000 | 0.1142 +- 0.0050 | 0.1141 +- 0.0048 | -0.08 +- 0.49 % |
| 3000 | 0.1219 +- 0.0095 | 0.1223 +- 0.0092 | +0.31 +- 1.43 % |

Helfand curves (replica mean +- SE; full curves in gkcheck.json):

| tau | pref <dG^2> | MSD/2tau | MSD/2tau, mean removed | local slope |
|---|---|---|---|---|
| 3.1 | 0.04495 | 0.0072 +- 0.0000 | 0.0072 +- 0.0000 | 0.0143 +- 0.0001 |
| 10.3 | 0.4489 | 0.0218 +- 0.0001 | 0.0218 +- 0.0001 | 0.0414 +- 0.0002 |
| 28.9 | 2.823 | 0.0488 +- 0.0003 | 0.0488 +- 0.0003 | 0.0826 +- 0.0004 |
| 96.2 | 17.02 | 0.0884 +- 0.0005 | 0.0884 +- 0.0004 | 0.1155 +- 0.0008 |
| 320 | 69.53 | 0.1085 +- 0.0011 | 0.1085 +- 0.0011 | 0.1173 +- 0.0022 |
| 1.07e+03 | 243.5 | 0.1142 +- 0.0023 | 0.1140 +- 0.0023 | 0.1134 +- 0.0053 |
| 2.99e+03 | 691.2 | 0.1157 +- 0.0058 | 0.1147 +- 0.0057 | 0.1223 +- 0.0092 |

Checks:

* Stress offsets: sample means of the off-diagonal stresses against their expected spread 2 int C / t_run: chi^2 = 34.4 on 24 dof (p = 0.08); diagonal (traceless) ratio observed/expected 0.73; first against second half: chi^2 = 33.1 on 24 dof (p = 0.10). The sample-mean term pref sum w m^2 t at t = 1000 is 0.0029 +- 0.0008 (the size of the expected finite-run offset, removed in the 'mean removed' rows).
* Energy drift: max |dE| over the run 1.09e-04 per particle (max rate 8.5e-10; energy fluctuation 1.9e-05 per particle).
* Stored series: spacing 0.1, 640000-1280000 rows, 0 non-uniform steps. Increments of G against the trapezoid of the stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the Rust test): largest 29.3 robust SD; above 10 / 20 / 30 SD: 21203 / 105 / 0 (of 46080000 increments).
* Effect on eta of replacing every increment beyond 30 SD by the trapezoid: slope 122.88-368.64 -0.000 %; slope 368.64-1228.8 -0.000 %; slope 100-300 -0.000 %; slope 300-1000 -0.000 %; slope 1000-3000 +0.000 %.
* Sampling, slope 122.88-368.64: SE from replicas 0.0018, from 4 blocks per replica 0.0019; second minus first half -2.4 % (z -0.7).
* Sampling, slope 300-1000: SE from replicas 0.0029, from 4 blocks per replica 0.0029; second minus first half -1.0 % (z -0.2).

### D3_dW8 N1000 (8 replicas, t_cut 108, t_run 73000)

| estimator | eta | minus frozen | relative | z |
|---|---|---|---|---|
| GK frozen (t_cut) | 0.1175 +- 0.0009 | 0.0000 +- 0.0000 | +0.0 % | - |
| GK cutoff 300 | 0.1176 +- 0.0033 | 0.0001 +- 0.0028 | +0.1 % | +0.0 |
| GK cutoff 1000 | 0.1188 +- 0.0064 | 0.0013 +- 0.0060 | +1.1 % | +0.2 |
| Helfand slope 107.52-322.56 | 0.1178 +- 0.0025 | 0.0003 +- 0.0019 | +0.2 % | +0.1 |
| Helfand slope 107.52-322.56, mean removed | 0.1178 +- 0.0026 | 0.0003 +- 0.0020 | +0.3 % | +0.2 |
| Helfand slope 322.56-1075.2 | 0.1184 +- 0.0050 | 0.0009 +- 0.0044 | +0.7 % | +0.2 |
| Helfand slope 322.56-1075.2, mean removed | 0.1185 +- 0.0050 | 0.0010 +- 0.0044 | +0.9 % | +0.2 |
| Helfand slope 100-300 | 0.1178 +- 0.0023 | 0.0003 +- 0.0017 | +0.3 % | +0.2 |
| Helfand slope 100-300, mean removed | 0.1179 +- 0.0024 | 0.0004 +- 0.0018 | +0.3 % | +0.2 |
| Helfand slope 300-1000 | 0.1182 +- 0.0046 | 0.0007 +- 0.0041 | +0.6 % | +0.2 |
| Helfand slope 300-1000, mean removed | 0.1183 +- 0.0047 | 0.0008 +- 0.0041 | +0.7 % | +0.2 |
| Helfand slope 1000-3000 | 0.1233 +- 0.0061 | 0.0058 +- 0.0060 | +4.9 % | +1.0 |
| Helfand slope 1000-3000, mean removed | 0.1241 +- 0.0059 | 0.0066 +- 0.0057 | +5.7 % | +1.2 |
| Helfand coefficient MSD/2t at 1000 | 0.1154 +- 0.0037 | -0.0021 +- 0.0031 | -1.8 % | -0.7 |
| Helfand coefficient MSD/2t at 3000 | 0.1210 +- 0.0050 | 0.0035 +- 0.0048 | +3.0 % | +0.7 |

Green-Kubo running integral against the Helfand local slope at the same lag (the same quantity, multiple-tau correlator against exact integrals):

| t | GK I(t) | Helfand local slope | difference |
|---|---|---|---|
| 108 | 0.1175 +- 0.0009 | 0.1171 +- 0.0010 | -0.30 +- 0.09 % |
| 323 | 0.1179 +- 0.0035 | 0.1178 +- 0.0036 | -0.12 +- 0.16 % |
| 300 | 0.1176 +- 0.0033 | 0.1176 +- 0.0035 | +0.01 +- 0.17 % |
| 1000 | 0.1188 +- 0.0064 | 0.1189 +- 0.0066 | +0.11 +- 0.53 % |
| 3000 | 0.1319 +- 0.0077 | 0.1332 +- 0.0077 | +1.10 +- 1.61 % |

Helfand curves (replica mean +- SE; full curves in gkcheck.json):

| tau | pref <dG^2> | MSD/2tau | MSD/2tau, mean removed | local slope |
|---|---|---|---|---|
| 3.1 | 0.04539 | 0.0073 +- 0.0001 | 0.0073 +- 0.0001 | 0.0145 +- 0.0001 |
| 10.3 | 0.4536 | 0.0220 +- 0.0002 | 0.0220 +- 0.0002 | 0.0418 +- 0.0003 |
| 28.9 | 2.854 | 0.0494 +- 0.0004 | 0.0494 +- 0.0004 | 0.0836 +- 0.0007 |
| 96.2 | 17.22 | 0.0895 +- 0.0007 | 0.0895 +- 0.0007 | 0.1166 +- 0.0009 |
| 320 | 69.95 | 0.1092 +- 0.0017 | 0.1092 +- 0.0018 | 0.1177 +- 0.0036 |
| 1.07e+03 | 246.7 | 0.1157 +- 0.0039 | 0.1158 +- 0.0039 | 0.1187 +- 0.0068 |
| 2.99e+03 | 722.5 | 0.1210 +- 0.0050 | 0.1215 +- 0.0049 | 0.1331 +- 0.0076 |

Checks:

* Stress offsets: sample means of the off-diagonal stresses against their expected spread 2 int C / t_run: chi^2 = 27.2 on 24 dof (p = 0.29); diagonal (traceless) ratio observed/expected 0.54; first against second half: chi^2 = 32.3 on 24 dof (p = 0.12). The sample-mean term pref sum w m^2 t at t = 1000 is 0.0029 +- 0.0009 (the size of the expected finite-run offset, removed in the 'mean removed' rows).
* Energy drift: max |dE| over the run 8.79e-05 per particle (max rate 1.2e-09; energy fluctuation 1.4e-05 per particle).
* Stored series: spacing 0.1, 730000-730000 rows, 0 non-uniform steps. Increments of G against the trapezoid of the stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the Rust test): largest 33.5 robust SD; above 10 / 20 / 30 SD: 22260 / 162 / 4 (of 35040000 increments).
* Effect on eta of replacing every increment beyond 30 SD by the trapezoid: slope 107.52-322.56 -0.001 %; slope 322.56-1075.2 -0.001 %; slope 100-300 -0.001 %; slope 300-1000 -0.001 %; slope 1000-3000 +0.001 %.
* Sampling, slope 107.52-322.56: SE from replicas 0.0026, from 4 blocks per replica 0.0025; second minus first half -1.5 % (z -0.3).
* Sampling, slope 300-1000: SE from replicas 0.0048, from 4 blocks per replica 0.0044; second minus first half +5.0 % (z +0.6).

### D4_dW6.5 N1000 (8 replicas, t_cut 128, t_run 63000)

| estimator | eta | minus frozen | relative | z |
|---|---|---|---|---|
| GK frozen (t_cut) | 0.1190 +- 0.0008 | 0.0000 +- 0.0000 | +0.0 % | - |
| GK cutoff 300 | 0.1200 +- 0.0017 | 0.0010 +- 0.0014 | +0.8 % | +0.7 |
| GK cutoff 1000 | 0.1236 +- 0.0050 | 0.0046 +- 0.0047 | +3.9 % | +1.0 |
| Helfand slope 128-384 | 0.1196 +- 0.0015 | 0.0006 +- 0.0011 | +0.5 % | +0.5 |
| Helfand slope 128-384, mean removed | 0.1195 +- 0.0015 | 0.0005 +- 0.0010 | +0.4 % | +0.4 |
| Helfand slope 384-1280 | 0.1235 +- 0.0039 | 0.0045 +- 0.0036 | +3.8 % | +1.3 |
| Helfand slope 384-1280, mean removed | 0.1232 +- 0.0039 | 0.0042 +- 0.0035 | +3.5 % | +1.2 |
| Helfand slope 100-300 | 0.1193 +- 0.0012 | 0.0003 +- 0.0007 | +0.2 % | +0.4 |
| Helfand slope 100-300, mean removed | 0.1192 +- 0.0012 | 0.0002 +- 0.0007 | +0.1 % | +0.3 |
| Helfand slope 300-1000 | 0.1230 +- 0.0031 | 0.0040 +- 0.0028 | +3.4 % | +1.4 |
| Helfand slope 300-1000, mean removed | 0.1227 +- 0.0031 | 0.0037 +- 0.0027 | +3.1 % | +1.4 |
| Helfand slope 1000-3000 | 0.1281 +- 0.0049 | 0.0091 +- 0.0050 | +7.6 % | +1.8 |
| Helfand slope 1000-3000, mean removed | 0.1281 +- 0.0051 | 0.0091 +- 0.0051 | +7.6 % | +1.8 |
| Helfand coefficient MSD/2t at 1000 | 0.1186 +- 0.0024 | -0.0004 +- 0.0020 | -0.3 % | -0.2 |
| Helfand coefficient MSD/2t at 3000 | 0.1245 +- 0.0038 | 0.0055 +- 0.0038 | +4.7 % | +1.5 |

Green-Kubo running integral against the Helfand local slope at the same lag (the same quantity, multiple-tau correlator against exact integrals):

| t | GK I(t) | Helfand local slope | difference |
|---|---|---|---|
| 128 | 0.1190 +- 0.0008 | 0.1187 +- 0.0008 | -0.22 +- 0.08 % |
| 384 | 0.1203 +- 0.0023 | 0.1201 +- 0.0023 | -0.14 +- 0.12 % |
| 300 | 0.1200 +- 0.0017 | 0.1199 +- 0.0018 | -0.06 +- 0.09 % |
| 1000 | 0.1236 +- 0.0050 | 0.1236 +- 0.0049 | +0.04 +- 0.49 % |
| 3000 | 0.1288 +- 0.0061 | 0.1283 +- 0.0068 | -0.46 +- 1.10 % |

Helfand curves (replica mean +- SE; full curves in gkcheck.json):

| tau | pref <dG^2> | MSD/2tau | MSD/2tau, mean removed | local slope |
|---|---|---|---|---|
| 3.1 | 0.04476 | 0.0072 +- 0.0000 | 0.0072 +- 0.0000 | 0.0143 +- 0.0001 |
| 10.3 | 0.447 | 0.0217 +- 0.0001 | 0.0217 +- 0.0001 | 0.0412 +- 0.0003 |
| 28.9 | 2.819 | 0.0488 +- 0.0003 | 0.0487 +- 0.0003 | 0.0827 +- 0.0005 |
| 96.2 | 17.13 | 0.0890 +- 0.0004 | 0.0890 +- 0.0004 | 0.1171 +- 0.0005 |
| 320 | 70.57 | 0.1102 +- 0.0009 | 0.1100 +- 0.0009 | 0.1201 +- 0.0019 |
| 1.07e+03 | 253.5 | 0.1189 +- 0.0025 | 0.1187 +- 0.0024 | 0.1239 +- 0.0051 |
| 2.99e+03 | 743.8 | 0.1245 +- 0.0038 | 0.1244 +- 0.0039 | 0.1282 +- 0.0067 |

Checks:

* Stress offsets: sample means of the off-diagonal stresses against their expected spread 2 int C / t_run: chi^2 = 24.5 on 24 dof (p = 0.43); diagonal (traceless) ratio observed/expected 1.30; first against second half: chi^2 = 31.8 on 24 dof (p = 0.13). The sample-mean term pref sum w m^2 t at t = 1000 is 0.0033 +- 0.0010 (the size of the expected finite-run offset, removed in the 'mean removed' rows).
* Energy drift: max |dE| over the run 1.34e-04 per particle (max rate 1.0e-09; energy fluctuation 2.7e-05 per particle).
* Stored series: spacing 0.1, 630000-1280000 rows, 0 non-uniform steps. Increments of G against the trapezoid of the stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the Rust test): largest 20.4 robust SD; above 10 / 20 / 30 SD: 2559 / 1 / 0 (of 45840000 increments).
* Effect on eta of replacing every increment beyond 30 SD by the trapezoid: slope 128-384 -0.000 %; slope 384-1280 +0.000 %; slope 100-300 +0.000 %; slope 300-1000 -0.000 %; slope 1000-3000 +0.000 %.
* Sampling, slope 128-384: SE from replicas 0.0016, from 4 blocks per replica 0.0020; second minus first half +0.9 % (z +0.3).
* Sampling, slope 300-1000: SE from replicas 0.0031, from 4 blocks per replica 0.0040; second minus first half -3.3 % (z -0.7).

### D4_dW7 N1000 (6 replicas, t_cut 108, t_run 72000)

| estimator | eta | minus frozen | relative | z |
|---|---|---|---|---|
| GK frozen (t_cut) | 0.1141 +- 0.0015 | 0.0000 +- 0.0000 | +0.0 % | - |
| GK cutoff 300 | 0.1164 +- 0.0033 | 0.0022 +- 0.0027 | +2.0 % | +0.8 |
| GK cutoff 1000 | 0.1151 +- 0.0040 | 0.0010 +- 0.0043 | +0.9 % | +0.2 |
| Helfand slope 107.52-322.56 | 0.1159 +- 0.0024 | 0.0018 +- 0.0016 | +1.5 % | +1.1 |
| Helfand slope 107.52-322.56, mean removed | 0.1160 +- 0.0024 | 0.0019 +- 0.0016 | +1.7 % | +1.2 |
| Helfand slope 322.56-1075.2 | 0.1156 +- 0.0027 | 0.0015 +- 0.0026 | +1.3 % | +0.6 |
| Helfand slope 322.56-1075.2, mean removed | 0.1160 +- 0.0026 | 0.0019 +- 0.0026 | +1.7 % | +0.7 |
| Helfand slope 100-300 | 0.1158 +- 0.0023 | 0.0016 +- 0.0014 | +1.4 % | +1.2 |
| Helfand slope 100-300, mean removed | 0.1159 +- 0.0023 | 0.0018 +- 0.0014 | +1.5 % | +1.3 |
| Helfand slope 300-1000 | 0.1156 +- 0.0025 | 0.0015 +- 0.0024 | +1.3 % | +0.6 |
| Helfand slope 300-1000, mean removed | 0.1160 +- 0.0025 | 0.0019 +- 0.0024 | +1.7 % | +0.8 |
| Helfand slope 1000-3000 | 0.1165 +- 0.0045 | 0.0024 +- 0.0051 | +2.1 % | +0.5 |
| Helfand slope 1000-3000, mean removed | 0.1176 +- 0.0045 | 0.0035 +- 0.0051 | +3.0 % | +0.7 |
| Helfand coefficient MSD/2t at 1000 | 0.1128 +- 0.0022 | -0.0013 +- 0.0019 | -1.1 % | -0.7 |
| Helfand coefficient MSD/2t at 3000 | 0.1155 +- 0.0036 | 0.0013 +- 0.0040 | +1.2 % | +0.3 |

Green-Kubo running integral against the Helfand local slope at the same lag (the same quantity, multiple-tau correlator against exact integrals):

| t | GK I(t) | Helfand local slope | difference |
|---|---|---|---|
| 108 | 0.1141 +- 0.0015 | 0.1139 +- 0.0015 | -0.21 +- 0.05 % |
| 323 | 0.1166 +- 0.0033 | 0.1164 +- 0.0031 | -0.17 +- 0.22 % |
| 300 | 0.1164 +- 0.0033 | 0.1163 +- 0.0031 | -0.03 +- 0.18 % |
| 1000 | 0.1151 +- 0.0040 | 0.1152 +- 0.0039 | +0.02 +- 0.22 % |
| 3000 | 0.1192 +- 0.0064 | 0.1218 +- 0.0071 | +2.29 +- 2.24 % |

Helfand curves (replica mean +- SE; full curves in gkcheck.json):

| tau | pref <dG^2> | MSD/2tau | MSD/2tau, mean removed | local slope |
|---|---|---|---|---|
| 3.1 | 0.044 | 0.0071 +- 0.0000 | 0.0071 +- 0.0000 | 0.0140 +- 0.0001 |
| 10.3 | 0.4389 | 0.0213 +- 0.0001 | 0.0213 +- 0.0001 | 0.0405 +- 0.0003 |
| 28.9 | 2.765 | 0.0478 +- 0.0003 | 0.0478 +- 0.0003 | 0.0810 +- 0.0006 |
| 96.2 | 16.71 | 0.0869 +- 0.0008 | 0.0869 +- 0.0008 | 0.1133 +- 0.0013 |
| 320 | 68.54 | 0.1070 +- 0.0018 | 0.1071 +- 0.0017 | 0.1164 +- 0.0031 |
| 1.07e+03 | 240.9 | 0.1130 +- 0.0022 | 0.1133 +- 0.0022 | 0.1149 +- 0.0041 |
| 2.99e+03 | 689.5 | 0.1154 +- 0.0036 | 0.1162 +- 0.0035 | 0.1218 +- 0.0070 |

Checks:

* Stress offsets: sample means of the off-diagonal stresses against their expected spread 2 int C / t_run: chi^2 = 18.4 on 18 dof (p = 0.43); diagonal (traceless) ratio observed/expected 0.28; first against second half: chi^2 = 11.5 on 18 dof (p = 0.87). The sample-mean term pref sum w m^2 t at t = 1000 is 0.0016 +- 0.0003 (the size of the expected finite-run offset, removed in the 'mean removed' rows).
* Energy drift: max |dE| over the run 2.14e-04 per particle (max rate 1.6e-09; energy fluctuation 3.6e-05 per particle).
* Stored series: spacing 0.1, 720000-1300000 rows, 0 non-uniform steps. Increments of G against the trapezoid of the stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the Rust test): largest 17.7 robust SD; above 10 / 20 / 30 SD: 1403 / 0 / 0 (of 39840000 increments).
* Effect on eta of replacing every increment beyond 30 SD by the trapezoid: slope 107.52-322.56 +0.000 %; slope 322.56-1075.2 +0.000 %; slope 100-300 -0.000 %; slope 300-1000 +0.000 %; slope 1000-3000 -0.000 %.
* Sampling, slope 107.52-322.56: SE from replicas 0.0025, from 4 blocks per replica 0.0019; second minus first half -1.8 % (z -0.7).
* Sampling, slope 300-1000: SE from replicas 0.0027, from 4 blocks per replica 0.0030; second minus first half +10.4 % (z +1.9).

### D4_dW8 N1000 (8 replicas, t_cut 138, t_run 120000)

| estimator | eta | minus frozen | relative | z |
|---|---|---|---|---|
| GK frozen (t_cut) | 0.1183 +- 0.0011 | 0.0000 +- 0.0000 | +0.0 % | - |
| GK cutoff 300 | 0.1176 +- 0.0024 | -0.0008 +- 0.0017 | -0.6 % | -0.4 |
| GK cutoff 1000 | 0.1189 +- 0.0041 | 0.0006 +- 0.0038 | +0.5 % | +0.2 |
| Helfand slope 138.24-414.72 | 0.1177 +- 0.0021 | -0.0006 +- 0.0014 | -0.5 % | -0.5 |
| Helfand slope 138.24-414.72, mean removed | 0.1177 +- 0.0021 | -0.0006 +- 0.0014 | -0.5 % | -0.4 |
| Helfand slope 414.72-1382.4 | 0.1183 +- 0.0036 | -0.0000 +- 0.0033 | -0.0 % | -0.0 |
| Helfand slope 414.72-1382.4, mean removed | 0.1185 +- 0.0035 | 0.0002 +- 0.0031 | +0.2 % | +0.1 |
| Helfand slope 100-300 | 0.1181 +- 0.0015 | -0.0002 +- 0.0007 | -0.2 % | -0.3 |
| Helfand slope 100-300, mean removed | 0.1182 +- 0.0015 | -0.0001 +- 0.0007 | -0.1 % | -0.2 |
| Helfand slope 300-1000 | 0.1180 +- 0.0030 | -0.0003 +- 0.0024 | -0.3 % | -0.1 |
| Helfand slope 300-1000, mean removed | 0.1182 +- 0.0029 | -0.0002 +- 0.0023 | -0.1 % | -0.1 |
| Helfand slope 1000-3000 | 0.1172 +- 0.0063 | -0.0011 +- 0.0061 | -1.0 % | -0.2 |
| Helfand slope 1000-3000, mean removed | 0.1176 +- 0.0061 | -0.0007 +- 0.0058 | -0.6 % | -0.1 |
| Helfand coefficient MSD/2t at 1000 | 0.1151 +- 0.0023 | -0.0032 +- 0.0017 | -2.7 % | -1.9 |
| Helfand coefficient MSD/2t at 3000 | 0.1167 +- 0.0048 | -0.0016 +- 0.0045 | -1.4 % | -0.4 |

Green-Kubo running integral against the Helfand local slope at the same lag (the same quantity, multiple-tau correlator against exact integrals):

| t | GK I(t) | Helfand local slope | difference |
|---|---|---|---|
| 138 | 0.1183 +- 0.0011 | 0.1181 +- 0.0011 | -0.22 +- 0.04 % |
| 415 | 0.1169 +- 0.0029 | 0.1171 +- 0.0029 | +0.19 +- 0.12 % |
| 300 | 0.1176 +- 0.0024 | 0.1174 +- 0.0024 | -0.12 +- 0.07 % |
| 1000 | 0.1189 +- 0.0041 | 0.1185 +- 0.0042 | -0.39 +- 0.43 % |
| 3000 | 0.1190 +- 0.0076 | 0.1180 +- 0.0077 | -0.83 +- 0.68 % |

Helfand curves (replica mean +- SE; full curves in gkcheck.json):

| tau | pref <dG^2> | MSD/2tau | MSD/2tau, mean removed | local slope |
|---|---|---|---|---|
| 3.1 | 0.04463 | 0.0072 +- 0.0000 | 0.0072 +- 0.0000 | 0.0142 +- 0.0001 |
| 10.3 | 0.4454 | 0.0216 +- 0.0001 | 0.0216 +- 0.0001 | 0.0411 +- 0.0003 |
| 28.9 | 2.805 | 0.0485 +- 0.0003 | 0.0485 +- 0.0003 | 0.0823 +- 0.0005 |
| 96.2 | 16.99 | 0.0883 +- 0.0006 | 0.0883 +- 0.0006 | 0.1158 +- 0.0009 |
| 320 | 69.82 | 0.1090 +- 0.0012 | 0.1090 +- 0.0012 | 0.1172 +- 0.0026 |
| 1.07e+03 | 245.9 | 0.1153 +- 0.0024 | 0.1154 +- 0.0023 | 0.1184 +- 0.0045 |
| 2.99e+03 | 697 | 0.1167 +- 0.0048 | 0.1170 +- 0.0046 | 0.1180 +- 0.0077 |

Checks:

* Stress offsets: sample means of the off-diagonal stresses against their expected spread 2 int C / t_run: chi^2 = 24.5 on 24 dof (p = 0.43); diagonal (traceless) ratio observed/expected 0.69; first against second half: chi^2 = 17.9 on 24 dof (p = 0.81). The sample-mean term pref sum w m^2 t at t = 1000 is 0.0015 +- 0.0003 (the size of the expected finite-run offset, removed in the 'mean removed' rows).
* Energy drift: max |dE| over the run 1.57e-04 per particle (max rate 1.3e-09; energy fluctuation 3.3e-05 per particle).
* Stored series: spacing 0.1, 1200000-1770000 rows, 0 non-uniform steps. Increments of G against the trapezoid of the stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the Rust test): largest 20.2 robust SD; above 10 / 20 / 30 SD: 3738 / 1 / 0 (of 71280000 increments).
* Effect on eta of replacing every increment beyond 30 SD by the trapezoid: slope 138.24-414.72 +0.000 %; slope 414.72-1382.4 -0.000 %; slope 100-300 +0.000 %; slope 300-1000 +0.000 %; slope 1000-3000 +0.000 %.
* Sampling, slope 138.24-414.72: SE from replicas 0.0022, from 4 blocks per replica 0.0015; second minus first half +3.9 % (z +2.1).
* Sampling, slope 300-1000: SE from replicas 0.0030, from 4 blocks per replica 0.0026; second minus first half +6.5 % (z +1.9).

### eta barrier comparison by estimator (I(barrier) / I(6.5) - 1)

The same trajectories enter every row; rows are not independent evidence.

| family | barrier | estimator | difference |
|---|---|---|---|
| D2 | 7 | GK frozen (t_cut) | +5.1 +- 2.0 % |
| D2 | 7 | GK cutoff 300 | +6.9 +- 3.5 % |
| D2 | 7 | GK cutoff 1000 | -8.4 +- 3.8 % |
| D2 | 7 | Helfand slope 100-300 | +5.8 +- 2.4 % |
| D2 | 7 | Helfand slope 300-1000 | -2.6 +- 3.5 % |
| D2 | 7 | Helfand slope 1000-3000 | -2.0 +- 9.3 % |
| D2 | 7 | Helfand coefficient MSD/2t at 1000 | -0.5 +- 2.9 % |
| D2 | 7 | Helfand coefficient MSD/2t at 3000 | -1.5 +- 6.7 % |
| D2 | 8 | GK frozen (t_cut) | +5.9 +- 2.5 % |
| D2 | 8 | GK cutoff 300 | +6.5 +- 3.7 % |
| D2 | 8 | GK cutoff 1000 | -0.0 +- 5.5 % |
| D2 | 8 | Helfand slope 100-300 | +6.0 +- 3.0 % |
| D2 | 8 | Helfand slope 300-1000 | +1.9 +- 4.5 % |
| D2 | 8 | Helfand slope 1000-3000 | +2.8 +- 8.5 % |
| D2 | 8 | Helfand coefficient MSD/2t at 1000 | +2.9 +- 3.8 % |
| D2 | 8 | Helfand coefficient MSD/2t at 3000 | +2.9 +- 6.8 % |
| D3 | 7 | GK frozen (t_cut) | -2.4 +- 1.7 % |
| D3 | 7 | GK cutoff 300 | -2.8 +- 3.3 % |
| D3 | 7 | GK cutoff 1000 | -11.1 +- 4.9 % |
| D3 | 7 | Helfand slope 100-300 | -2.7 +- 2.6 % |
| D3 | 7 | Helfand slope 300-1000 | -4.9 +- 3.5 % |
| D3 | 7 | Helfand slope 1000-3000 | -13.0 +- 6.9 % |
| D3 | 7 | Helfand coefficient MSD/2t at 1000 | -4.5 +- 3.0 % |
| D3 | 7 | Helfand coefficient MSD/2t at 3000 | -10.3 +- 5.4 % |
| D3 | 8 | GK frozen (t_cut) | -2.2 +- 1.8 % |
| D3 | 8 | GK cutoff 300 | -3.0 +- 4.0 % |
| D3 | 8 | GK cutoff 1000 | -7.5 +- 5.9 % |
| D3 | 8 | Helfand slope 100-300 | -2.2 +- 2.9 % |
| D3 | 8 | Helfand slope 300-1000 | -4.2 +- 4.6 % |
| D3 | 8 | Helfand slope 1000-3000 | -7.7 +- 6.1 % |
| D3 | 8 | Helfand coefficient MSD/2t at 1000 | -3.5 +- 3.9 % |
| D3 | 8 | Helfand coefficient MSD/2t at 3000 | -6.2 +- 5.1 % |
| D4 | 7 | GK frozen (t_cut) | -4.1 +- 1.4 % |
| D4 | 7 | GK cutoff 300 | -3.0 +- 3.0 % |
| D4 | 7 | GK cutoff 1000 | -6.8 +- 5.0 % |
| D4 | 7 | Helfand slope 100-300 | -3.0 +- 2.2 % |
| D4 | 7 | Helfand slope 300-1000 | -6.0 +- 3.2 % |
| D4 | 7 | Helfand slope 1000-3000 | -9.0 +- 5.0 % |
| D4 | 7 | Helfand coefficient MSD/2t at 1000 | -4.9 +- 2.6 % |
| D4 | 7 | Helfand coefficient MSD/2t at 3000 | -7.3 +- 4.1 % |
| D4 | 8 | GK frozen (t_cut) | -0.6 +- 1.2 % |
| D4 | 8 | GK cutoff 300 | -2.0 +- 2.5 % |
| D4 | 8 | GK cutoff 1000 | -3.8 +- 5.1 % |
| D4 | 8 | Helfand slope 100-300 | -1.0 +- 1.6 % |
| D4 | 8 | Helfand slope 300-1000 | -4.1 +- 3.4 % |
| D4 | 8 | Helfand slope 1000-3000 | -8.5 +- 6.1 % |
| D4 | 8 | Helfand coefficient MSD/2t at 1000 | -3.0 +- 2.8 % |
| D4 | 8 | Helfand coefficient MSD/2t at 3000 | -6.3 +- 4.8 % |


## lambda: change of the running integral beyond the cutoff

| state | reps | t_cut | I(t_cut) | 2 t_cut | 5 t_cut | 10 t_cut | 20 t_cut | frozen test |
|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 N1000 | 8 | 159 | 0.6206 +- 0.0087 | +2.3 % (z +1.2) | +4.0 % (z +1.0) | +12.7 % (z +1.4) | +17.6 % (z +1.4) | +12.7 % z +1.4 |
| D2_dW7 N1000 | 8 | 184 | 0.5953 +- 0.018 | -1.7 % (z -0.8) | -4.9 % (z -1.3) | -3.2 % (z -0.5) | -5.8 % (z -0.8) | -3.2 % z -0.5 |
| D2_dW8 N1000 | 8 | 154 | 0.6043 +- 0.0087 | +0.6 % (z +0.7) | +0.5 % (z +0.1) | +1.9 % (z +0.4) | -1.9 % (z -0.3) | +1.9 % z +0.4 |
| D3_dW6.5 N1000 | 8 | 184 | 0.6855 +- 0.016 | +0.5 % (z +0.2) | +6.3 % (z +1.4) | +8.1 % (z +0.8) | +12.1 % (z +0.8) | +8.1 % z +0.8 |
| D3_dW7 N1000 | 8 | 154 | 0.7017 +- 0.015 | +2.3 % (z +2.1) | -2.1 % (z -0.8) | -4.8 % (z -1.0) | -8.6 % (z -1.1) | -4.8 % z -1.0 |
| D3_dW8 N1000 | 8 | 148 | 0.6758 +- 0.016 | -1.3 % (z -0.9) | -5.1 % (z -1.1) | -9.2 % (z -1.3) | -15.5 % (z -3.0) | -9.2 % z -1.3 |
| D4_dW6.5 N1000 | 8 | 154 | 0.8834 +- 0.025 | +1.2 % (z +1.1) | +3.2 % (z +1.5) | -1.0 % (z -0.2) | -6.5 % (z -1.2) | -1.0 % z -0.2 |
| D4_dW7 N1000 | 6 | 184 | 0.9393 +- 0.024 | +0.7 % (z +0.9) | +0.2 % (z +0.1) | -0.7 % (z -0.1) | +5.3 % (z +0.9) | -0.7 % z -0.1 |
| D4_dW8 N1000 | 8 | 205 | 0.9325 +- 0.0087 | -0.1 % (z -0.1) | -1.5 % (z -0.8) | -5.8 % (z -1.2) | -5.5 % (z -0.8) | -5.8 % z -1.2 |

Pooled over 9 states at 5 t_cut: mean relative change +0.06 +- 1.18 % (inverse-variance -0.07 +- 0.96 %); |z| > 2.576 in 0 (about 0.09 expected by chance).

Pooled over 9 states at 10 t_cut: mean relative change -0.24 +- 2.16 % (inverse-variance -1.74 +- 1.91 %); |z| > 2.576 in 0 (about 0.09 expected by chance).

### lambda: per-replica changes at 10 t_cut and leave-one-out z

* D2_dW6.5 N1000: per replica (% of I(t_cut)) [-6.9, -6.3, +59.3, +1.1, +21.4, +8.8, +36.0, -12.1]; z without each replica [+1.6, +1.6, +0.9, +1.4, +1.1, +1.3, +1.0, +1.7]
* D2_dW7 N1000: per replica (% of I(t_cut)) [-21.0, +22.4, -25.9, -12.1, +4.1, -9.3, +11.0, +5.4]; z without each replica [-0.1, -1.3, +0.0, -0.3, -0.6, -0.3, -0.8, -0.7]
* D2_dW8 N1000: per replica (% of I(t_cut)) [+5.6, +3.1, -10.1, -4.2, +28.5, +7.2, -21.1, +5.9]; z without each replica [+0.2, +0.3, +0.6, +0.5, -0.5, +0.2, +1.1, +0.2]
* D3_dW6.5 N1000: per replica (% of I(t_cut)) [-35.0, +25.5, +34.4, -9.2, +47.9, +14.4, -8.2, -5.1]; z without each replica [+1.7, +0.5, +0.4, +1.0, +0.3, +0.6, +1.0, +0.9]
* D3_dW7 N1000: per replica (% of I(t_cut)) [-15.6, +5.5, +1.1, -3.2, +18.0, -2.1, -16.7, -25.3]; z without each replica [-0.6, -1.2, -1.0, -0.9, -1.9, -0.9, -0.6, -0.4]
* D3_dW8 N1000: per replica (% of I(t_cut)) [-31.2, -10.1, +30.6, +0.2, -28.3, -8.3, -7.3, -19.4]; z without each replica [-0.9, -1.2, -3.4, -1.4, -0.9, -1.2, -1.2, -1.0]
* D4_dW6.5 N1000: per replica (% of I(t_cut)) [+7.9, -2.3, -6.4, +19.8, -17.4, -15.9, +12.3, -6.2]; z without each replica [-0.4, -0.2, -0.0, -1.0, +0.3, +0.2, -0.6, -0.1]
* D4_dW7 N1000: per replica (% of I(t_cut)) [+16.0, +9.0, +0.8, -1.3, -5.7, -22.9]; z without each replica [-0.8, -0.4, -0.1, -0.1, +0.0, +1.0]
* D4_dW8 N1000: per replica (% of I(t_cut)) [-12.1, -2.8, +9.8, -23.4, -19.5, -6.0, -10.4, +17.5]; z without each replica [-0.9, -1.1, -1.6, -0.7, -0.7, -1.0, -0.9, -2.2]

### lambda: difference from barrier 6.5 at common cutoffs (N = 1000)

| family | barrier | t=50 | t=75 | t=100 | t=150 | t=200 | t=300 | t=500 | t=750 | t=1000 | t=1500 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D2 | 7 | -2.4+-1.8 | -3.5+-2.2 | -4.2+-2.6 | -4.8+-3.0 | -4.9+-3.4 | -5.9+-4.6 | -8.9+-4.5 | -11.5+-5.5 | -12.8+-7.1 | -15.2+-9.0 |
| D2 | 8 | +1.0+-1.7 | +0.4+-1.8 | -0.2+-2.0 | -2.3+-2.0 | -3.3+-2.2 | -4.1+-2.8 | -2.5+-2.8 | -5.9+-4.8 | -5.8+-6.8 | -11.0+-8.7 |
| D3 | 7 | +3.5+-2.1 | +3.8+-2.2 | +3.8+-2.4 | +3.3+-3.0 | +3.5+-3.5 | +5.5+-4.3 | -1.0+-5.2 | -6.0+-5.3 | -7.1+-6.6 | -11.0+-8.5 |
| D3 | 8 | +0.6+-2.4 | +0.6+-2.4 | +0.6+-2.6 | -0.3+-3.2 | -1.4+-3.6 | -2.0+-4.4 | -7.1+-5.4 | -12.2+-6.5 | -10.1+-8.4 | -18.1+-9.4 |
| D4 | 7 | +3.6+-2.9 | +4.0+-3.0 | +4.5+-3.2 | +5.5+-3.9 | +5.3+-4.3 | +5.4+-4.5 | +2.7+-4.9 | +5.1+-5.3 | +5.6+-7.0 | +9.0+-9.7 |
| D4 | 8 | +2.0+-2.5 | +2.5+-2.5 | +3.0+-2.6 | +3.9+-3.1 | +4.4+-3.4 | +4.7+-3.8 | +0.9+-4.2 | +0.4+-4.0 | +4.2+-5.6 | +3.0+-7.0 |

### lambda: grouped (barrier 6.5 against 7 and 8)

| m x t_cut | all states | positive | barrier 6.5 | barriers 7, 8 | z of the difference |
|---|---|---|---|---|---|
| 5 | -0.07 +- 0.96 % | 5/9 | +3.82 +- 1.79 % | -1.62 +- 1.13 % | +2.57 |
| 10 | -1.74 +- 1.91 % | 3/9 | +2.98 +- 3.81 % | -3.33 +- 2.21 % | +1.43 |
| 20 | -4.57 +- 2.28 % | 3/9 | -1.45 +- 4.64 % | -5.56 +- 2.61 % | +0.77 |

I(6.5) / mean(I(7), I(8)) - 1 at common cutoffs:

| t | D2 | D3 | D4 | pooled |
|---|---|---|---|---|
| 50 | +0.7 +- 1.5 | -2.0 +- 1.9 | -2.7 +- 2.3 | -0.83 +- 1.03 (z -0.8) |
| 75 | +1.6 +- 1.7 | -2.2 +- 1.8 | -3.1 +- 2.3 | -0.79 +- 1.10 (z -0.7) |
| 100 | +2.2 +- 1.9 | -2.2 +- 1.9 | -3.6 +- 2.5 | -0.81 +- 1.20 (z -0.7) |
| 150 | +3.6 +- 2.2 | -1.5 +- 2.6 | -4.5 +- 3.0 | +0.04 +- 1.46 (z +0.0) |
| 200 | +4.3 +- 2.6 | -1.1 +- 3.0 | -4.6 +- 3.2 | +0.25 +- 1.66 (z +0.2) |
| 300 | +5.3 +- 3.5 | -1.7 +- 3.7 | -4.8 +- 3.6 | -0.36 +- 2.07 (z -0.2) |
| 500 | +6.0 +- 3.5 | +4.2 +- 5.0 | -1.8 +- 4.2 | +3.12 +- 2.38 (z +1.3) |
| 750 | +9.5 +- 5.3 | +10.0 +- 5.9 | -2.7 +- 4.0 | +3.57 +- 2.81 (z +1.3) |
| 1000 | +10.3 +- 7.5 | +9.4 +- 7.6 | -4.7 +- 5.4 | +2.59 +- 3.78 (z +0.7) |
| 1500 | +15.1 +- 10.9 | +17.0 +- 10.8 | -5.7 +- 6.7 | +3.72 +- 5.05 (z +0.7) |
| 2000 | +20.1 +- 13.3 | +18.8 +- 13.2 | -5.8 +- 7.1 | +3.46 +- 5.67 (z +0.6) |
| 3000 | +28.1 +- 14.2 | +28.5 +- 17.4 | -9.5 +- 7.4 | +2.25 +- 6.14 (z +0.4) |
| 5000 | +34.3 +- 19.8 | +37.2 +- 21.8 | -15.2 +- 8.0 | -3.38 +- 7.05 (z -0.5) |

Relative standard error of I at the state's cutoff and at common cutoffs 300 and 1000: D2_dW6.5 N1000 1.4 / 2.5 / 5.9 %; D2_dW7 N1000 3.1 / 4.1 / 5.6 %; D2_dW8 N1000 1.4 / 1.5 / 4.2 %; D3_dW6.5 N1000 2.3 / 3.1 / 5.3 %; D3_dW7 N1000 2.1 / 2.7 / 4.7 %; D3_dW8 N1000 2.4 / 3.2 / 7.7 %; D4_dW6.5 N1000 2.9 / 3.5 / 5.1 %; D4_dW7 N1000 2.5 / 2.6 / 4.2 %; D4_dW8 N1000 0.9 / 0.9 / 1.6 %.

### lambda: Einstein-Helfand estimate (no cutoff choice) relative to I(t_cut)

| state | 1 t_cut | 1.5 t_cut | 2 t_cut | 3 t_cut | 5 t_cut | 10 t_cut | 20 t_cut | 50 t_cut |
|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 N1000 | -22.1+-0.9 | -14.8+-1.1 | -11.1+-1.4 | -7.4+-1.7 | -4.8+-2.2 | -2.1+-4.5 | -0.8+-6.1 | - |
| D2_dW7 N1000 | -18.7+-1.7 | -12.6+-2.1 | -9.9+-2.6 | -8.1+-3.0 | -7.6+-3.2 | -7.9+-3.7 | -11.6+-3.9 | - |
| D2_dW8 N1000 | -20.6+-1.1 | -13.8+-1.3 | -10.4+-1.4 | -7.0+-1.2 | -4.5+-0.9 | -3.0+-1.8 | -4.9+-3.2 | -7.7+-7.2 |
| D3_dW6.5 N1000 | -19.4+-1.4 | -13.5+-1.8 | -10.8+-2.1 | -7.4+-2.5 | -4.1+-3.2 | -3.2+-4.7 | -4.1+-7.4 | - |
| D3_dW7 N1000 | -21.8+-1.3 | -14.4+-1.6 | -10.5+-1.8 | -6.7+-2.2 | -5.1+-2.8 | -5.8+-3.6 | -6.9+-4.2 | -10.8+-8.1 |
| D3_dW8 N1000 | -21.9+-1.6 | -14.8+-2.0 | -11.5+-2.3 | -8.5+-2.7 | -7.5+-3.5 | -8.6+-5.2 | -14.9+-5.1 | - |
| D4_dW6.5 N1000 | -22.1+-1.8 | -14.6+-2.2 | -10.8+-2.5 | -6.7+-2.9 | -2.9+-3.3 | -2.4+-4.0 | -5.3+-5.0 | -3.9+-8.2 |
| D4_dW7 N1000 | -19.7+-1.7 | -13.4+-2.0 | -10.1+-2.1 | -7.1+-2.2 | -4.5+-2.7 | -4.3+-3.6 | -4.9+-4.9 | -9.2+-5.7 |
| D4_dW8 N1000 | -18.3+-0.8 | -12.2+-0.8 | -9.3+-0.7 | -6.9+-0.6 | -5.0+-0.9 | -5.4+-1.4 | -7.2+-3.6 | -12.3+-6.6 |

## Barrier-9 predictions (recorded 2027-01-02, evaluated as recorded)

* P1: at 10 t_cut the eta tail change at barrier 9, averaged over the three families, is at most +3 %.
  Pending (D2_dW9 not finished).
* P2: with phase 1 complete, I(6.5) / mean(I(7), I(8), I(9)) - 1 at t = 1000, pooled over the families, is positive.
  Pending (D2 not finished).

