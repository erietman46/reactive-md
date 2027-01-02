# Green-Kubo cutoff check (Stage 3, read-only)

Generated 2027-01-02T10:32:50, commit `dc0a550920a384ad1c4983d8f69352f567b75a4d`. One procedure for every finished state; the frozen estimator (state-specific plateau cutoff t_cut) is unchanged. Changes are replica-paired (I(t) - I(t_cut) per replica), standard errors from the replica scatter.

## eta: change of the running integral beyond the cutoff

| state | reps | t_cut | I(t_cut) | 2 t_cut | 5 t_cut | 10 t_cut | 20 t_cut | frozen test |
|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 N1000 | 8 | 108 | 0.1151 +- 0.0018 | -0.1 % (z -0.1) | +3.8 % (z +1.4) | +7.3 % (z +2.6) | +6.3 % (z +1.2) | +7.3 % z +2.6 FLAG |
| D2_dW7 N1000 | 8 | 148 | 0.121 +- 0.0014 | +1.7 % (z +1.2) | -3.6 % (z -2.0) | -2.7 % (z -0.5) | +1.8 % (z +0.3) | -2.7 % z -0.5 |
| D2_dW8 N1000 | 8 | 143 | 0.122 +- 0.0022 | +0.4 % (z +0.4) | +0.9 % (z +0.3) | +4.6 % (z +1.0) | +4.1 % (z +0.6) | +4.6 % z +1.0 |

Pooled over 3 states at 5 t_cut: mean relative change +0.36 +- 1.44 % (inverse-variance -0.80 +- 1.32 %); |z| > 2.576 in 0 (about 0.03 expected by chance).

Pooled over 3 states at 10 t_cut: mean relative change +3.07 +- 2.40 % (inverse-variance +4.80 +- 2.13 %); |z| > 2.576 in 1 (about 0.03 expected by chance).

### eta: per-replica changes at 10 t_cut and leave-one-out z

* D2_dW6.5 N1000: per replica (% of I(t_cut)) [-0.1, +11.9, +16.8, +6.3, +15.2, -3.8, -0.2, +12.3]; z without each replica [+2.8, +2.1, +2.1, +2.3, +2.1, +3.4, +2.8, +2.1]
* D2_dW7 N1000: per replica (% of I(t_cut)) [+2.2, +11.5, -9.8, +15.0, -26.5, +5.1, -4.3, -14.5]; z without each replica [-0.6, -0.9, -0.3, -1.1, +0.2, -0.7, -0.4, -0.2]
* D2_dW8 N1000: per replica (% of I(t_cut)) [+1.5, +2.1, -17.7, +1.7, +8.9, +8.1, +4.2, +28.0]; z without each replica [+1.0, +1.0, +2.2, +1.0, +0.8, +0.8, +0.9, +0.4]

### eta: difference from barrier 6.5 at common cutoffs (N = 1000)

| family | barrier | t=50 | t=75 | t=100 | t=150 | t=200 | t=300 | t=500 | t=750 | t=1000 | t=1500 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D2 | 7 | +1.0+-1.1 | +2.2+-1.5 | +3.4+-1.9 | +5.0+-2.3 | +6.2+-2.4 | +6.9+-3.5 | +2.5+-3.8 | -5.5+-3.6 | -8.4+-3.8 | -1.2+-6.2 |
| D2 | 8 | +2.3+-1.4 | +3.2+-1.8 | +4.1+-2.2 | +5.9+-2.8 | +6.6+-3.0 | +6.5+-3.7 | +6.0+-4.4 | -0.1+-4.8 | -0.0+-5.5 | +7.1+-6.5 |

### eta: grouped (barrier 6.5 against 7 and 8)

| m x t_cut | all states | positive | barrier 6.5 | barriers 7, 8 | z of the difference |
|---|---|---|---|---|---|
| 5 | -0.80 +- 1.32 % | 2/3 | +3.76 +- 2.59 % | -2.40 +- 1.54 % | +2.04 |
| 10 | +4.80 +- 2.13 % | 2/3 | +7.29 +- 2.79 % | +1.34 +- 3.29 % | +1.38 |
| 20 | +4.33 +- 3.38 % | 3/3 | +6.31 +- 5.08 % | +2.75 +- 4.52 % | +0.52 |

I(6.5) / mean(I(7), I(8)) - 1 at common cutoffs:

| t | D2 | D3 | D4 | pooled |
|---|---|---|---|---|
| 50 | -1.6 +- 1.1 | - | - | -1.63 +- 1.07 (z -1.5) |
| 75 | -2.6 +- 1.4 | - | - | -2.60 +- 1.36 (z -1.9) |
| 100 | -3.6 +- 1.7 | - | - | -3.61 +- 1.68 (z -2.1) |
| 150 | -5.2 +- 2.0 | - | - | -5.16 +- 2.03 (z -2.5) |
| 200 | -6.0 +- 2.1 | - | - | -6.04 +- 2.13 (z -2.8) |
| 300 | -6.3 +- 2.9 | - | - | -6.30 +- 2.89 (z -2.2) |
| 500 | -4.1 +- 3.2 | - | - | -4.06 +- 3.24 (z -1.3) |
| 750 | +2.9 +- 3.8 | - | - | +2.91 +- 3.83 (z +0.8) |
| 1000 | +4.4 +- 4.2 | - | - | +4.37 +- 4.20 (z +1.0) |
| 1500 | -2.9 +- 4.8 | - | - | -2.86 +- 4.75 (z -0.6) |
| 2000 | -0.0 +- 7.2 | - | - | -0.04 +- 7.24 (z -0.0) |
| 3000 | -2.3 +- 10.1 | - | - | -2.27 +- 10.14 (z -0.2) |
| 5000 | -5.6 +- 14.1 | - | - | -5.62 +- 14.13 (z -0.4) |

Relative standard error of I at the state's cutoff and at common cutoffs 300 and 1000: D2_dW6.5 N1000 1.6 / 2.8 / 2.9 %; D2_dW7 N1000 1.2 / 1.7 / 3.0 %; D2_dW8 N1000 1.8 / 2.2 / 4.7 %.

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
* Stored series: spacing 0.1, 420000-420000 rows, 0 non-uniform steps. Increments of G against the trapezoid of the stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the Rust test): largest 56.7 robust SD.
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
* Stored series: spacing 0.1, 520000-520000 rows, 0 non-uniform steps. Increments of G against the trapezoid of the stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the Rust test): largest 40.2 robust SD.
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
* Stored series: spacing 0.1, 750000-1420000 rows, 0 non-uniform steps. Increments of G against the trapezoid of the stored values (heavy-tailed: stress spikes between stored rows; restarts are bit-exact by the Rust test): largest 50.8 robust SD.
* Sampling, slope 143.36-430.08: SE from replicas 0.0026, from 4 blocks per replica 0.0018; second minus first half +2.4 % (z +0.9).
* Sampling, slope 300-1000: SE from replicas 0.0044, from 4 blocks per replica 0.0033; second minus first half -2.4 % (z -0.4).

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


## lambda: change of the running integral beyond the cutoff

| state | reps | t_cut | I(t_cut) | 2 t_cut | 5 t_cut | 10 t_cut | 20 t_cut | frozen test |
|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 N1000 | 8 | 159 | 0.6206 +- 0.0087 | +2.3 % (z +1.2) | +4.0 % (z +1.0) | +12.7 % (z +1.4) | +17.6 % (z +1.4) | +12.7 % z +1.4 |
| D2_dW7 N1000 | 8 | 184 | 0.5953 +- 0.018 | -1.7 % (z -0.8) | -4.9 % (z -1.3) | -3.2 % (z -0.5) | -5.8 % (z -0.8) | -3.2 % z -0.5 |
| D2_dW8 N1000 | 8 | 154 | 0.6043 +- 0.0087 | +0.6 % (z +0.7) | +0.5 % (z +0.1) | +1.9 % (z +0.4) | -1.9 % (z -0.3) | +1.9 % z +0.4 |

Pooled over 3 states at 5 t_cut: mean relative change -0.15 +- 2.32 % (inverse-variance -0.54 +- 2.31 %); |z| > 2.576 in 0 (about 0.03 expected by chance).

Pooled over 3 states at 10 t_cut: mean relative change +3.78 +- 3.91 % (inverse-variance +1.80 +- 3.53 %); |z| > 2.576 in 0 (about 0.03 expected by chance).

### lambda: per-replica changes at 10 t_cut and leave-one-out z

* D2_dW6.5 N1000: per replica (% of I(t_cut)) [-6.9, -6.3, +59.3, +1.1, +21.4, +8.8, +36.0, -12.1]; z without each replica [+1.6, +1.6, +0.9, +1.4, +1.1, +1.3, +1.0, +1.7]
* D2_dW7 N1000: per replica (% of I(t_cut)) [-21.0, +22.4, -25.9, -12.1, +4.1, -9.3, +11.0, +5.4]; z without each replica [-0.1, -1.3, +0.0, -0.3, -0.6, -0.3, -0.8, -0.7]
* D2_dW8 N1000: per replica (% of I(t_cut)) [+5.6, +3.1, -10.1, -4.2, +28.5, +7.2, -21.1, +5.9]; z without each replica [+0.2, +0.3, +0.6, +0.5, -0.5, +0.2, +1.1, +0.2]

### lambda: difference from barrier 6.5 at common cutoffs (N = 1000)

| family | barrier | t=50 | t=75 | t=100 | t=150 | t=200 | t=300 | t=500 | t=750 | t=1000 | t=1500 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| D2 | 7 | -2.4+-1.8 | -3.5+-2.2 | -4.2+-2.6 | -4.8+-3.0 | -4.9+-3.4 | -5.9+-4.6 | -8.9+-4.5 | -11.5+-5.5 | -12.8+-7.1 | -15.2+-9.0 |
| D2 | 8 | +1.0+-1.7 | +0.4+-1.8 | -0.2+-2.0 | -2.3+-2.0 | -3.3+-2.2 | -4.1+-2.8 | -2.5+-2.8 | -5.9+-4.8 | -5.8+-6.8 | -11.0+-8.7 |

### lambda: grouped (barrier 6.5 against 7 and 8)

| m x t_cut | all states | positive | barrier 6.5 | barriers 7, 8 | z of the difference |
|---|---|---|---|---|---|
| 5 | -0.54 +- 2.31 % | 2/3 | +3.97 +- 4.15 % | -2.55 +- 2.78 % | +1.31 |
| 10 | +1.80 +- 3.53 % | 2/3 | +12.66 +- 8.76 % | -0.32 +- 3.86 % | +1.36 |
| 20 | -0.93 +- 4.61 % | 1/3 | +17.65 +- 12.41 % | -3.90 +- 4.97 % | +1.61 |

I(6.5) / mean(I(7), I(8)) - 1 at common cutoffs:

| t | D2 | D3 | D4 | pooled |
|---|---|---|---|---|
| 50 | +0.7 +- 1.5 | - | - | +0.69 +- 1.48 (z +0.5) |
| 75 | +1.6 +- 1.7 | - | - | +1.59 +- 1.69 (z +0.9) |
| 100 | +2.2 +- 1.9 | - | - | +2.24 +- 1.93 (z +1.2) |
| 150 | +3.6 +- 2.2 | - | - | +3.64 +- 2.20 (z +1.7) |
| 200 | +4.3 +- 2.6 | - | - | +4.29 +- 2.55 (z +1.7) |
| 300 | +5.3 +- 3.5 | - | - | +5.25 +- 3.52 (z +1.5) |
| 500 | +6.0 +- 3.5 | - | - | +6.02 +- 3.54 (z +1.7) |
| 750 | +9.5 +- 5.3 | - | - | +9.52 +- 5.34 (z +1.8) |
| 1000 | +10.3 +- 7.5 | - | - | +10.28 +- 7.53 (z +1.4) |
| 1500 | +15.1 +- 10.9 | - | - | +15.08 +- 10.89 (z +1.4) |
| 2000 | +20.1 +- 13.3 | - | - | +20.11 +- 13.31 (z +1.5) |
| 3000 | +28.1 +- 14.2 | - | - | +28.13 +- 14.24 (z +2.0) |
| 5000 | +34.3 +- 19.8 | - | - | +34.35 +- 19.75 (z +1.7) |

Relative standard error of I at the state's cutoff and at common cutoffs 300 and 1000: D2_dW6.5 N1000 1.4 / 2.5 / 5.9 %; D2_dW7 N1000 3.1 / 4.1 / 5.6 %; D2_dW8 N1000 1.4 / 1.5 / 4.2 %.

### lambda: Einstein-Helfand estimate (no cutoff choice) relative to I(t_cut)

| state | 1 t_cut | 1.5 t_cut | 2 t_cut | 3 t_cut | 5 t_cut | 10 t_cut | 20 t_cut | 50 t_cut |
|---|---|---|---|---|---|---|---|---|
| D2_dW6.5 N1000 | -22.1+-0.9 | -14.8+-1.1 | -11.1+-1.4 | -7.4+-1.7 | -4.8+-2.2 | -2.1+-4.5 | -0.8+-6.1 | - |
| D2_dW7 N1000 | -18.7+-1.7 | -12.6+-2.1 | -9.9+-2.6 | -8.1+-3.0 | -7.6+-3.2 | -7.9+-3.7 | -11.6+-3.9 | - |
| D2_dW8 N1000 | -20.6+-1.1 | -13.8+-1.3 | -10.4+-1.4 | -7.0+-1.2 | -4.5+-0.9 | -3.0+-1.8 | -4.9+-3.2 | -7.7+-7.2 |

## Barrier-9 predictions (recorded 2027-01-02, evaluated as recorded)

* P1: at 10 t_cut the eta tail change at barrier 9, averaged over the three families, is at most +3 %.
  Pending (D2_dW9 not finished).
* P2: with phase 1 complete, I(6.5) / mean(I(7), I(8), I(9)) - 1 at t = 1000, pooled over the families, is positive.
  Pending (D2 not finished).

