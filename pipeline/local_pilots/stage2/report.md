# Stage 2 report: kinetics and pilots

Generated 2026-12-16T20:18:14, commit `c2442ce001cda2c44851c24bae1ba7bf37301008`.

## All committed events (barrier crossings, including collision complexes)

| model | ρ | N | reps | k_f (±95%) | k_b (±95%) | k_f/k_f,TST | K_kin/K_eq | τ_chem (ACF) | events f/d |
|---|---|---|---|---|---|---|---|---|---|
| D3_dW7 | 0.01 | 1000 | 2 | 0.00644 ± 0.00095 | 0.00237 ± 0.00036 | 1.058 | 1.029 | 116 | 175/171 |
| D3_dW9 | 0.01 | 1000 | 2 | 0.000399 ± 0.00024 | 0.00021 ± 0.00011 | 0.482 | 0.811 | 181 | 11/13 |

## Stable bonds (lag-filtered rates at the plateau lag; pooled Poisson errors)

| model | ρ | lag | k_f (rel. err) | k_b (rel. err) | stabilised fraction | K_kin/K_eq | τ_chem | lifetime | events f/d | class |
|---|---|---|---|---|---|---|---|---|---|---|
| D3_dW7 | 0.01 | 20 | 0.000634 (0.24) | 0.000196 (0.27) | 0.098 | 1.231 | 4546 | 5107 | 17/14 | marginal |
| D3_dW9 | 0.01 | none | – | – | – | – | – | – | – | rare-events |

### Lag dependence (pooled)

* D3_dW7 ρ 0.01: L=0: k_f 0.00644 (175), k_b 0.00237 (171); L=0.5: k_f 0.00324 (88), k_b 0.00117 (84); L=1: k_f 0.00195 (53), k_b 0.000681 (49); L=2: k_f 0.00136 (37), k_b 0.000459 (33); L=5: k_f 0.00096 (26), k_b 0.000306 (22); L=10: k_f 0.000741 (20), k_b 0.000223 (16); L=20: k_f 0.000634 (17), k_b 0.000196 (14); L=50: k_f 0.000609 (16), k_b 0.000183 (13); L=100: k_f 0.000513 (13), k_b 0.000171 (12)
* D3_dW9 ρ 0.01: L=0: k_f 0.000399 (11), k_b 0.00021 (13); L=0.5: k_f 7.26e-05 (2), k_b 6.45e-05 (4); L=1: k_f 0 (0), k_b 3.23e-05 (2); L=2: k_f 0 (0), k_b 3.23e-05 (2); L=5: k_f 0 (0), k_b 3.23e-05 (2); L=10: k_f 0 (0), k_b 3.23e-05 (2); L=20: k_f 0 (0), k_b 3.23e-05 (2); L=50: k_f 0 (0), k_b 3.23e-05 (2); L=100: k_f 0 (0), k_b 3.23e-05 (2)
