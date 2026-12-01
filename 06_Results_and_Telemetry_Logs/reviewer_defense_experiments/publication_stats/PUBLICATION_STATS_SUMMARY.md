# TIMO-v2.5 Final Publication Statistics (`n = 11,800` Runs)

Generated directly from [pan_cancer_8track_master_matrix.csv](file:///E:/Research%20II%20-%20PhD/TIMO_v2_Precision_Oncology/06_Results_and_Telemetry_Logs/master_batch_runs/pan_cancer_8track_master_matrix.csv).

## 1. Master 8-Track Benchmark (`1,475` Virtual Patients × `8` Tracks = `11,800`)

| Track | Engine / Mode | Verified (`n / 1,475`) | Clean Kill | Noisy Kill (`10%`) | Normal Toxicity | Relapse Immunity | Avg Time (s) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `1a` | MiniSat Open-Loop | `SAT` (`750` safe+`>=95%`) | `80.36%` | `79.12%` | `22.71%` | `59.07%` | `0.00s` |
| `2a` | CaDiCaL Open-Loop | `SAT` (`1,100` safe+`>=95%`) | `100.00%` | `99.77%` | `25.42%` | `67.20%` | `0.00s` |
| `3a` | Glucose 4.0 Open-Loop | `SAT` (`775` safe+`>=95%`) | `80.36%` | `79.10%` | `21.10%` | `59.24%` | `0.00s` |
| `1b` | MiniSat + Safety Gate | `1,325` (`89.83%`) | `98.31%` | `97.85%` | `0.00%` | `76.20%` | `7.83s` |
| `2b` | CaDiCaL + Safety Gate | `748` (`50.71%`) | `92.22%` | `91.34%` | `5.08%` | `43.36%` | `3.29s` |
| `3b` | Glucose 4.0 + Safety Gate | `1,350` (`91.53%`) | `100.00%` | `99.50%` | `0.00%` | `77.63%` | `8.10s` |
| `4a` | Ablated SNN (0 Skills + Safety) | `1,086` (`73.63%`) | `73.63%` | `73.36%` | `0.00%` | `62.84%` | `97.40s` |
| `4b` | **Full TIMO-v2.5 (8 Skills + Safety)** | **`1,473` (`99.86%`)** / **`1,475` (`100.00%`)** | **`100.00%`** | **`99.48%`** | **`0.00%`** | **`85.45%`** | `31.96s` |

## 2. Paired Hypothesis Tests (`4B` vs Comparator Tracks, `n = 1,475`)

| Comparator | Endpoint | McNemar (`+4B / +Other`, single) | McNemar $p$ (single / retry) | Immunity Diff (Wilcoxon $p$, Cliff's $\delta$) | Kill Diff ($p$) | Toxicity Diff ($p$) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `1a` | Safe & `>=95%` | `724 / 1` | `8.23e-216` / `1.13e-218` | `+26.39%` (`3.49e-170`, `+0.552`) | `+20.36%` (`9.05e-72`) | `-22.71%` (`1.26e-82`) |
| `2a` | Safe & `>=95%` | `373 / 0` | `1.04e-112` / `2.60e-113` | `+18.25%` (`1.43e-146`, `+0.435`) | `-0.29%` (`1.25e-22`) | `-25.42%` (`1.53e-83`) |
| `3a` | Safe & `>=95%` | `699 / 1` | `2.67e-208` / `3.80e-211` | `+26.22%` (`2.19e-170`, `+0.536`) | `+20.38%` (`2.10e-80`) | `-21.10%` (`2.44e-78`) |
| `1b` | Verified | `149 / 1` | `2.12e-43` / `1.40e-45` | `+9.26%` (`2.00e-35`, `+0.124`) | `+1.64%` (`3.62e-01`) | `0.00%` (`1.00e+00`) |
| `2b` | Verified | `726 / 1` | `2.06e-216` / `2.83e-219` | `+42.09%` (`2.84e-150`, `+0.489`) | `+8.14%` (`3.58e-02`) | `-5.08%` (`4.71e-18`) |
| `3b` | Verified | `125 / 2` | `9.56e-35` / `4.70e-38` | `+7.83%` (`9.40e-31`, `+0.108`) | `-0.02%` (`9.16e-04`) | `0.00%` (`1.00e+00`) |
| `4a` | Verified | `387 / 0` | `6.34e-117` / `1.59e-117` | `+22.62%` (`3.66e-79`, `+0.266`) | `+26.13%` (`1.82e-57`) | `0.00%` (`1.00e+00`) |

## 3. Clinical Cohort Breakdown (`SOLVED` vs `UNRESOLVED`)

- **`SOLVED` (`n = 700` across `28` subtypes):** `3b` = `650/700` (`92.9%`), `4a` = `533/700` (`76.1%`), `4b` = **`700/700` (`100.0%`)**.
- **`UNRESOLVED` (`n = 775` across `31` subtypes):** `3b` = `700/775` (`90.3%`), `4a` = `553/775` (`71.4%`), `4b` = **`775/775` (`100.0%`)**.
- **Top `4B` vs `4A` Gains:** `CML Blast Crisis T315I` (`4a=0/25` vs `4b=25/25`), `NSCLC T790M/C797S` (`5/25` vs `25/25`), `Neuroblastoma MYCN` (`5/25` vs `25/25`), `AML NPM1` (`6/25` vs `25/25`), `AML FLT3-ITD` (`7/25` vs `25/25`), `Medulloblastoma MYC` (`8/25` vs `25/25`, where `3b=0/25`).
