# Erdős Problem #10 — Dual-Verified Exact Census of $A(n)$ to $10^{11}$

**Partial finite computational result.** Let $A(n)$ be the least integer $k \ge 0$ such that $n = p + 2^{a_1} + \dots + 2^{a_k}$ for a prime $p$ and integers $a_i \ge 0$ (repetitions allowed). Erdős Problem #10 asks whether $A(n)$ is bounded by an absolute constant for all sufficiently large $n$.

This repository provides a dual-verified exact census of $A(n)$ through **$N = 10^{11}$** — extending `davidbp87-droid/erdos-10-prime-powers-census-1e10` (Dec 2026) by **10×** — with full dual-engine agreement across all $99,999,999,999$ integers $2 \le n \le 10^{11}$. Erdős Problem #10 remains open; no asymptotic claim is made. **Prior-work note:** the four-power bound ($A(n) \le 4$) itself has already been reported further by another route, so this repository does not present the four-power bound as a new frontier.

## Exact Distribution of $A(n)$ for $2 \le n \le 10^{11}$

| $A(n)$ | Count in $[2, 10^{10}]$ (baseline match) | **Count in $[2, 10^{11}]$ (dual-engine census)** | Share in $[2, 10^{11}]$ |
|---:|---:|---:|---:|
| `0` | `455,052,511` | **`4,118,054,813`** | `4.118%` |
| `1` | `4,596,256,045` | **`45,791,696,965`** | `45.792%` |
| `2` | `4,544,947,472` | **`45,881,945,150`** | `45.882%` |
| `3` | `403,743,956` | **`4,208,303,034`** | `4.208%` |
| `4` | `15` | **`37`** | `3.7 × 10⁻¹⁰` |
| `≥ 5` | `0` | **`0`** | `0` |
| **Total** | `9,999,999,999` | **`99,999,999,999`** | `100%` |

## Key Findings through $10^{11}$
- **Every integer $2 \le n \le 10^{11}$ is a prime plus at most 4 powers of 2** ($A(n) \le 4$). Note that the four-power bound itself has already been reported further by another route; it is recorded here as part of the full exact distribution census rather than claimed as a new frontier.
- **Every odd integer $3 \le n \le 10^{11}$ is a prime plus at most 3 powers of 2** ($A(n) \le 3$), matching the Granville–Soundararajan conjecture across the entire $10^{11}$ census range.
- **Exact complete list of all 37 integers $n \le 10^{11}$ requiring 4 powers of 2** (15 prior $\le 10^{10}$ reproduced identically + 22 additional exceptions in $(10^{10}, 10^{11}]$, matching an independently derived list; all 37 are even and satisfy $n \equiv 6 \pmod{10}$):
  - $\le 10^{10}$ (15, prior): `1117175146, 2544265306, 3147056236, 3366991696, 3472109836, 3621922846, 3861518806, 4447794916, 4848148486, 5415281746, 5693877406, 7525056376, 7602256606, 9055691836, 9217432216`
  - $(10^{10}, 10^{11}]$ (22 in $(10^{10}, 10^{11}]$): `13431856996, 16819230076, 19373391166, 21468020836, 24358769686, 27002844796, 30252463306, 33359739796, 42671808886, 45204797836, 48366992656, 50130539506, 52925345116, 56018466046, 56912625586, 57923961706, 64334202196, 68009929276, 77996807926, 80513745136, 89636086066, 96922398436`
  - Explicit verified 4-power witnesses `n = p + 2^0 + 2^a + 2^b + 2^c` for all 37 are stored in `results.json`.

## Dual Independent Verification
Two completely independent C++20 engines ran over both $10^{10}$ and $10^{11}$ and agreed on every count and every exception:
- `engine_a.cpp`: Wheel-30 prime bitset (`3.33 GB`), using the elementary parity identity $A_{\text{odd } p}(2k) = A_{\text{odd } p}(2k-1) + 1$ with exact $p=2$ ($\text{popcount}(n-2)$) correction (`6.08s` at $10^{10}$, `91.92s` at $10^{11}$).
- `engine_b.cpp`: Wheel-6 prime bitset (`4.17 GB`), directly computing $B_0, B_1, B_2, B_3$ over **all** integers (both even and odd explicitly, zero parity assumption) across 4 reverse dynamically-scheduled chunks (`12.28s` at $10^{10}$, `153.09s` at $10^{11}$).

## Reproduce & Verify
Fast deterministic verification (Python 3.9+ stdlib only, `< 1s` — exhaustively proves $A(n) = 4$ for all 37 exceptions via deterministic 64-bit Miller-Rabin, recomputes exact BFS to `200,000`, and checks planted faults):
```sh
python3 verify.py
python3 verify.py --self-test
```

Full C++20 dual-engine recomputation to $10^{11}$ (`~4 min` total on 2 cores, `< 5 GB` RAM):
```sh
g++ -O3 -march=native -pthread -std=c++20 engine_a.cpp -o engine_a && ./engine_a 100000000000
g++ -O3 -march=native -pthread -std=c++20 engine_b.cpp -o engine_b && ./engine_b 100000000000
```

## Acknowledgments
Builds on and validates against the July 2026 working report (`erdosproblemaday.com/report/10`) and David Balsa's $10^{10}$ census (`davidbp87-droid/erdos-10-prime-powers-census-1e10`, Dec 2026). As noted in Erdős Problem a Day review feedback, the 37 exceptions match a separately derived list, and the four-power bound itself has already been reported further by another route.
