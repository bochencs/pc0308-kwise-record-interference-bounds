# PC-000308 — Sharp Operational Interference Ceilings and Asymptotic Polynomial Rates Under $k$-Wise Independent Redundant Binary Records

How much interference can remain visible when an observer loses access to calibrated binary records? `PROOF.md` maximizes the trace distance between a coherent superposition and its branch mixture, divided by the geometric mean of the branch probabilities.

- **Aggregate calibration:** Eq. (2) uses adjacent squared score nodes. For four records the sharp value $4/5$ is strictly smaller than the unrestricted mean/variance ceiling $\sqrt{17}/5$.
- **Product marginals through fixed order $k$:** Eq. (3) gives the sharp coefficient of $n^{-\lfloor k/2\rfloor/2}$. At bias $1/2$ the maximum is asymptotic to $\sqrt{3/n}$ for $k=2$ and $1/\sqrt n$ for $k=3$. Full conditional independence instead gives $(\sqrt{3}/2)^n$.

## Offline reproduction

Run from this directory with the dependencies installed in the active Python environment. Tested with Python 3.13.13, SymPy 1.14.0, NumPy 2.5.5, SciPy 1.18.1, CVXPY 1.9.4 and Clarabel 0.11.1.

```sh
python3 -I certify_measurement.py
shasum -a 256 -c SHA256SUMS
```

The script regenerates `results/certificate.json` with sorted keys and prints `ALL CHECKS PASSED`. The manifest covers the other six files. `AI_TRAJECTORY.md` records preparation times. License: Apache-2.0.

## Reading the certificate

- `quantum`: full density matrices for three and four records, with unequal priors and a complex relative phase. Both flag constructions attain the predicted distance. The checks include the copied environment density, swap norm and expectations.
- `exact`: rational four-record primal law, dual majorant and reduced spectrum. `socp`: 127 feasible signed-score optimizations and 40 infeasibility tests over six sizes. The numerical acceptance threshold is absolute objective error below $10^{-6}$; solver statuses are recorded separately.
- `sparse`: 12 rational count laws at $b=1/2$, $k=2,3,4,5$, with positivity and falling-factorial identities checked exactly.
- `hermite`: 90 Gauss–Hermite constructions, one for each combination of five orders, three biases and six cases. Rational root and weight intervals certify count rounding and positive corrected masses. The correction uses normalized falling factorials; every residual through degree $k$, including mass, vanishes coefficientwise in the formal starting weights.

Ratios divide the attained affinity by $2\sqrt{C_k}n^{-\lfloor k/2\rfloor/2}$. Each row follows `cases` in order. For $\delta=1/2$ at $n=10^8,10^{10},10^{12}$, `fixed_delta_max_errors` measures deviation from $\sqrt\delta$. At $(n,\delta)=(10^{20},0.5),(10^{32},0.99),(10^{48},0.9999)$ the numerical ratios are 0.7071067812, 0.9949874371 and 0.9999499987 for all 15 order–bias pairs.
