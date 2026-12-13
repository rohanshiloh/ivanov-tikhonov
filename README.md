# Function Regularization — Tikhonov and Ivanov in q/kdb+

**Read the paper:** [rohanshiloh.github.io/ivanov-tikhonov](https://rohanshiloh.github.io/ivanov-tikhonov/) · source: [`index.html`](index.html)

One ill-posed regression, two dials. Tikhonov sets a *price* on the size of the weights; Ivanov sets a *budget*. For least squares they trace out the same answers, with the Lagrange multiplier as the exchange rate. On a stream they don't: a fixed price fades as fills arrive, a fixed budget holds.

| File | What it is |
|---|---|
| `index.html` | The paper |
| `reg.q` | Moments, Tikhonov (ridge), Ivanov, Morozov, GCV, lasso and elastic net, a per-sym subscriber, generalised Tikhonov, forgetting, and lab data for impact, alpha, betas, yield curves and hedging |
| `dump.q` | Forty tests: `q dump.q` |
| `mirror.py` | `reg.q` in NumPy; every number in the paper comes from it |
| `libcheck.py` | Tikhonov, lasso and elastic net against scikit-learn, Ivanov and Morozov against `cvxpy`: `pip install scikit-learn cvxpy` |

```sh
cd ~/Code/ivanov-tikhonov
q dump.q
```

Pure q, kdb+ 4.0+ or KDB-X, no libraries.

---

rohanshiloh@outlook.com
