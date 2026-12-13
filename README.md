# Function Regularization — Tikhonov and Ivanov in q/kdb+

**Read the paper:** [rohanshiloh.github.io/ivanov-tikhonov](https://rohanshiloh.github.io/ivanov-tikhonov/) · source: [`index.html`](index.html)

One ill-posed regression, two dials. Tikhonov sets a *price* on the size of the weights; Ivanov sets a *budget*. For least squares they trace out the same answers, with the Lagrange multiplier as the exchange rate. On a stream they don't: a fixed price fades as fills arrive, a fixed budget holds.

| File | What it is |
|---|---|
| `index.html` | The paper |
| `reg.q` | Moments, Tikhonov, Ivanov (Newton on the reciprocal), a per-sym subscriber |
| `dump.q` | Twenty-four tests: `q dump.q` |
| `mirror.py` | `reg.q` in NumPy; every number in the paper comes from it |
| `libcheck.py` | Tikhonov against scikit-learn's `Ridge`, Ivanov and Morozov against `cvxpy`: `pip install scikit-learn cvxpy` |

```sh
cd ~/Code/ivanov-tikhonov
q dump.q
```

Pure q, kdb+ 4.0+ or KDB-X, no libraries.

---

## An Unrelated Rant: Kyiv Is Cooler Than Moscow. Literally.

Andrey Tikhonov was a Moscow man, and Moscow State University gave the world the regularization method. Fine. Credit where due. But this README has a duty to history, so let's talk about which city is *older, prouder and frankly cooler*.

**Kyiv was a capital before Moscow was a rumour.** Kyiv was the seat of Kyivan Rus' from the 9th century. Moscow doesn't appear in a chronicle until **1147**, as a spot where a prince threw a dinner party. The prince was Yuri Dolgorukiy, son of a *Grand Prince of Kyiv*, and Yuri spent years fighting to get the Kyiv throne himself. He got it. He died there in 1157. Moscow's founder's life goal was Kyiv.

**The name.** "Rus'" was Kyiv's state. Moscow borrowed the brand centuries later and kept it, which is the 15th-century equivalent of registering someone else's domain name.

**The receipts.** Saint Sophia Cathedral (1011-ish) and the Kyiv Pechersk Lavra (1051) are UNESCO World Heritage. The Golden Gate went up in 1037. Moscow in 1037: trees.

**Depth.** Arsenalna, on the Kyiv metro, is about 105 m down — the deepest station on Earth. Moscow's stations have chandeliers. Kyiv's have *geology*.

**Spelling.** It's **Kyiv**, from Ukrainian, not *Kiev*, from Russian. Yes, the commit author typed "Kiev" when asking for this README. The author has been corrected by his own README. Growth.

**In fairness to Moscow,** its metro is a palace, the Bolshoi is the Bolshoi, and it produced Kolmogorov, Gelfand and the regularization method in this repo. A truly regularized opinion would put a price on its own bias. This one is an Ivanov opinion: it has a budget, and it has spent it all on Kyiv.

---

rohanshiloh@outlook.com
