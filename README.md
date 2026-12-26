# PC-141 · YM-C6: $\beta_W^{-1/4}$ Plaquette Mass Upper Bound, $O(\beta_W^{-1})$ One-Plaquette Remainder, and $\beta_W^{2/7}$ Smeared-Shell Maxwell Law

**Partial result** for **Physics Commons `PC-141` (Yang–Mills existence and mass gap), block `YM-C6`** (*4D $SU(2)$ plaquette correlation length at weak coupling*).

## Main Results

For any direct subsequential local weak limit of 4D isotropic pure defining-action $SU(2)$ Wilson measures on periodic rectangular boxes (all four periods diverging at fixed $\beta = \beta_W = 2b$), or almost any $\mathbb{Z}^4$-translation-ergodic component thereof, let $C_b(t) = \operatorname{Cov}(P_{p_0}, P_{p_t}) = \int_{[0,\infty]} e^{-tE}\,d\rho_\beta(E)$ be the connected time covariance of a fixed spatial $12$-plaquette, $D = 3/(2\pi^4)$, $N = \lfloor \beta_W^{1/4} \rfloor$, and $N_2 = \lfloor \beta_W^{2/7} \rfloor$:

1. **Theorem 1 ($\theta = 1/4$, single spatial plaquette — unconditional & self-contained):**
   - Uniform moving-window law: $|t^8 \beta_W^2 C_b(t) - \frac{3}{2\pi^4}| \le C[t^{-2} + (t/N)^2]$ for all $64 \le t \le N = \lfloor \beta_W^{1/4} \rfloor$.
   - Moving spectral windows: $n^8 \beta_W^2 \rho_\beta([u/n, v/n]) \to \frac{3}{2\pi^4}\frac{v^8 - u^8}{8!}$ for $n = o(\beta_W^{1/4})$, with uniform positive two-sided bounds for $n \ge n_0(u, v)$ and $\beta_W \ge B(u, v) n^4$.
   - Plaquette mass upper bound: $0 \le m_P(b) = -\lim_{t\to\infty} t^{-1}\log C_b(t) \le C \beta_W^{-1/4}$ (with strictly positive finite-energy spectral mass, so $C_b(t) > 0$ for all $t \ge 0$).
   - One-plaquette expectation: $\beta_W \mathbb{E}(1 - P_p) = \frac{3}{4} + O(\beta_W^{-1})$ (matching the exact $O(\beta_W^{-1})$ two-loop order).

2. **Theorem 2 ($\theta = 2/7$, smeared-shell extension):**
   - For all $8 \le L \le N_2 = \lfloor \beta_W^{2/7} \rfloor$ and every fixed even $p \ge 2$: $\|H_0^A(L)\|_p + \|H_0^B(L)\|_p \le C_p L^{-2}$ and $\|H_0^B(L) - H_0^A(L)\|_p \le C_p L^{-2}$.
   - For $N_2/16 \le t \le N_2/2$ with $L = \lfloor t/8 \rfloor$: $\big|\frac{t^8}{4}\operatorname{Cov}(|H_0^B(L)|^2, |H_{te_0}^B(L)|^2) - \frac{3}{2\pi^4}\big| \le C[t^{-2} + (t/N_2)^2]$.

3. **Proposition 0 (exact subleading axial Maxwell coefficient):**
   - $K(t) = \frac{1}{\pi^2 t^4}(1 + \frac{5}{t^2} + O(t^{-4}))$, hence $\lim_{\beta_W \to \infty} \beta_W^2 C_b(t) = \frac{3}{2\pi^4 t^8}(1 + \frac{10}{t^2} + O(t^{-4}))$.

## Comparison vs. Prior Accepted YM-C6 Results

| Metric | `#4594` | `#6489` | `#7218` | **Thm. 1** | **Thm. 2** |
|---|---:|---:|---:|---:|---:|
| Cutoff exponent $\theta$ | `1/20` (`0.0500`) | `1/7` (`0.1429`) | `2/9` (`0.2222`) | **`1/4` (`0.2500`)** | **`2/7` (`0.2857`, shell)** |
| Plaquette mass bound $m_P(b)$ | $O(\beta_W^{-1/20})$ | $O(\beta_W^{-1/7})$ | $O(\beta_W^{-2/9})$ | **$O(\beta_W^{-1/4})$** | — |
| Spectral-window threshold | $10^{120} n^{20}$ | $B(u,v) n^7$ | $B(u,v) n^{9/2}$ | **$B(u,v) n^4$** | — |
| One-plaquette remainder | $o(1)$ | $O(\beta_W^{-4/7})$ | $O(\beta_W^{-8/9})$ | **$O(\beta_W^{-1})$** | — |
| Axial Maxwell subleading coeff. | — | $O(t^{-2})$ | $O(t^{-2})$ | **$c_2 = 5$, $2c_2 = 10$** | **$c_2 = 5$, $2c_2 = 10$** |

Open `#8375` proves an exponential bound along a subsequence of couplings conditionally on un-recompiled internal lemmas of the OpenAI construction Lean source; the present work is fully unconditional and self-contained and holds at every sufficiently large coupling $b$.

## Honest Scope

Strict positivity $m_P(b) > 0$ at fixed large $b$, construction of extremal periodic limits, and extension of the single-plaquette mass bound beyond $\beta_W^{-1/4}$ remain open. This is strictly a **partial result** on `YM-C6`.

## Reproduction

Requires Python 3 with `sympy` and `python-flint` (Arb/ACB). Compute verification runs single-threaded (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`).

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```

Expected behavior:
- Two consecutive runs of `verify.sh` are byte-identical to `check_output.txt` and emit `SUMMARY_JSON=...` and `ALL_CHECKS_PASSED`.
- `verify.sh --tamper` rejects all `16/16` negative controls (`TAMPER_TESTS_REJECTED=16/16`).
- Running `verify.py` with `-O` / `-OO` exits with code `2`.

## Files

- `proof.md` — full self-contained proof of Theorem 1, Theorem 2, and Proposition 0.
- `verify.py` / `verify.sh` — `SymPy`, exact `fractions.Fraction`, and 90-dps `python-flint` Arb/ACB verifier plus 16-control `--tamper` suite.
- `data/certificates.json` — canonical certified constants and counts verified against `verify.py`.
- `check_output.txt` — canonical output of `verify.sh`.
- `manifest.json` — SHA-256 checksums for all tracked files (excluding `manifest.json`).
- `log.md` — chronological work log including caught self-audit corrections.
- `trace/events.jsonl` — redacted trajectory log of session milestones and checks.
- `LICENSE` — Apache-2.0 (code) / CC BY 4.0 (text and data).
