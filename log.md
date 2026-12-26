# Work Log — PC-141 / YM-C6

1. **Live specification & prior-submission audit.**
   - Read live `YM-C6` entry from OpenRSI `data/yangmills.json` (Chatterjee 2019 Problem 5.1 formulation: nonzero spectral measure on $(0,1]$, positive finite $m_P(b)$, and $m_P(b) \to 0$).
   - Inspected all existing `YM-C6` issues on `OpenRSI-Foundation/physics-commons`:
     - `#4594` (closed, `accepted`, `hmyuuu`): $C_b(1) > 0$ for all $\beta_W > 0$, $\theta = 1/20$, ordered coefficient $3/(2\pi^4)$.
     - `#6489` (closed, `accepted`, `DTitovAI`): $\theta = 1/7$, joint moving-window law, spectral windows, $\beta_W \mathbb{E}(1-P_p) = 3/4 + O(\beta_W^{-4/7})$.
     - `#7218` (closed, `accepted`, `DavetheSlayer`): $\theta = 2/9$, 2-stage reverse-order local-tree IBP, $\beta_W \ge B n^{9/2}$, $\beta_W \mathbb{E}(1-P_p) = 3/4 + O(\beta_W^{-8/9})$.
     - `#8375` (open, `needs-review`, `shuailiangge`): conditional on un-recompiled OpenAI Lean source, exponential bound along a subsequence $b_N \to \infty$.
     - `#4208` (closed challenge, `challenge-partly-upheld`): roadmap clarifications separating `YM-C5`, `YM-C6`, `YM-C12`, `YM-E1`.
   - Also inspected `#6542` (`YM-C12`, bounded nonlinear probes for full gap) and DrEli7 `running.tex` (conditional blocking argument).

2. **Line-by-line audit of `#7218`.**
   - Verified Lemma 1 ($M_z = 1$, eq. (14)), Lemma 2 (anisotropic strip bound), Proposition 1 (Parts A and B), and Proposition 2 (exact odd site reflection + frame change).
   - Identified the exact bottleneck holding `#7218` at $\theta = 2/9$: Sub-piece 1b-ii of $B_1$ threw away the factor $F_q^{b'}$ and bounded $\sum_{p,c,q,b'} \tilde{\Phi}_p^c (\tilde{D}_{g^{(p)}}^c \Phi_q^{b'}) F_q^{b'}$ by triangle inequality ($r^2 L^{1/2} \to r L^{1/4}$).
   - Identified a key subtlety in bootstrapping beyond `#7218`: `#7218` eq. (9) used the naive $\ell^1$ bound $\|B^{(p),c}\|_p \le C_p r M_0^{3/2} = C_p r^{4/7}$ at $M_0 = \beta^{1/7}$, which fails at $M_1 = \beta^{2/9}$ (giving $r^{2/3}$ instead of $r^{8/9}$); one must apply Stage 1's own 2-stage bound to $B^{(p),c}$ to certify $\|R_p^c\|_p \le C_p r^{8/9}$.

3. **Breakthrough: 3-stage local IBP, bootstrap $\theta_0=1/7 \to \theta_1=2/9 \to \theta_2=1/4 \to \theta_3=2/7$, and Proposition 0.**
   - Expanded $\tilde{F}_q^d = V_{g^{(q)}}^d + R_q^d$ in Sub-piece 1b-ii (Stage 3), rigorously controlling all five terms S1, S2, S3, S4-a/b/c, S5.
   - Caught the $\tilde{R}_z^{(x)}$ factor inside Term S3 ($\tilde{D}_{e'}^c \Phi_q^{b'}$) and resolved it cleanly via Lemma 3(1) straight-line bound $\sum_{e'' \in \Lambda} (1 + |e'' - y|_1)^{-3} \le 1 + 2\zeta(3) < 4$ (verified at 90 dps in Arb).
   - Caught the exact all-3-component vanishing $\tilde{D}_{e'}^c(\operatorname{Ad}(R_x) I_c) = 0$ in `B_2` quadratic 1a.
   - Caught the vanishing leading term $(I_c \times v)^c = 0$ on $R_x^B$ in `Delta 1a`, and properly retained $\|M_z^B - 1\|_{p_0} \le C_{p_0} r L^{3/2}$ (giving $r^2 L^{3/2}$, NOT $r^2 L^{1/2}$!).
   - Caught that `Theorem 1` (`1/4`) uses same-color eq. (10) in `D_g Y`, hits exact margin $0$ on `B1 1b-i Wick`, `S4-a`, `B2 quad 1b Wick`, `Local repl Z^2-H^2`, and `Joint 4pt` (eq. (9)), and reaches the exact physical two-loop order $O(\beta_W^{-1})$ for $\beta_W \mathbb{E}(1 - P_p)$.
   - Investigated pushing single-plaquette `m_P(b)` to $5/18 - \varepsilon$ via a carved hole / outer cutoff $N_2$, caught the overlapping `B_t^{\mathrm{in}}` term requiring extra gauge-invariant cancellation, and honestly stopped Theorem 1 at the completely airtight $\theta = 1/4$ barrier.
   - Proved Theorem 2 ($\theta_3 = 2/7$) for the class (ii) / class (iii) ($L \asymp N_2$) shell bound, frame change, and smeared-shell 4-point Maxwell law, catching the missing `beta_W^2` unit factor (since $H_0^B$ is already rescaled by $r^{-1}$), proving $D_{g_0}^a J = 0$ identically, applying pointwise $|J_k| \le 1$ + 2-stage IBP on $E_t^{\mathrm{fr}}$, and verifying the arithmetic check $r^2 L^{-2} \cdot N_2^{-2} L^{-2} = N_2^{-2} L^{-6} (r^2 L^2)$ with $r^2 L^2 \ll 1$.
   - Derived exact subleading axial Maxwell coefficient $c_2 = 5$ ($2c_2 = 10$ in $t^8 \beta_W^2 C_b(t) \to \frac{3}{2\pi^4}(1 + 10/t^2 + O(t^{-4}))$) via `SymPy` spherical averaging and Taylor-series certification.

4. **Verification, tamper testing, and clean-clone replay.**
   - Built `verify.py` (`SymPy`, exact `Fraction`, 90-dps `python-flint` Arb/ACB) with 16 failing negative controls (`--tamper`, including `-O` exit-2 subprocess test).
   - Fixed `verify.sh` Python invocation if needed for user `PYTHONPATH` (verified on Slurm CPU node).
   - Verified byte-identical double-run `verify.sh`, `TAMPER_TESTS_REJECTED=16/16`, `manifest.json` SHA-256 verification, leak scan (`LEAK_HITS=0`), `PYC_COUNT=0`, balanced `$`/`$$`, and fresh remote `clean-clone` byte-identical replay.
