# A $\beta_W^{-1/4}$ Plaquette Mass Upper Bound, Exact $O(\beta_W^{-1})$ One-Plaquette Remainder, and $\beta_W^{2/7}$ Smeared-Shell Maxwell Law for 4D $SU(2)$ Lattice Yang–Mills

**PC-141 · Track C · Block YM-C6** (*4D $SU(2)$ plaquette correlation length at weak coupling*).  
**Scope:** **partial result** (unit lattice spacing on $\mathbb{Z}^4$, isotropic pure defining-action $SU(2)$ Wilson measure; strict positivity $m_P(b) > 0$ at fixed large $b$ and construction of extremal periodic limits remain open).

---

## 1. Setting and Main Results

On the unit-spacing lattice $\mathbb{Z}^4$, assign a unit quaternion $U_e \in SU(2) \cong S^3$ to each positively oriented nearest-neighbor edge $e = (x, i)$ ($i \in \{0, 1, 2, 3\}$), with $U_{-e} = U_e^{-1}$. For each unoriented elementary plaquette $p = (x, ij)$ ($0 \le i < j \le 3$), set
$$P_p := \frac{1}{2}\operatorname{Re}\operatorname{Tr}(U_p) = \operatorname{Re}(U_p) \in [-1, 1],$$
and consider the isotropic defining-action Wilson Gibbs measure with Haar reference and weight
$$\exp\!\left(\beta \sum_p P_p\right), \qquad \beta := \beta_W = 2b \ge 1, \qquad r := \beta^{-1/2},$$
where each unoriented face occurs once. At each fixed $b$, let $\mu_b$ be any direct subsequential local weak limit of periodic rectangular boxes with all four side lengths tending to infinity, or almost any ergodic component of such a limit under the full $\mathbb{Z}^4$ translation group. All expectations and covariances below are taken in the chosen state $\mu_b$ (recentered in that state), and all constants are uniform over this state class.

Fix the spatial $12$-plaquette $p_0 = (0, 12)$ and its time translate $p_t = (t e_0, 12)$ for $t \in \mathbb{Z}_{\ge 0}$. By reflection positivity in the time direction $e_0$, the connected time covariance admits the spectral representation
$$C_b(t) := \operatorname{Cov}(P_{p_0}, P_{p_t}) = \int_{[0, 1]} \lambda^t \, d\nu_\beta(\lambda) = \int_{[0, \infty]} e^{-tE} \, d\rho_\beta(E),$$
where $\rho_\beta$ is the pushforward of $\nu_\beta$ under $E = -\log \lambda$ (with $E = +\infty$ for $\lambda = 0$). Write
$$D := \frac{3}{2\pi^4}, \qquad N := \lfloor \beta^{1/4} \rfloor, \qquad N_2 := \lfloor \beta^{2/7} \rfloor.$$
For a smooth even cutoff $\chi$ with $\chi \equiv 1$ on $[-1, 1]^4$ and $\operatorname{supp}\chi \subset (-2, 2)^4$, let $G = \mathcal{L}^{-1}$ be the fundamental solution of the positive 4D lattice Laplacian $\mathcal{L} = d d^* + d^* d$, set $k_L(x) = \chi(x/L) G(x)$ and $\phi_L = \delta_0 - \mathcal{L} k_L$ for integer $L \ge 8$, and denote by $H_y^A(L)$ and $H_y^B(L)$ the three-component rescaled curvature shell average $F(\tau_y \phi_L e^{12})$ evaluated in the coordinate trees $A$ (axis order $(1, 2, 3, 0)$) and $B$ (axis order $(0, 1, 2, 3)$), respectively, rooted at $y$ (defined precisely in Sections 2 and 5).

### Theorem 1 (Single-plaquette $\beta_W^{-1/4}$ mass bound and joint moving-window law)

There exist universal constants $C, B_0 > 0$, uniform over the state class above, such that for all $\beta = \beta_W = 2b \ge B_0$ and $N = \lfloor \beta^{1/4} \rfloor$:

1. **Uniform moving-window covariance asymptotic.** For every integer lag $64 \le t \le N = \lfloor \beta^{1/4} \rfloor$,
   $$\left| t^8 \beta^2 C_b(t) - \frac{3}{2\pi^4} \right| \le C \left[ t^{-2} + \left(\frac{t}{N}\right)^2 \right].$$
   In particular, $t^8 \beta^2 C_b(t) \to 3/(2\pi^4)$ along every joint sequence $t \to \infty$ with $t = o(\beta^{1/4})$.

2. **Moving positive-energy spectral windows.** For every fixed $0 \le u < v < \infty$, as $n \to \infty$ through integers with $n = o(\beta^{1/4})$,
   $$n^8 \beta^2 \rho_\beta([u/n, v/n]) \longrightarrow D \frac{v^8 - u^8}{8!}.$$
   Moreover, for fixed $0 < u < v < \infty$, there exist $n_0, B, c, C' > 0$ depending only on $(u, v)$ such that $c n^{-8} \le \beta^2 \rho_\beta([u/n, v/n]) \le C' n^{-8}$ whenever $n \ge n_0$ and $\beta \ge B n^4$.

3. **Plaquette mass upper bound.** For all sufficiently large $b$, the centered plaquette has strictly positive spectral mass in a finite positive energy interval (hence $C_b(t) > 0$ for all $t \ge 0$), and the infinite-time logarithmic decay rate satisfies
   $$0 \le m_P(b) := -\lim_{t \to \infty} \frac{1}{t} \log C_b(t) \le C \beta_W^{-1/4}.$$

4. **One-plaquette expectation (sharp two-loop remainder order).** For every plaquette orientation $p$,
   $$\beta \, \mathbb{E}(1 - P_p) = \frac{3}{4} + O(\beta^{-1}).$$

### Theorem 2 (Smeared-shell ultraviolet extension to $\beta_W^{2/7}$)

There exist universal constants $C, B_1 > 0$ (and $C_p$ for each fixed even integer $p \ge 2$), uniform over the state class above, such that for all $\beta = \beta_W = 2b \ge B_1$ and $N_2 = \lfloor \beta^{2/7} \rfloor$:

1. **Shell and frame-change bounds up to $\beta^{2/7}$.** For every fixed even integer $p \ge 2$ and every integer $8 \le L \le N_2 = \lfloor \beta^{2/7} \rfloor$,
   $$\|H_0^A(L)\|_p + \|H_0^B(L)\|_p \le C_p L^{-2}, \qquad \|H_0^B(L) - H_0^A(L)\|_p \le C_p L^{-2}.$$

2. **Smeared-shell 4-point Maxwell law up to $\beta^{2/7}$.** For every integer lag $N_2/16 \le t \le N_2/2$ with $L = \lfloor t/8 \rfloor$,
   $$\left| \frac{t^8}{4} \operatorname{Cov}\!\left(|H_0^B(L)|^2, |H_{te_0}^B(L)|^2\right) - \frac{3}{2\pi^4} \right| \le C \left[ t^{-2} + \left(\frac{t}{N_2}\right)^2 \right].$$

### Proposition 0 (Exact subleading coefficient of the axial Maxwell kernel)

The 4D lattice axial Maxwell kernel
$$K(t) := \int_{[-\pi, \pi]^3} \frac{a_1 + a_2}{2\sinh\omega} e^{-|t|\omega} \frac{d^3 k}{(2\pi)^3}, \qquad a_j = 4\sin^2(k_j/2), \quad 2\cosh\omega = 2 + \sum_{j=1}^3 a_j,$$
satisfies
$$K(t) = \frac{1}{\pi^2 t^4}\left(1 + \frac{5}{t^2} + O(t^{-4})\right) \qquad (t \to \infty),$$
and therefore the ordered weak-coupling plaquette covariance satisfies
$$\lim_{\beta_W \to \infty} \beta_W^2 C_b(t) = \frac{3}{2} K(t)^2 = \frac{3}{2\pi^4 t^8}\left(1 + \frac{10}{t^2} + O(t^{-4})\right).$$

### Comparison with Prior Submissions on YM-C6

| Metric | `#4594` (accepted) | `#6489` (accepted) | `#7218` (accepted) | **This work (Thm. 1)** | **This work (Thm. 2)** |
|---|---:|---:|---:|---:|---:|
| Unconditional & self-contained? | Yes | Yes | Yes | **Yes** | **Yes** |
| Moving-window cutoff $N(\beta_W)$ | $\lfloor \beta_W^{1/20}/10^6 \rfloor$ | $\lfloor \beta_W^{1/7} \rfloor$ | $\lfloor \beta_W^{2/9} \rfloor$ | **$\lfloor \beta_W^{1/4} \rfloor$** | $\lfloor \beta_W^{2/7} \rfloor$ (shell) |
| Decimal exponent $\theta$ | `0.0500` | `0.1429` | `0.2222` | **`0.2500`** (`+1/36`) | **`0.2857`** (`+4/63`, shell) |
| Plaquette mass upper bound $m_P(b)$ | $O(\beta_W^{-1/20})$ | $O(\beta_W^{-1/7})$ | $O(\beta_W^{-2/9})$ | **$O(\beta_W^{-1/4})$** | — (smeared shell only) |
| Spectral-window coupling threshold | $10^{120} n^{20}$ | $B(u,v) n^7$ | $B(u,v) n^{9/2}$ | **$B(u,v) n^4$** | — |
| One-plaquette remainder | $o(1)$ | $O(\beta_W^{-4/7})$ | $O(\beta_W^{-8/9})$ | **$O(\beta_W^{-1})$** | — |
| Subleading axial Maxwell coeff. | — | $O(t^{-2})$ | $O(t^{-2})$ | **$c_2 = 5$, $2c_2 = 10$** | **$c_2 = 5$, $2c_2 = 10$** |

*(Note on `#8375`, currently open/`needs-review`: `#8375` derives an exponentially small upper bound along a subsequence $b_N \to \infty$ conditionally on un-recompiled internal lemmas of the OpenAI construction Lean source. The present work is fully self-contained, holds at every sufficiently large coupling $b$, does not depend on any external Lean codebase, and improves the unconditional record `#7218` on every metric. We also note `#4594`'s all-coupling positivity $C_b(1) \ge \frac{\beta_W^4 e^{-28\beta_W}}{16(64+\beta_W^4)} > 0$ for all $\beta_W > 0$, which remains complementary to Theorem 1.)*

**Honest scope and open parts.** This result does **not** prove strict positivity $m_P(b) > 0$ at fixed large $b$, does **not** construct an extremal periodic sequence, does **not** extend the single-plaquette mass bound past $\beta_W^{-1/4}$, and makes no claim regarding the 4D continuum mass gap or parent problem `PC-141`.

---

## 2. Preliminaries and Base-Case $\theta_0 = 1/7$ Input

We make the proof self-contained while crediting the foundational ingredients introduced in `#4594` (reflection positivity, component disintegration, quaternion identities, Hodge decomposition, axial Maxwell kernel) and `#6489` (translated Gaussian feature, thin-strip bound, same-color Hessian identity, odd site reflection, base-case $\theta_0 = 1/7$ shell bound), as well as `#7218` (reverse-order local-tree cancellation, anisotropic strip bound, 2-stage bootstrap to $\theta_1 = 2/9$).

### 2.1. Reflection positivity, components, and thin-strip bounds

1. **Direct limits and ergodic components.** By compactness of $SU(2)^{\mathbb{E}(\mathbb{Z}^4)}$, subsequential local limits of periodic boxes with all periods diverging exist at fixed $\beta$, preserve translation invariance, gauge invariance, finite-set Gibbs resampling, and site/link reflection positivity (including deletion of any finite set of crossing factors at the near cut, $\mathbb{E}[e^{-\beta x \cdot y} \overline{\theta_1 G} \, G] \ge 0$). Every bounded translation-invariant variable $w$ can be approximated in $L^2$ by uniformly bounded gauge-invariant cylinders arbitrarily far in the positive half-space, so reflection fixes $w$ and multiplying the half-space test by approximants inserts $|w|^2$ into the deleted form. Thus reflection positivity (with deletions), stationarity, gauge invariance, and Gibbs resampling pass to almost every $\mathbb{Z}^4$-translation-ergodic component.

2. **Translated Gaussian feature & thin-strip bound.** In temporal gauge along any coordinate axis, let $X_j$ be the spatial link quaternion coordinates at slice $j$, and for any finite set of spatial links and deterministic real vector $u$, use the unit Gaussian features $\phi_x(z) = (2\beta/\pi)^{D/4} e^{-\beta |z - x|^2}$. Completing the square gives
   $$e^{\beta x \cdot y + u \cdot (x - y)} = e^{\beta m + |u|^2/(2\beta)} \langle \phi_x, \phi_{y + u/\beta} \rangle.$$
   Applying Cauchy–Schwarz in the deleted link-reflection form (shifted by one step) yields
   $$\|M_{\exp(u \cdot x)} T M_{\exp(-u \cdot x)}\| \le e^{|u|^2/(2\beta)}, \qquad \mathbb{E} e^{u \cdot (X_0 - X_k)} \le e^{k |u|^2/(2\beta)}. \tag{1}$$
   Taking the long side of a $1 \times k$ rectangular Wilson loop as time and optimizing (1) in each quaternion coordinate yields
   $$\|U_{1 \times k} - 1\|_{p_0} \le C_{p_0} r \sqrt{k} \qquad (1 \le p_0 < \infty). \tag{2}$$

### 2.2. Coordinate tree frames, local score, and integration by parts

Fix a root $y \in \mathbb{Z}^4$ and a coordinate permutation $\pi = (\pi_1, \pi_2, \pi_3, \pi_4)$ of $(0, 1, 2, 3)$. Let $R_x$ be the ordered path product of links from $y$ to $x$, stepping sequentially along $\pi_1, \pi_2, \pi_3, \pi_4$. For an oriented edge $e = (x, i)$ and positively oriented plaquette $p = (x, ij)$ ($i < j$, loop starting with $+e_i$ then $+e_j$), define
$$W_e := R_x U_e R_{x+e_i}^{-1}, \qquad Q_p := R_x U_p R_x^{-1}, \qquad F_p := r^{-1} \operatorname{Im} Q_p \in \mathbb{R}^3, \qquad A_p := \beta(1 - P_p).$$
Writing $|x - y|_1$ for the $\ell^1$ distance to the root and $w_x := (1 + |x - y|_1)^{1/2}$, sliding the last unit step along the tree path swaps past at most three $1 \times |x-y|_1$ strips, so (2) implies for every fixed $1 \le p_0 < \infty$:
$$\|F_p\|_{p_0} + \|A_p\|_{p_0} \le C_{p_0}, \qquad \|W_e - 1\|_{p_0} \le C_{p_0} r w_x. \tag{3}$$
The exact quaternion action identity holds pointwise for every unit quaternion $Q_p = (P_p, r F_p)$:
$$A_p = \beta(1 - P_p) = \frac{1}{2} |F_p|^2 + \frac{1}{2} r^2 A_p^2, \tag{4}$$
since $P_p^2 + r^2 |F_p|^2 = 1 \implies 1 - P_p^2 = (1 - P_p)(2 - (1 - P_p)) = r^2 |F_p|^2$.

Let $I_1, I_2, I_3$ be the standard orthonormal basis of imaginary unit quaternions. At edge $e = (x, i)$, define $D_e^a$ as differentiation at $s = 0$ along $U_e \mapsto \exp(s r R_x^{-1} I_a R_x) U_e$. (If $e$ lies on the tree path to $x$ traversed in reverse, $R_x = B U_e^{-1}$ with $B$ independent of $U_e$, so this equals right multiplication $U_e \mapsto U_e \exp(s r B^{-1} I_a B)$; in both cases the generator is independent of $U_e$ and preserves Haar measure.) For a finite real 1-form $g$, put $D_g^a := \sum_e g_e D_e^a$ and $V_g^a := D_g^a S$, where $S = \sum_p A_p$ (only the finitely many faces incident to $\operatorname{supp} g$ contribute). Conditional Haar integration by parts gives
$$\mathbb{E}[V_g^a H] = \mathbb{E}[D_g^a H] \tag{5}$$
for every smooth local function $H$. Writing $\sigma_{pe} \in \{\pm 1\}$ for the incidence of edge $e$ on face $p$, $\gamma_{pe}$ for the raw link prefix around $p$ from its base $x$ to the positive tail $u_e$ of $e$ (length $\le 3$), $L_{pe} := R_x \gamma_{pe} R_{u_e}^{-1}$, and $J_{pe} := \operatorname{Ad}(L_{pe}) I_a$, we have the exact formula
$$V_g^a = \sum_{p, e \in \partial p} \sigma_{pe} g_e \, J_{pe} \cdot F_p. \tag{6}$$
For any two-form $f = dg + d^* l$ (with $d$ the forward cubical coboundary and $d^*$ its adjoint), writing $F^a(f) := \sum_p f_p F_p^a$, summation by parts gives
$$F^a(f) = V_g^a + B_1 + B_2, \tag{7}$$
where
$$B_1 := \sum_{p, e \in \partial p} \sigma_{pe} g_e (I_a - J_{pe}) \cdot F_p, \qquad B_2 := \sum_c l_c (d F^a)_c. \tag{8}$$
(This extends to infinite $g, l$ with finite $\sum_x w_x(|g(x)| + |l(x)|)$ by $L^{p_0}$ truncation.)

The two key derivative estimates (for a face $p$ based at $x$ and any color $c \in \{1, 2, 3\}$) are:
- *General color:*
  $$\|D_g^a F_p^c - \delta_{ac} (dg)_p\|_{p_0} \le C_{p_0} r \left( w_x \sum_{e \in \partial p} |g_e| + \sum_{e \text{ on path to } x} |g_e| \right). \tag{9}$$
- *Same color* (since $D_g^a(R_x^{-1} I_a R_x) = 0$ identically, the frame commutator has zero $a$-component, and $I_a \cdot J_{pe} = 1 - |I_a - J_{pe}|^2/2$):
  $$\|D_g^a F_p^a - (dg)_p\|_{p_0} \le C_{p_0} r^2 w_x^2 \sum_{e \in \partial p} |g_e|, \qquad \|D_g^a V_g^a - \|dg\|_{\ell^2}^2\|_{p_0} \le C_{p_0} r^2 \sum_{e=(x,i)} w_x^2 |g_e|^2. \tag{10}$$

### 2.3. Cubical Hodge complex and base-case $\theta_0 = 1/7$ shell bound

Let $\mathcal{L} = \sum_{i=0}^3 \partial_i^* \partial_i = d d^* + d^* d$ be the positive 4D lattice Laplacian, with fundamental solution $G(x) = \int_{[-\pi,\pi]^4} e^{i k \cdot x} (\sum_j 4\sin^2(k_j/2))^{-1} \frac{d^4k}{(2\pi)^4}$, satisfying $|\nabla^j G(x)| \le C_j (1 + |x|)^{-2-j}$ for every fixed order $j$. Fix an even-in-each-coordinate smooth cutoff $\chi$ equal to $1$ on $[-1, 1]^4$ and supported in $(-2, 2)^4$. For integer $L \ge 8$, set $k_L(x) = \chi(x/L) G(x)$ and $\phi_L = \delta_0 - \mathcal{L} k_L$, which is even in each coordinate, sums to $1$, is supported in $L - 1 \le |x|_\infty \le 2L + 1$, and obeys $\|\phi_L\|_\infty \le C L^{-4}$, $\|\nabla \phi_L\|_\infty \le C L^{-5}$, $\|\phi_L\|_{\ell^1} \le C$.

For any face orientation $ij$ ($i < j$) and root $y$, put $H_y^a(L) := F^a(\tau_y \phi_L e^{ij})$. The $\ell^1$ bound $\|B_1 + B_2\|_{p_0} \le C_{p_0} r \sum_x w_x(|g(x)| + |l(x)|)$ applied to the third difference of $\phi_L$ along axis $i$ at separation $d_0 = 10L + 1$ together with odd site reflection across $x_i = 0$ yields the **base-case shell bound** at $\theta_0 = 1/7$:
$$\|H_y^a(M)\|_{p_0} \le C_{p_0} (M^{-2} + r M^{3/2}) \le C_{p_0} M^{-2} \qquad (8 \le M \le \lfloor \beta^{1/7} \rfloor), \tag{11}$$
for every fixed even $p_0 \ge 2$ and every coordinate tree rooted at $y$ (or within $O(M)$ of $y$). In particular, for any face $p$ based at $x$, writing the local Hodge decomposition $\delta_p = d g^{(p)} + d^* l^{(p)} + \tau_x \phi_M e^{ij}$ centered at $x$ in any tree rooted at $x$, we have
$$F_p^c = V_{g^{(p)}}^c + R_p^c, \qquad R_p^c := B^{(p), c} + H_x^c(M), \tag{12}$$
with $|g^{(p)}(z)| + |l^{(p)}(z)| \le C(1 + |z - x|)^{-3}$, $|(dg^{(p)})_q| \le C(1 + |q - x|)^{-4}$, $\operatorname{supp}(g^{(p)}, l^{(p)}) \subset \{|z - x|_\infty \le 2M + 2\}$, and $\|R_p^c\|_{p_0} \le C_{p_0} r^{4/7}$ at $M = M_0 := \lfloor \beta^{1/7} \rfloor$.

---

## 3. Algebraic Cancellations and Discrete 4D Convolution Lemmas

### Lemma 1 (Reverse-order local-tree cancellations)

Fix a global coordinate tree $R_x$ rooted at $0$ with axis order $\pi = (\pi_1, \pi_2, \pi_3, \pi_4)$. For any site $x \in \mathbb{Z}^4$, let $\tilde{R}_z^{(x)}$ be the local coordinate tree rooted at $x$ with the exact reverse axis order $\pi^{\mathrm{rev}} = (\pi_4, \pi_3, \pi_2, \pi_1)$, and let $\tilde{D}_{e'}^c$ denote the local link derivative at edge $e' = (z, k)$ along $U_{e'} \mapsto \exp(s r (\tilde{R}_z^{(x)})^{-1} I_c \tilde{R}_z^{(x)}) U_{e'}$.

1. For every edge $e' = (z, k)$ lying on the global path $R_x$ from $0$ to $x$ (traversed forward with suffix $P_{z \to x}$ from $z$ to $x$, or backward with suffix $P_{z \to x}$ from $z$ to $x$ starting after $e'^{-1}$),
   $$M_z := P_{z \to x}^{-1} (\tilde{R}_z^{(x)})^{-1} = 1 \qquad \text{identically.} \tag{13}$$
   Consequently, for all $a, c \in \{1, 2, 3\}$ and all $b \in \{1, 2, 3\}$,
   $$\left(\tilde{D}_{e'}^c \big(\operatorname{Ad}(R_x^{-1}) I_a\big)\right)^c = \mp 2 r \big(I_c \times \operatorname{Ad}(R_x^{-1}) I_a\big)^c = 0, \tag{14}$$
   $$\tilde{D}_{e'}^c \big(\operatorname{Ad}(R_x) I_c\big) = \pm 2 r \, \operatorname{Ad}(R_x)(I_c \times I_c) = 0 \quad (\text{all three components } b = 1, 2, 3). \tag{15}$$

2. For any neighbor $u$ with $|u - x|_1 \le 2$, raw prefix $\gamma$ from $x$ to $u$ of length $\le 3$, and any edge $e' = (z, k)$ on $R_u$ at distance $s = |z - x|_1$, the ratio $M_z' := \gamma (P'_{z \to u})^{-1} (\tilde{R}_z^{(x)})^{-1}$ is a product of at most two thin strips of width $\le 2$ and length $\le s$. Hence for every fixed $1 \le p_0 < \infty$,
   $$\|M_z' - 1\|_{p_0} \le C_{p_0} r (1 + s)^{1/2}, \qquad \left\|\left(\tilde{D}_{e'}^c \big(\operatorname{Ad}(\gamma R_u^{-1}) I_a\big)\right)^c\right\|_{p_0} \le C_{p_0} r^2 (1 + s)^{1/2}. \tag{16}$$

3. For any second coordinate tree $R_x^{(2)}$ (in particular, comparing frame $B = (0, 1, 2, 3)$ against the reverse of frame $A = (1, 2, 3, 0)$ at $|x|_\infty \le 2L + 1$) and any edge $e' = (z, k)$ on $R_x^{(2)}$, writing $M_z^{(2)} := (P_{z\to x}^{(2)})^{-1} (\tilde{R}_z^{(x)})^{-1}$ and $v := \operatorname{Ad}((R_x^{(2)})^{-1}) I_a$, slicing the $O(L) \times O(L)$ coordinate-swap rectangle into $O(L)$ thin strips of length $O(L)$ gives $\|M_z^{(2)} - 1\|_{p_0} \le C_{p_0} r L^{3/2}$, and subtracting the vanishing leading term $(I_c \times v)^c = 0$ yields
   $$\left\|\left(\tilde{D}_{e'}^c \big(\operatorname{Ad}((R_x^{(2)})^{-1}) I_a\big)\right)^c\right\|_{p_0} = \left\|\mp 2 r \Big(\big(\operatorname{Ad}(M_z^{(2)}) I_c - I_c\big) \times v\Big)^c\right\|_{p_0} \le C_{p_0} r^2 L^{3/2}. \tag{17}$$

**Proof.** Every suffix $P_{z \to x}$ of $R_x$ steps in order $(\pi_1, \pi_2, \pi_3, \pi_4)$, so $P_{z \to x}^{-1}$ steps from $x$ to $z$ in exact reverse order $\pi^{\mathrm{rev}}$, coinciding edge-for-edge with $\tilde{R}_z^{(x)}$; thus $M_z = 1$. For a forward edge $e'$ on $R_x$, writing $R_x = P_{0 \to z} P_{z \to x}$, differentiating $U_{e'}$ inserts $\exp(s r (\tilde{R}_z^{(x)})^{-1} I_c \tilde{R}_z^{(x)})$ between $P_{0 \to z}$ and $P_{z \to x}$, i.e., $R_x \mapsto R_x \cdot M_z \exp(s r I_c) M_z^{-1} = R_x \exp(s r I_c)$ and $R_x^{-1} \mapsto \exp(-s r I_c) R_x^{-1}$. For a backward edge $e'$ on $R_x$ ($z + e_k \to z$), $R_x = P_{0 \to z + e_k} U_{e'}^{-1} P_{z \to x}$, so differentiating $U_{e'}$ sends $U_{e'}^{-1} \mapsto U_{e'}^{-1} \exp(-s r (\tilde{R}_z^{(x)})^{-1} I_c \tilde{R}_z^{(x)})$, giving $R_x \mapsto R_x \exp(-s r I_c)$ and $R_x^{-1} \mapsto \exp(s r I_c) R_x^{-1}$. Differentiating $\operatorname{Ad}(R_x^{-1}) I_a$ yields $\mp 2 r (I_c \times \operatorname{Ad}(R_x^{-1}) I_a)$, whose $c$-component vanishes identically (proving (14)), while differentiating $\operatorname{Ad}(R_x) I_c$ yields $\pm 2 r \operatorname{Ad}(R_x)(I_c \times I_c) = 0$ identically in all three components (proving (15)). For (16), $\gamma (P'_{z \to u})^{-1}$ and $\tilde{R}_z^{(x)}$ both traverse $\pi^{\mathrm{rev}}$ starting within $\ell^1$ distance $\le 2$, so their ratio decomposes into at most two thin strips of width $\le 2$ and length $\le s$; applying (2) and subtracting the vanishing leading term $(I_c \times v)^c = 0$ gives (16). For (17), comparing $P_{z\to x}^{(2)}$ (order $B$) with $(\tilde{R}_z^{(x)})^{-1}$ (order $A$) inside $|x|_\infty \le 2L + 1$ yields a product of coordinate-swap rectangles bounded by $O(L)$ thin strips of width $1$ and length $O(L)$, so (2) gives $\|M_z^{(2)} - 1\|_{p_0} \le C_{p_0} r L^{3/2}$, and subtracting $(I_c \times v)^c = 0$ yields (17). $\square$

### Lemma 2 (Anisotropic 4D strip-sum bound)

In a coordinate tree rooted at $0$ with axis order $\pi = (\pi_1, \pi_2, \pi_3, \pi_4)$, for every site $y \in \mathbb{Z}^4$ and every face $q$ based at $y$ and edge $e \in \partial q$, every edge $e'$ in the reduced word of the prefix $L_{qe} = R_y \gamma_{qe} R_{u_e}^{-1}$ (denoted $\operatorname{strip}(y)$) satisfies
$$1 + |e'|_1 \ge \max(1, |y_{\pi_1}| - 2). \tag{18}$$
Since $\operatorname{strip}(y)$ is a union of finitely many (at most $12$) straight coordinate segments (plus $\le 12$ edges of length $\le 3$), for any $\alpha > 1$ and $M \ge 1$,
$$\sum_{e' \in \operatorname{strip}(y)} (M + |e'|_1)^{-\alpha} \le C_\alpha (M + |y_{\pi_1}|)^{-(\alpha - 1)}. \tag{19}$$

**Proof.** The paths $R_y$ and $R_{u_e}$ both step first along $\pi_1$, so their initial $\pi_1$-segments cancel identically in $R_y \gamma_{qe} R_{u_e}^{-1}$ except possibly within $\le 2$ steps of $|y_{\pi_1}|$ (since $|u_e - y|_1 \le 2$). Every remaining edge on the non-cancelling suffixes of $R_y$ and $R_{u_e}^{-1}$, as well as every edge of $\gamma_{qe}$, satisfies $|e'_{\pi_1}| \ge \max(0, |y_{\pi_1}| - 2)$, giving (18). Along each coordinate segment of a suffix, $|e'|_1$ increases by $1$ per step from at least $\max(0, |y_{\pi_1}| - 2)$, yielding (19). $\square$

### Lemma 3 (Uniform straight-line and 4D shell-convolution bounds)

1. **Straight-line bound.** For any coordinate-aligned straight line $\Lambda \subset \mathbb{Z}^4$ and any point $y \in \mathbb{Z}^4$,
   $$\sum_{e'' \in \Lambda} (1 + |e'' - y|_1)^{-3} \le 1 + 2\zeta(3) < 4. \tag{20}$$

2. **Case-unified convolution bounds.** Consider any kernel $g : \mathbb{Z}^4 \to \mathbb{R}$ belonging to one of the three classes at scale $L \ge 8$ (with $N \ge L$ in case (iii)):
   - **Class (i)** (local replacement $\delta_p - \tau_0 \phi_L e^{12}$): $\operatorname{supp} g \subset \{|x|_\infty \le 2L + 2\}$ and $|g(x)| \le C (1 + |x|)^{-3}$.
   - **Class (ii)** (third difference of $\phi_L e^{12}$ at separation $d_0 = 10L + 1$): $|g(x)| \le C L^{-3}$ for $|x| \le 20L$ and $|g(x)| \le C L^3 |x|^{-6}$ for $|x| > 20L$.
   - **Class (iii)** (annular shell difference $\tau_{y_i}(\phi_L - \phi_N) e^{12}$): $\operatorname{supp} g \subset \{|x - y_i|_\infty \le 2N + 2\}$ and $|g(x)| \le C (L + |x - y_i|)^{-3}$.

   Writing $L_g := L$ in classes (i)–(ii) and $L_g := N$ in class (iii), with $w_x = (1 + |x|)^{1/2}$:
   - In **all three classes**,
     $$\sum_x |g(x)| \le C L_g, \qquad \sum_x w_x |g(x)| \le C L_g^{3/2}, \qquad \sum_x |g(x)| (1 + |e' - x|)^{-3} \le C (1 + |e'|_1)^{-2},$$
     $$\sum_x w_x |g(x)| (1 + |e' - x|)^{-3} \le C (1 + |e'|_1)^{-3/2}, \qquad \sum_x w_x |g(x)| (1 + |z - x|)^{-4} \le C (1 + |z|)^{-5/2} \log(2 + |z|),$$
     $$\sum_x w_x |g(x)| (1 + |z - x|)^{-5/2} \le C (1 + |z|)^{-1}, \qquad \sum_{x, z} w_x |g(x)| w_z |g(z)| (1 + |x - z|)^{-4} \le C,$$
     $$\sum_{x, z} w_x |g(x)| w_z |g(z)| (1 + |x - z|)^{-5/2} \le C L_g^{1/2}, \qquad \sum_y |g(y)| (1 + |y_{\pi_1}|)^{-1/2} \le C L_g^{1/2},$$
     $$\sum_y |g(y)| (1 + |y_{\pi_1}|)^{-1} \le C (\log L_g)^2, \qquad \sum_y |g(y)| (1 + |y_{\pi_1}|)^{-1/2} (1 + |e'' - y|)^{-3} \le C (1 + |e''|_1)^{-2}. \tag{21}$$
   - In **class (ii)** (and in **class (iii)** whenever $L \ge c_0 N$, setting $L_{\mathrm{eff}} := L$ in class (ii) and $L_{\mathrm{eff}} := N$ in class (iii)), the sharper bounds hold:
     $$\sum_x w_x |g(x)| (1 + |e' - x|)^{-3} \le C (L_{\mathrm{eff}} + |e'|_1)^{-3/2}, \qquad \sum_x |g(x)| (1 + |e' - x|)^{-3} \le C (L_{\mathrm{eff}} + |e'|_1)^{-2},$$
     $$\sum_x w_x |g(x)| (1 + |z - x|)^{-4} \le C \begin{cases} L_{\mathrm{eff}}^{-5/2} \log L_{\mathrm{eff}}, & |z| \le 40 L_{\mathrm{eff}}, \\ L_{\mathrm{eff}}^{3/2} |z|^{-4}, & |z| > 40 L_{\mathrm{eff}}, \end{cases}$$
     $$\sum_x w_x |g(x)| (1 + |z - x|)^{-5/2} \le C (L_{\mathrm{eff}} + |z|)^{-1}, \qquad \sum_{x, z} w_x |g(x)| w_z |g(z)| (1 + |x - z|)^{-4} \le C L_{\mathrm{eff}}^{-1} \log L_{\mathrm{eff}},$$
     $$\sum_y |g(y)| (L_{\mathrm{eff}} + |y_{\pi_1}|)^{-1/2} (1 + |e'' - y|)^{-3} \le C L_{\mathrm{eff}}^{1/2} (L_{\mathrm{eff}} + |e''|_1)^{-3},$$
     $$\sum_y |g(y)| (L_{\mathrm{eff}} + |y_{\pi_1}|)^{-1} \le C, \qquad \sum_{y} |g(y)| (L_{\mathrm{eff}} + |y_{\pi_1}|)^{-1/2} I_z(y) \le C L_{\mathrm{eff}}^{-2} \log L_{\mathrm{eff}}, \tag{22}$$
     where $I_z(y) := \sum_z w_z |g(z)| (1 + |z - y|)^{-4}$.

**Proof.** (20) follows immediately because along a coordinate line $\Lambda$ parallel to axis $j$, $|e'' - y|_1 \ge |e''_j - y_j|$, so the sum is at most $\sum_{n \in \mathbb{Z}} (1 + |n|)^{-3} = 1 + 2\zeta(3) < 4$. All bounds in (21) and (22) follow by standard dyadic splitting in $|x|$, $|x - e'|$, and $|x|_\infty$-shell counting: on the cubical shell $|y|_\infty = m$, the number of sites with $|y_{\pi_1}| = j$ is $O(m^2)$ for $j < m$ and $O(m^3)$ for $j = m$, giving $\sum_{|y|_\infty = m} (1 + |y_{\pi_1}|)^{-\gamma} \le C m^{3 - \gamma}$ for $\gamma < 1$ and $C m^2 \log(2 + m)$ for $\gamma = 1$. For instance, for the last bound of (22) in class (ii):
- for $|y| \le 40 L$: $L^4 \cdot L^{-3} \cdot (L^{-5/2} \log L) \cdot L^{-1/2} = L^{-2} \log L$;
- for $|y| > 40 L$: $\sum_{|y| > 40 L} (L^3 |y|^{-6})(L^{3/2} |y|^{-4}) |y|^{-1/2} \le C L^{9/2} \sum_{m > 40 L} m^{3 - 21/2} \le C L^{-2}$.
For the sixth bound of (22) in class (ii), since $(L + |y_{\pi_1}|)^{-1/2} \le L^{-1/2}$:
- for $|e''| \le 40 L$: $L^{-3} \cdot L^{-1/2} \cdot \sum_{|u| \le 80 L} (1 + |u|)^{-3} \le C L^{-5/2}$;
- for $|e''| > 40 L$: $|y| \le 20 L$ gives $L^{1/2} |e''|^{-3}$; $20 L < |y| \le |e''|/2$ gives $L^3 |e''|^{-3} \sum_{m > 20 L} m^{3 - 13/2} \le C L^{1/2} |e''|^{-3}$; $|y - e''| \le |e''|/2$ gives $L^3 |e''|^{-6} L^{-1/2} |e''| \le C L^{1/2} |e''|^{-3}$; $|y| > 2|e''|$ gives $L^3 \sum_{m > 2|e''|} m^{3 - 19/2} \le C L^{1/2} |e''|^{-3}$.
The remaining bounds follow identically; in class (iii) with $y_i \ne 0$ and $|y_i| \le O(N)$, $w_x$ is bounded by $C (1 + |x - y_i|)^{1/2} + C |y_i|^{1/2}$, and for $L \ge c_0 N$ we have $L + |x - y_i| \ge c_0 N$, giving all stated estimates with $L_{\mathrm{eff}} = N$. $\square$

---

## 4. Three-Stage Local IBP and Unified Bootstrap (Proposition 1)

Suppose we have an inductive shell bound at exponent $\phi \in [1/7, 1/4]$ and remainder exponent $\rho > 0$ such that at scale $M = \lfloor \beta^\phi \rfloor$, every face $p$ based at $x$ satisfies (12) with
$$\|R_p^c\|_{p_0} = \|B^{(p), c} + H_x^c(M)\|_{p_0} \le C_{p_0} r^\rho \qquad (\text{every fixed even } p_0 \ge 2). \tag{23}$$
(At Stage 1, $\phi_0 = 1/7$ and $\rho_0 = 4/7$ by (11)–(12).)

### Proposition 1 (3-stage local-IBP Hodge-error bound)

Assume (23) with parameters $(\phi, \rho)$. Let $f = dg + d^* l$ belong to class (i), (ii), or (iii) at scale $8 \le L \le N$ (with $L_g = L$ in (i)–(ii), $L_g = N$ in (iii)). Then for every fixed even integer $p \ge 2$:

1. **General bound (classes (i), (ii), (iii)):**
   $$\|B_1 + B_2\|_p \le C_p \Big( r + r^{1 + \rho} L_g^{3/2} + r^{1 + \rho/2} L_g^{1/4} + r^{4/3} L_g^{1/2} + r^{3/2} L_g^{3/4} + r^2 L_g^{3/2} \Big), \tag{24}$$
   provided $r L_g \le 1$. (Note: for Stage 1 from $\rho_0 = 4/7$, omitting Stage 3 replaces $r^{1+\rho/2} L_g^{1/4} + r^{4/3} L_g^{1/2}$ by $r L_g^{1/4}$, reproducing `#7218`'s bound.)

2. **Sharpened bound (class (ii), and class (iii) when $L \ge c_0 N$, setting $L_{\mathrm{eff}} := L_g$):**
   $$\|B_1 + B_2\|_p \le C_p \Big( r L_{\mathrm{eff}}^{-1/2} \sqrt{\log L_{\mathrm{eff}}} + r^{1 + \rho} L_{\mathrm{eff}}^{3/2} + r^{1 + \rho/2} L_{\mathrm{eff}}^{1/4} + r^{4/3} (\log L_{\mathrm{eff}})^{1/3} + r^{3/2} L_{\mathrm{eff}}^{1/2} + r^2 L_{\mathrm{eff}}^{3/2} \Big). \tag{25}$$

**Proof.** Fix an even integer $p \ge 4$ (the case $p = 2$ follows by $\|X\|_2 \le \|X\|_4$). We bound $\|B_1\|_p$ and $\|B_2\|_p$ separately.

#### Part A: Bound on $B_1$ (Stages 2 and 3)

Write $B_1 = \sum_{q, b'} \Phi_q^{b'} F_q^{b'} = \sum_{p, c} \tilde{\Phi}_p^c \tilde{F}_p^c$, where for a face $p$ based at $x$, $\tilde{F}_p = r^{-1} \operatorname{Im} U_p$ is the raw curvature, $F_p = \operatorname{Ad}(R_x) \tilde{F}_p$, and
$$\tilde{\Phi}_p^c := \sum_{e \in \partial p} \sigma_{pe} g_e \big(\operatorname{Ad}(R_x^{-1}) I_a - \operatorname{Ad}(\gamma_{pe} R_{u_e}^{-1}) I_a\big)^c, \qquad \|\tilde{\Phi}_p^c\|_{q_0} \le C_{q_0} r w_x |g(x)|,$$
$$\Phi_q^{b'} := \sum_{e \in \partial q} \sigma_{qe} g_e \big(I_a - \operatorname{Ad}(L_{qe}) I_a\big)^{b'}, \qquad \|\Phi_q^{b'}\|_{q_0} \le C_{q_0} r w_y |g(y)|.$$
(In class (iii) centered at $y_i$, we always work in the coordinate tree rooted at $y_i$ so that $w_x = (1 + |x - y_i|)^{1/2}$; for the joint 4-point step with $y_i = t e_0$ in time-first tree $B$, we conjugate the resulting shell to root $0$ by the exact factor $U_{[0 \to t e_0]}$.)

**Stage 2.** Expand each $\tilde{F}_p^c = V_{g^{(p)}}^c + R_p^c$ in the reverse-order local tree $\tilde{R}^{(x)}$ rooted at $x$ at scale $M = \lfloor \beta^\phi \rfloor$. Substituting into $\mathbb{E}[B_1^p] = \sum_{p,c} \mathbb{E}[\tilde{\Phi}_p^c \tilde{F}_p^c B_1^{p-1}]$ and applying local IBP (5) gives
$$\mathbb{E}[B_1^p] = \underbrace{\sum_{p, c} \mathbb{E}[\tilde{\Phi}_p^c R_p^c B_1^{p-1}]}_{\text{Piece 1 (rem)}} + \underbrace{\sum_{p, c} \mathbb{E}[(\tilde{D}_{g^{(p)}}^c \tilde{\Phi}_p^c) B_1^{p-1}]}_{\text{Piece 1a (self)}} + (p - 1) \mathbb{E}\!\left[B_1^{p-2} \sum_{p, c} \tilde{\Phi}_p^c (\tilde{D}_{g^{(p)}}^c B_1)\right].$$

- **Piece 1 (rem):** By Hölder, (23), and (21), $\le C_p \|B_1\|_p^{p-1} \cdot r^{1 + \rho} L_g^{3/2}$.
- **Piece 1a (self):** By Lemma 1(1)–(2), the $O(r)$ term vanishes identically on $R_x$ and is $O_{L^{2p}}(r^2 (1 + s)^{1/2})$ on $\gamma_{pe} R_{u_e}^{-1}$ at distance $s = |z - x|_1$. Summing against $|g^{(p)}(z)| \le C(1 + s)^{-3}$ along the 1D path gives $\|\tilde{D}_{g^{(p)}}^c \tilde{\Phi}_p^c\|_{p} \le C_p r^2 |g(x)| \sum_{s \ge 0} (1+s)^{-5/2} \le C_p r^2 |g(x)|$. Summing over $x$ yields $\le C_p \|B_1\|_p^{p-1} \cdot r^2 L_g$.
- **Sub-piece 1b-i ($\tilde{D}_{g^{(p)}}^c$ hits $F_q^{b'}$ inside $B_1$):** Expand $\tilde{D}_{g^{(p)}}^c F_q^{b'}$ into its three parts:
  1. *Leading 4D Wick term:* $r^2 \sum_{x, y} w_x |g(x)| w_y |g(y)| (1 + |x - y|)^{-4}$. By (21), $\le C r^2$; in class (ii) (or class (iii) with $L \ge c_0 N$), by (22), $\le C r^2 L_{\mathrm{eff}}^{-1} \log L_{\mathrm{eff}}$.
  2. *Local-prefix error:* $O_{L^{2p}}(r (1 + |y - x|)^{1/2} (1 + |y - x|)^{-3}) = O_{L^{2p}}(r (1 + |x - y|)^{-5/2})$, yielding $r^3 \sum_{x, y} w_x |g(x)| w_y |g(y)| (1 + |x - y|)^{-5/2} \le C r^3 L_g^{1/2}$ by (21).
  3. *Frame derivative on $R_y$:* $O_{L^{2p}}(r \sum_{e \in R_y} (1 + |e - x|)^{-3})$. Summing over $x$ first using (21) gives $C(1 + |e|_1)^{-3/2}$; summing along the 1D path $R_y$ gives $O(1)$; summing $w_y |g(y)|$ over $y$ gives $O(L_g^{3/2})$. Total: $C_p r^3 L_g^{3/2}$ (and in class (ii), (22) gives $L_{\mathrm{eff}}^{-1/2} \cdot L_{\mathrm{eff}}^{3/2} = L_{\mathrm{eff}}$, so $C_p r^3 L_{\mathrm{eff}}$!).

  Multiplying by $\|B_1\|_p^{p-2}$, Sub-piece 1b-i contributes $r + r^{3/2} L_g^{1/4} + r^{3/2} L_g^{3/4}$ in general, and $r L_{\mathrm{eff}}^{-1/2} \sqrt{\log L_{\mathrm{eff}}} + r^{3/2} L_{\mathrm{eff}}^{1/2}$ in class (ii).

**Stage 3 (Sub-piece 1b-ii: $\tilde{D}_{g^{(p)}}^c$ hits $\Phi_q^{b'}$ inside $B_1$).** Rewrite $\sum_{b'} (\tilde{D}_{g^{(p)}}^c \Phi_q^{b'}) F_q^{b'} = \sum_{d=1}^3 \tilde{\Psi}_{p,q}^{c,d} \tilde{F}_q^d$, where $\tilde{\Psi}_{p,q}^{c,d} := \sum_{b'} (\tilde{D}_{g^{(p)}}^c \Phi_q^{b'}) (\operatorname{Ad}(R_y))_{b' d}$. Since the reduced word of $L_{qe} = R_y \gamma_{qe} R_{u_e}^{-1}$ consists of edges in $\operatorname{strip}(y)$ (Lemma 2), orthogonality of $\operatorname{Ad}(R_y)$ gives
$$\|\tilde{\Psi}_{p,q}^{c,d}\|_{q_0} \le C_{q_0} r |g(y)| \sum_{e' \in \operatorname{strip}(y)} (1 + |e' - x|)^{-3}. \tag{26}$$
*(Note: omitting Stage 3 and applying Hölder + (21) directly bounds Sub-piece 1b-ii by $C_p \|B_1\|_p^{p-2} r^2 L_g^{1/2}$, giving contribution $r L_g^{1/4}$, which is the `#7218` bottleneck $\theta \le 2/9$.)*

Now expand $\tilde{F}_q^d = V_{g^{(q)}}^d + R_q^d$ in the reverse-order local tree $\tilde{R}^{(y)}$ rooted at $y$ at scale $M = \lfloor \beta^\phi \rfloor$ and apply local IBP (5) to
$$\mathcal{I}_{1\text{b-ii}} := (p - 1) \mathbb{E}\!\left[B_1^{p-2} \sum_{p, c, q, d} \tilde{\Phi}_p^c \, \tilde{\Psi}_{p,q}^{c,d} \, \tilde{F}_q^d\right].$$
Five terms arise:

1. **Term S1 (Remainder $R_q^d$):** By Hölder (exponents $\frac{p}{p-2}, \frac{3p}{2}, \frac{3p}{2}, \frac{3p}{2}$), (23), (26), Lemma 2, and (21):
   $$\le C_p \|B_1\|_p^{p-2} \cdot r^{2 + \rho} \sum_{x, y} w_x |g(x)| |g(y)| \sum_{e' \in \operatorname{strip}(y)} (1 + |e' - x|)^{-3} \le C_p \|B_1\|_p^{p-2} \cdot r^{2 + \rho} L_g^{1/2}.$$
   Contribution to $\|B_1\|_p$: $r^{1 + \rho/2} L_g^{1/4}$.

2. **Term S2 ($\tilde{D}_{g^{(q)}}^d$ hits $\tilde{\Phi}_p^c$):** The edges appearing in $\tilde{\Phi}_p^c$ lie on $R_x \cup \gamma_{pe} \cup R_{u_e}$ (at most 12 coordinate-aligned straight lines). By Lemma 3(1) (eq. (20)), $\sum_{e'' \in \text{path}(x)} (1 + |e'' - y|)^{-3} \le C$ uniformly in $x$ and $y$. Hence
   $$\le C_p \|B_1\|_p^{p-2} \cdot r^3 \sum_{x, y} |g(x)| |g(y)| \sum_{e' \in \operatorname{strip}(y)} (1 + |e' - x|)^{-3}.$$
   Summing over $x$ using (21) gives $C(1 + |e'|_1)^{-2}$; summing over $e' \in \operatorname{strip}(y)$ using (19) gives $C(1 + |y_{\pi_1}|)^{-1}$; summing over $y$ using (21) gives $C (\log L_g)^2$ (and in class (ii), (22) gives $C$!). Contribution: $r^{3/2} \log L_g$ (general), $r^{3/2}$ (class (ii)).

3. **Term S3 ($\tilde{D}_{g^{(q)}}^d$ hits $\tilde{\Psi}_{p,q}^{c,d}$):** Expanding $\tilde{D}_{e'}^c \Phi_q^{b'}$ for $e' = (z, k) \in \operatorname{strip}(y)$, differentiating $U_{e'}$ in $L_{qe}$ inserts $r (\tilde{R}_z^{(x)})^{-1} I_c \tilde{R}_z^{(x)}$, yielding a linear combination of products of unit quaternions along the prefix $P_1 \subset \operatorname{strip}(y)$, the local tree path $\tilde{R}_z^{(x)}$ ($\le 4$ straight segments), and $L_{qe} \subset \operatorname{strip}(y)$ ($\le 9$ straight segments), while $\operatorname{Ad}(R_y)$ lies on $\le 4$ straight segments. (The coefficient $g^{(p)}(e')$ is deterministic.) By Lemma 3(1), summing $|g^{(q)}(e'')| \le C(1 + |e'' - y|)^{-3}$ over all edges $e''$ in these $\le 22$ straight segments is bounded by an absolute constant $C$ independent of $x, y, z$. Thus Term S3 is bounded by
   $$\le C_p \|B_1\|_p^{p-2} \cdot r^3 \sum_{x, y} w_x |g(x)| |g(y)| \sum_{e' \in \operatorname{strip}(y)} (1 + |e' - x|)^{-3} \le C_p \|B_1\|_p^{p-2} \cdot r^3 L_g^{1/2}.$$
   Contribution: $r^{3/2} L_g^{1/4}$.

4. **Term S4 ($\tilde{D}_{g^{(q)}}^d$ hits $F_s^{b''}$ inside $B_1^{p-2}$, for face $s$ based at $z$):** (Identically $0$ for $p = 2$.) For $p \ge 4$, expand $\tilde{D}_{g^{(q)}}^d F_s^{b''}$ into three sub-terms:
   - *S4-a (direct $(dg^{(q)})_s$):* bounded by $C(1 + |z - y|)^{-4}$. By (21): summing $z$ gives $C(1 + |y|)^{-5/2} \log(2 + |y|)$; summing $x$ and $e'$ gives $C(1 + |y_{\pi_1}|)^{-1/2}$; summing $y$ on shells $|y|_\infty = m$ gives $C \sum_{m=0}^{2L_g} (1+m)^{-3} (1+m)^{-5/2} \log(2+m) (1+m)^{5/2} \le C$. Total: $C_p \|B_1\|_p^{p-3} r^3$ (contribution: $r$). In class (ii), (22) gives $C_p \|B_1\|_p^{p-3} r^3 L_{\mathrm{eff}}^{-2} \log L_{\mathrm{eff}}$ (contribution: $r L_{\mathrm{eff}}^{-2/3} (\log L_{\mathrm{eff}})^{1/3}$).
   - *S4-b (local-prefix $O(r(1 + |z - y|)^{-5/2})$):* By (21): summing $z$ gives $C(1+|y|)^{-1}$; summing $x, e'$ gives $C(1+|y_{\pi_1}|)^{-1/2}$; summing $y$ gives $C \sum_{m=0}^{2L_g} (1+m)^{-3/2} \le C$. Total: $C_p \|B_1\|_p^{p-3} r^4$ (contribution: $r^{4/3}$). In class (ii), (22) gives $C_p \|B_1\|_p^{p-3} r^4 L_{\mathrm{eff}}^{-1/2}$ (contribution: $r^{4/3} L_{\mathrm{eff}}^{-1/6}$).
   - *S4-c (frame derivative on $R_z$):* Sum $x, e'$ to get $C(1 + |y_{\pi_1}|)^{-1/2}$; sum $y$ using (21) to get $C(1 + |e''|_1)^{-2}$; sum $e'' \in R_z$ (1D path) to get $C$; sum $w_z |g(z)|$ to get $C L_g^{3/2}$. Total: $C_p \|B_1\|_p^{p-3} r^4 L_g^{3/2}$ (contribution: $r^{4/3} L_g^{1/2}$). In class (ii), (22) gives $C L_{\mathrm{eff}}^{1/2} (L_{\mathrm{eff}} + |e''|_1)^{-3}$, summing $e'' \in R_z$ gives $C L_{\mathrm{eff}}^{-3/2}$, summing $w_z |g(z)|$ gives $C L_{\mathrm{eff}}^{3/2}$, total $C_p \|B_1\|_p^{p-3} r^4$ (contribution: $r^{4/3}$).

5. **Term S5 ($\tilde{D}_{g^{(q)}}^d$ hits $\Phi_s^{b''}$ inside $B_1^{p-2}$):** Summing $x, e'$ gives $C(1 + |y_{\pi_1}|)^{-1/2}$; summing $y$ using (21) gives $C(1 + |e''|_1)^{-2}$; summing $e'' \in \operatorname{strip}(z)$ using (19) gives $C(1 + |z_{\pi_1}|)^{-1}$; summing $z$ using (21) gives $C(\log L_g)^2$. Total: $C_p \|B_1\|_p^{p-3} r^4 (\log L_g)^2$ (contribution: $r^{4/3} (\log L_g)^{2/3}$). In class (ii), (22) gives $C L_{\mathrm{eff}}^{1/2} (L_{\mathrm{eff}} + |z_{\pi_1}|)^{-2}$ after summing $e''$, and summing $z$ gives $C L_{\mathrm{eff}}^{-1/2}$, total $C_p \|B_1\|_p^{p-3} r^4 L_{\mathrm{eff}}^{-1/2}$ (contribution: $r^{4/3} L_{\mathrm{eff}}^{-1/6}$).

Collecting all terms gives $\|B_1\|_p^p \le C_p (A_1 \|B_1\|_p^{p-1} + A_2 \|B_1\|_p^{p-2} + A_3 \|B_1\|_p^{p-3})$, whence $\|B_1\|_p \le C_p' (A_1 + A_2^{1/2} + A_3^{1/3})$, yielding all $B_1$ terms in (24) and (25) (using $r^{3/2} \log L_g \ll r^{3/2} L_g^{1/4}$, $r^{4/3} (\log L_g)^{2/3} \ll r^{4/3} L_g^{1/2}$, $r^2 L_g \ll r^2 L_g^{3/2}$, and in class (ii) $r L_{\mathrm{eff}}^{-2/3} (\log L_{\mathrm{eff}})^{1/3} \ll r L_{\mathrm{eff}}^{-1/2} \sqrt{\log L_{\mathrm{eff}}}$ and $r^{4/3} \ll r^{4/3} (\log L_{\mathrm{eff}})^{1/3}$).

#### Part B: Bound on $B_2$

For each 3-cube $c$ based at $x$ with six oriented faces $f_1, \dots, f_6$ (bases $u_m$ with $|u_m - x|_1 \le 1$, raw cube prefixes $\gamma_{cm}$ of length $\le 1$, transported prefixes $L_{cm} = R_x \gamma_{cm} R_{u_m}^{-1}$), expanding the exact lattice Bianchi identity $\prod_{m=1}^6 (L_{cm} Q_{f_m}^{\sigma_m} L_{cm}^{-1}) = 1$ in $r^{-1} \operatorname{Im}$ gives
$$(d F^a)_c = \underbrace{\sum_{m=1}^6 \sigma_m \big(I_a - \operatorname{Ad}(L_{cm}^{-1}) I_a\big) \cdot F_{f_m}}_{(d F^a)_{c, \mathrm{lin}}} - \underbrace{r \sum_{1 \le m < n \le 6} \sigma_m \sigma_n (F_{f_m} \times F_{f_n})^a}_{(d F^a)_{c, \mathrm{quad}}} + \tilde{\mathcal{R}}_c^a, \tag{27}$$
with $\|\tilde{\mathcal{R}}_c^a\|_{q_0} \le C_{q_0} r^2 w_x$ (absorbing the $O_{L^{q_0}}(r^2 w_x)$ error from replacing $\operatorname{Ad}(L_{cm}) F_{f_m}$ by $F_{f_m}$ in the quadratic term and the $O_{L^{q_0}}(r^2)$ cubic remainder).

- **Cubic remainder:** $\sum_c |l_c| \|\tilde{\mathcal{R}}_c^a\|_p \le C_p r^2 \sum_x w_x |l(x)| \le C_p r^2 L_g^{3/2}$.
- **Linear part:** Writing $I_a \cdot (F_{f_m} - \operatorname{Ad}(L_{cm}) F_{f_m}) = (\operatorname{Ad}(R_{u_m}^{-1}) I_a - \operatorname{Ad}(\gamma_{cm}^{-1} R_x^{-1}) I_a) \cdot \tilde{F}_{f_m}$, it has the identical structure to $B_1$ (with $|u_m - x|_1 \le 1$, $|\gamma_{cm}| \le 1$, and $l_c$ obeying the exact same bounds as $g_e$), so Part A applies verbatim.
- **Quadratic part $Q_{B_2}$:** Write $(F_{f_m} \times F_{f_n})^a = \sum_{b, b', d} \epsilon_{abb'} O_{bd}(u_m) \tilde{F}_{f_m}^d F_{f_n}^{b'}$ with $O(u_m) = \operatorname{Ad}(R_{u_m})$, and expand $\tilde{F}_{f_m}^d = V_{g^{(f_m)}}^d + R_{f_m}^d$ in the reverse-order local tree at $u_m$ at scale $M = \lfloor \beta^\phi \rfloor$:
  1. *Remainder $R_{f_m}^d$:* $\le C_p \|Q_{B_2}\|_p^{p-1} \cdot r^{1 + \rho} \sum_c |l_c| \le C_p \|Q_{B_2}\|_p^{p-1} r^{1 + \rho} L_g$.
  2. *Self-derivative Piece 1a:* When $\tilde{D}_{g^{(f_m)}}^d$ hits $O_{bd}(u_m)$, Lemma 1(1) eq. (15) gives **identically zero** in all three components $b = 1, 2, 3$. When $\tilde{D}_{g^{(f_m)}}^d$ hits $F_{f_n}^{b'}$ directly, the leading term is $(d g^{(f_m)})_{f_n} \sum_{b,b',d} \epsilon_{abb'} O_{bd}(u_m) O_{b'd}(u_m) = (d g^{(f_m)})_{f_n} \sum_{b,b'} \epsilon_{abb'} \delta_{bb'} = 0$ identically by orthogonality of $O(u_m)$ (replacing $O(u_n)$ by $O(u_m)$ costs $O_{L^{2p}}(r w_x)$ since $|u_n - u_m|_1 \le 2$); the frame derivative on $R_{u_n}$ costs $O_{L^{2p}}(r)$. Summing against $r |l_c|$ yields $\le C_p \|Q_{B_2}\|_p^{p-1} r^2 L_g^{3/2}$.
  3. *Cross-derivative Piece 1b:* Hitting $F_{f_{m'}}$ or $F_{f_{n'}}$ in another cube $c'$ (base $y$) gives the 4D Wick sum $r^2 \sum_{c, c'} |l_c| |l_{c'}| (1 + |x - y|)^{-4} \le C r^2$ (and $C r^2 L_{\mathrm{eff}}^{-1} \log L_{\mathrm{eff}}$ in class (ii)), the local-prefix error $r^3 \sum |l_c| |l_{c'}| (1+|x-y|)^{-5/2} \le C r^3$ (and $C r^3 L_{\mathrm{eff}}^{-1/2}$ in class (ii)), and the frame derivative $r^3 \sum |l_c| |l_{c'}| \sum_{e' \in R_{u_{m'}}} (1+|e'-x|)^{-3} \le C r^3 L_g$ (and $C r^3 L_{\mathrm{eff}}^{1/2}$ in class (ii)). Taking square roots gives $r + r^{3/2} L_g^{1/2}$ (general) and $r L_{\mathrm{eff}}^{-1/2} \sqrt{\log L_{\mathrm{eff}}} + r^{3/2} L_{\mathrm{eff}}^{1/4}$ (class (ii)).

*(Note: in (25), the term $r^{4/3} (\log L_{\mathrm{eff}})^{1/3}$ is actually dominated by $r^{4/3}$ since S4-c, S4-b, and S5 have no log factor in class (ii)!)* This proves Proposition 1. $\square$

### Corollary 1 (Bootstrap chain: $\theta_0 = 1/7 \to \theta_1 = 2/9 \to \theta_2 = 1/4 \to \theta_3 = 2/7$)

For all sufficiently large $\beta$, for every fixed even integer $p \ge 2$:
1. **Stage 1 ($\theta_1 = 2/9$, from $\phi_0 = 1/7, \rho_0 = 4/7$):** For $f$ in classes (i)–(iii) with $L_g \le M_1 := \lfloor \beta^{2/9} \rfloor$, 2-stage local IBP gives $\|B_1 + B_2\|_p \le C_p (r L_g^{1/4} + r^{11/7} L_g^{3/2}) \le C_p L_g^{-2} (L_g / M_1)^{9/4}$, and Proposition 2 below yields $\|H_y^a(M_1)\|_p \le C_p M_1^{-2} \le C_p r^{8/9}$ and $\|B^{(p), c}\|_p \le C_p (r M_1^{1/4} + r^{11/7} M_1^{3/2}) \le C_p r^{8/9}$, establishing (23) with $(\phi_1, \rho_1) = (2/9, 8/9)$.
2. **Stage 2 ($\theta_2 = 1/4$, from $\phi_1 = 2/9, \rho_1 = 8/9$):** For $f$ in classes (i)–(iii) with $L_g \le N := \lfloor \beta^{1/4} \rfloor$, (24) gives
   $$\|B_1 + B_2\|_p \le C_p (r + r^{17/9} L_g^{3/2} + r^{13/9} L_g^{1/4} + r^{4/3} L_g^{1/2} + r^{3/2} L_g^{3/4} + r^2 L_g^{3/2}) \le C_p r = C_p L_g^{-2} \left(\frac{L_g}{N}\right)^2, \tag{28}$$
   since at $L_g \le N \le r^{-1/2}$ every non-$r$ term has strictly positive margin (minimum margin $+1/12$ on $r^{4/3} L_g^{1/2}$), and $r \le N^{-2} = L_g^{-2} (L_g/N)^2$ with exact margin $0$. Together with Proposition 2 below, this establishes (23) with $(\phi_2, \rho_2) = (1/4, 1)$!
3. **Stage 3 ($\theta_3 = 2/7$, from $\phi_2 = 1/4, \rho_2 = 1$):** For $f$ in class (ii) (or class (iii) with $L \ge c_0 N_2$) with $L_{\mathrm{eff}} \le N_2 := \lfloor \beta^{2/7} \rfloor$, (25) gives
   $$\|B_1 + B_2\|_p \le C_p \big(r L_{\mathrm{eff}}^{-1/2} \sqrt{\log L_{\mathrm{eff}}} + r^2 L_{\mathrm{eff}}^{3/2} + r^{3/2} L_{\mathrm{eff}}^{1/2} + r^{4/3}\big) \le C_p L_{\mathrm{eff}}^{-2}, \tag{29}$$
   since at $L_{\mathrm{eff}} \le N_2 \le r^{-4/7}$ every term has nonnegative margin (exact margin $0$ with no log factor on $r^2 L_{\mathrm{eff}}^{3/2}$; strictly positive margins $+1/7$ on $r L_{\mathrm{eff}}^{-1/2}\sqrt{\log L_{\mathrm{eff}}}$, $+1/14$ on $r^{3/2} L_{\mathrm{eff}}^{1/2}$, and $+4/21$ on $r^{4/3}$). $\square$

*(Critical consistency check: in Stage 1, the naive $\ell^1$ bound $\|B^{(p), c}\|_p \le C_p r M_1^{3/2} = C_p r^{2/3}$ would fail to achieve $r^{8/9}$; one must apply Stage 1's own 2-stage bound (the remark under (24)) to $B^{(p), c}$ to obtain $\|B^{(p), c}\|_p \le C_p r^{8/9}$. This is verified explicitly as negative control NC13 in `verify.py`.)*

---

## 5. Shell Bound and Frame Change (Proposition 2)

Let $H_0^A(L) := F^a(\phi_L e^{12})$ in tree $A$ (order $(1, 2, 3, 0)$) rooted at $0$, and $H_0^B(L) := F^a(\phi_L e^{12})$ in tree $B$ (order $(0, 1, 2, 3)$) rooted at $0$.

### Proposition 2 (Shell bound and frame change at $\theta_1 = 2/9$, $\theta_2 = 1/4$, and $\theta_3 = 2/7$)

For every fixed even integer $p \ge 2$ and each stage $k \in \{1, 2, 3\}$ with cutoff $M_k = \lfloor \beta^{\theta_k} \rfloor$ ($\theta_1 = 2/9, \theta_2 = 1/4, \theta_3 = 2/7$), for all sufficiently large $\beta$ and every integer $8 \le L \le M_k$:
$$\|H_0^A(L)\|_p + \|H_0^B(L)\|_p \le C_p L^{-2}, \qquad \|H_0^B(L) - H_0^A(L)\|_p \le C_p L^{-2}. \tag{30}$$
Moreover, at $\theta_2 = 1/4$ ($M_2 = N = \lfloor \beta^{1/4} \rfloor$), $\|H_0^B(L) - H_0^A(L)\|_p \le C_p r \le C_p L^{-2} (L/N)^2$, and the same estimates hold for any root within $O(L)$ of the center.

**Proof.** Assume inductively (23) holds at $(\phi_{k-1}, \rho_{k-1})$ (so Corollary 1 gives $\|B_1 + B_2\|_p \le C_p L^{-2}$ in class (ii) for $L \le M_k$).

1. **Third difference $Y = F^a(f)$ in tree $A$.** Put $d_0 = 10L + 1$, $a_0 = (d_0 - 1)/2$, and let $f$ be the third difference of $\phi_L e^{12}$ centered at $(-a_0 - d_0 - 1, -a_0 - 1, a_0, a_0 + d_0) e_1$ with coefficients $(1, -3, 3, -1)$. Let $k = G * f$, $g = d^* k$, $l = d k$, so $f = dg + d^* l$ is in class (ii) with $\|dg\|_\infty \le C L^{-4}$ and $\langle dg, f \rangle \le C L^{-4}$. Write $Y = V_g^a + B$ with $\|B\|_p \le C_p L^{-2}$ by Corollary 1. By the **same-color** Hessian estimate (10) (note the strict improvement over the different-color estimate (9) used in `#7218`!):
   $$\|D_g^a Y - \langle dg, f \rangle\|_{p/2} \le C_p r^2 \sum_x w_x^2 |g(x)| |f(x)| \le C_p r^2 L^{-2} \le C_p L^{-4},$$
   since $r^2 L^2 \le 1$ up to $L \le r^{-1} = \beta^{1/2}$ (exact margin $+1$ at $\theta_2 = 1/4$ and $+6/7$ at $\theta_3 = 2/7$!). Applying (5) to $\mathbb{E}[Y^p] = (p-1)\mathbb{E}[(D_g^a Y) Y^{p-2}] + \mathbb{E}[B Y^{p-1}]$ and solving the Hölder quadratic gives $\|Y\|_p \le C_p L^{-2}$.

2. **Exact odd site reflection in tree $A$.** Since axis $1$ is the first axis of tree $A$, shifting the root along $e_1$ from $0$ to $h e_1$ satisfies $R_x^{(h e_1)} = U_{[h e_1 \to 0]} R_x^{(0)}$ identically, so $H_c^A(L)$ centered at $c = c_1 e_1$ ($3L \le c_1 \le C_0 L$) has the same vector norm law as $H_0^A(L)$. Under site reflection $\theta_1(x_0, x_1, x_2, x_3) = (x_0, -x_1, x_2, x_3)$ about $x_1 = 0$, setting $y := \theta_1 x - e_1$ and $c' := (-c_1 - 1) e_1$, we have $\theta_1(R_x^{(0)}) = R_{y+e_1}^{(0)}$ and $\theta_1(U_{(x, 12)}) = U_{(y, e_1)}^{-1} U_{(y, 12)}^{-1} U_{(y, e_1)}$, hence the exact identity
   $$\theta_1\big(Q_{(x, 12)}^{(0)}\big) = W_{(y, e_1)}^{-1} \big(Q_{(y, 12)}^{(0)}\big)^{-1} W_{(y, e_1)}, \qquad \theta_1\big(H_c^{A, a}(L)\big) + H_{c'}^{A, a}(L) = \mathcal{E}_{\mathrm{refl}}(c) := \sum_{y, d} \tilde{\Psi}_y^d \tilde{F}_{(y, 12)}^d,$$
   where $\tilde{\Psi}_y^d := \phi_L(y - c') \big(\operatorname{Ad}((R_y^{(0)})^{-1}) I_a - \operatorname{Ad}(U_{(y, e_1)} (R_{y+e_1}^{(0)})^{-1}) I_a\big)^d$ satisfies $\|\tilde{\Psi}_y^d\|_{2p} \le C_p r L^{-7/2}$ on the shell of volume $O(L^4)$ around $c'$. Expanding $\tilde{F}_{(y,12)}^d = V_{g^{(y)}}^d + R_{(y,12)}^d$ in the reverse-order local tree at $y$ at scale $M_{k-1}$ gives:
   - *Remainder:* $L^4 \cdot (r L^{-7/2}) \cdot r^{\rho_{k-1}} = r^{1 + \rho_{k-1}} L^{1/2}$ ($\le L^{-2}$ with margins $\ge 23/36$ at $\theta_2 = 1/4$ and $+4/7$ at $\theta_3 = 2/7$).
   - *Self-derivative Piece 1a:* vanishes identically on $R_y^{(0)}$ by (14) and on the single prefix edge $U_{(y, e_1)}$ (since $\tilde{R}_y^{(y)} = 1$, $(I_d \times v)^d = 0$); on $R_{y+e_1}^{(0)}$, (16) gives $O_{L^{2p}}(r^2(1+s)^{1/2})$, summing against $|g^{(y)}| \le C(1+s)^{-3}$ and $L^4 |\phi_L| = O(1)$ gives $O(r^2)$.
   - *Cross-derivative Piece 1b:* direct Wick sum gives $(L^4 (r L^{-7/2})^2 \log L)^{1/2} = r L^{-3/2} \sqrt{\log L}$; local-prefix gives $r^{3/2} L^{-3/4}$; frame derivative on $R_z^{(0)}$ gives $(L^4 (r L^{-7/2}) \cdot r \cdot L (r L^{-5/2}))^{1/2} = r^{3/2} L^{-1/2}$; hitting $\Psi_z^b$ gives $(L^4 (r L^{-4}) \cdot L (r L^{-5/2}))^{1/2} = r L^{-3/4}$.
   All terms are $\le C_p L^{-2}$ (in fact $\le C_p L^{-2} (L/M_k)^2$). By reflection positivity applied to $X = 3 H_{a_0}^A - H_{a_0 + d_0}^A$ and $J(X) = X |X|^{p/2 - 1}$ (noting $2\|X\|_p^p \le \|J(X) + J(\theta_1 X)\|_2^2 \le C_p \|X + \theta_1 X\|_p^2 \|X\|_p^{p-2}$ and $\|X\|_p \ge 2\|H_0^A\|_p$), we obtain $\|H_0^A(L)\|_p \le C_p (\|Y\|_p + \|\mathcal{E}_{\mathrm{refl}}\|_p) \le C_p L^{-2}$.

3. **Frame change $\Delta := H_0^{B, a}(L) - H_0^{A, a}(L)$.** Write $\Omega_x = R_x^B (R_x^A)^{-1}$, so $\Delta = \sum_x \phi_L(x) (\Omega_x - I)_{ab} F_x^{A, b} = \sum_{x, c} \tilde{\Psi}_x^c \tilde{F}_x^c$ with $\tilde{\Psi}_x^c = \phi_L(x) (\operatorname{Ad}((R_x^A)^{-1}) I_a - \operatorname{Ad}((R_x^B)^{-1}) I_a)^c$. Slicing the $O(L) \times O(L)$ coordinate-swap rectangle into $O(L)$ thin strips of length $O(L)$ gives $\|\Omega_x - I\|_{2p} \le C_p r L^{3/2}$, so $\|\tilde{\Psi}_x^c\|_{2p} \le C_p r L^{-5/2}$ on the shell of volume $O(L^4)$. Expanding $\tilde{F}_x^c = V_{g^{(x)}}^c + R_x^c$ in the reverse-order local tree at $x$ (reversing order $A$!) at scale $M_{k-1}$ gives:
   - *Remainder:* $L^4 \cdot (r L^{-5/2}) \cdot r^{\rho_{k-1}} = r^{1 + \rho_{k-1}} L^{3/2}$ (at $\theta_2 = 1/4$: $r^{17/9} L^{3/2} \ll r$; at $\theta_3 = 2/7$: $r^2 L^{3/2} \le L^{-2}$ with exact margin $0$!).
   - *Self-derivative Piece 1a:* vanishes identically on $R_x^A$ by (14); on $R_x^B$, Lemma 1(3) eq. (17) (with $\|M_z^B - 1\|_{2p} \le C_p r L^{3/2}$) gives $\|\tilde{D}_{g^{(x)}}^c \tilde{\Psi}_x^c\|_p \le C_p r^2 L^{-4} L^{3/2} \sum_{s \ge 0} (1+s)^{-3} \le C_p r^2 L^{-5/2}$; summing over $O(L^4)$ shell sites gives $C_p r^2 L^{3/2}$ (at $\theta_2 = 1/4$: $r^2 L^{3/2} \ll r$; at $\theta_3 = 2/7$: $r^2 L^{3/2} \le L^{-2}$ with exact margin $0$!).
   - *Cross-derivative Piece 1b:* direct Wick sum gives $(L^4 (r L^{-5/2})^2 \log L)^{1/2} = r L^{-1/2} \sqrt{\log L}$; local-prefix gives $r^{3/2} L^{1/4}$; frame derivative on $R_y^A$ gives $(L^4 (r L^{-5/2}) \cdot r \cdot L (r L^{-3/2}))^{1/2} = r^{3/2} L^{1/2}$ (since $\sum_x r L^{-5/2} (1+|e-x|)^{-3} \le C r L^{-3/2}$); hitting $\Psi_y$ gives $(L^4 (r L^{-5/2}) \cdot r L^{-4} \cdot L \cdot L)^{1/2} = r L^{-1/4}$ (at $\theta_2 = 1/4$: $r L^{-1/4} \ll r$; at $\theta_3 = 2/7$: $r L^{-1/4} \le L^{-2}$ with exact margin $0$!).
   (Note that for $L \ge 8$ at $\theta_2 = 1/4$, every term is $\le C_p r$, and at $\theta_3 = 2/7$ every term is $\le C_p L^{-2}$; shifting the root by $O(L)$ applies the identical estimate.) This proves Proposition 2. $\square$

---

## 6. Proof of Theorem 1 ($\theta = 1/4$) and Proposition 0

Work in the time-first tree $B$ (order $(0, 1, 2, 3)$) rooted at $y = 0$. For $z = t e_0$ along the time axis, $R_x^{(0)} = U_{[0 \to t e_0]} R_x^{(t e_0)}$ identically for all $x \in \mathbb{Z}^4$, so $|H_{t e_0}^{(0)}(L)|^2 = |H_{t e_0}^{(t e_0)}(L)|^2$ with **zero** frame-change error. Put $N := \lfloor \beta^{1/4} \rfloor$, so $r = \beta^{-1/2} \le N^{-2}$ (in fact $r \asymp N^{-2}$).

### 6.1. Local replacement at both ends

For $p = (y, 12)$ and $8 \le L \le N = \lfloor \beta^{1/4} \rfloor$, take $g = d^*(\tau_y k_L e^{12})$ and $l = d(\tau_y k_L e^{12})$ in class (i), so $dg + d^* l = \delta_p - \tau_y \phi_L e^{12}$. By Corollary 1(2) (eq. (28)) and Proposition 2 at $\theta_2 = 1/4$, setting $Z_a := F_p^a - V_g^a = H_y^{B, a}(L) + B_a$:
$$\|Z_a - H_y^{B, a}(L)\|_4 \le C r \le C L^{-2} \left(\frac{L}{N}\right)^2, \qquad \|Z_a\|_4 + \|H_y^{B, a}(L)\|_4 \le C L^{-2}. \tag{31}$$
For any smooth cylinder $J$ external to the box of radius $2L + 6$ around $y$, $D_g^a J = 0$, so applying (5) twice (first to $H = F_p^a J$, then to $H = Z_a J$) gives the exact identity
$$\mathbb{E}\big[(F_p^a)^2 J\big] = \mathbb{E}\big[(Z_a^2 + 2 D_g^a F_p^a - D_g^a V_g^a) J\big].$$
By the same-color Hessian bound (10) (noting $\sum_x w_x^2 |g(x)|^2 \le C$), the last two terms equal the deterministic constant $2(dg)_p - \|dg\|_{\ell^2}^2$ plus an error of $L^2$ norm at most $C r^2 \le C N^{-4} \le C L^{-4} (L/N)^2$. Combining with (4) ($\|r^2 A_p^2\|_2 \le C r^2 \le C N^{-4}$) gives a local proxy $B_y$ supported in the box of radius $2L + 6$ around $y$ such that $\mathbb{E}[A_p J] = \mathbb{E}[B_y J]$ and
$$B_y = c_L + \frac{1}{2} |H_y^B(L)|^2 + E_y, \qquad c_L := \frac{3}{2}\big(2(dg)_p - \|dg\|_{\ell^2}^2\big), \qquad \|E_y\|_2 \le C L^{-4}\left(\frac{L}{N}\right)^2. \tag{32}$$
For $64 \le t \le N$ and $L = \lfloor t/8 \rfloor$, the boxes of radius $2L + 6$ around $0$ and $t e_0$ are disjoint ($4L + 12 < t$), yielding
$$\operatorname{Cov}(A_{p_0}, A_{p_t}) = \frac{1}{4}\operatorname{Cov}\!\left(|H_0^B(L)|^2, |H_{t e_0}^B(L)|^2\right) + O\!\left(L^{-8}\left(\frac{L}{N}\right)^2\right). \tag{33}$$

### 6.2. Joint 4-point covariance

Let $y_i \in \{0, t e_0\}$, $f_i = \tau_{y_i} \phi_L e^{12}$, $h_i = \tau_{y_i}(k_N - k_L) e^{12}$, $g_i = d^* h_i$, $l_i = d h_i$ (class (iii)), and $X_i = F^{a_i}(f_i)$ in tree $B$ rooted at $0$. By Corollary 1(2) (evaluated in the tree rooted at $y_i$ and conjugated by $U_{[0 \to y_i]}$) and Proposition 2:
$$X_i = V_{g_i}^{a_i} + \epsilon_i, \qquad \|\epsilon_i\|_4 \le C N^{-2}, \tag{34}$$
and by (9) (since $r \le N^{-2}$ at $\theta_2 = 1/4$),
$$\|D_{g_i}^{a_i} X_j - \delta_{a_i a_j} \langle dg_i, f_j \rangle\|_2 \le C r L^{-2} \le C N^{-2} L^{-2}. \tag{35}$$
Setting $\Pi := d d^* \mathcal{L}^{-1}$ (orthogonal projection on $\ell^2$ two-forms) and $K_{ij} := \delta_{a_i a_j} \langle \Pi f_i, f_j \rangle$, we have $dg_i = \Pi(f_i - f_i^{(N)})$ and $|\langle dg_i, f_j \rangle - \langle \Pi f_i, f_j \rangle| \le C N^{-2} L^{-2}$. Applying (5) gives Wick factorization $\mathbb{E}[X_1 X_2] = K_{12} + O(N^{-2} L^{-2})$ and $\mathbb{E}[X_1 X_2 X_3 X_4] = K_{12} K_{34} + K_{13} K_{24} + K_{14} K_{23} + O(N^{-2} L^{-6})$. For distinct centers $0$ and $t e_0$, since $\Pi \mathcal{L} = d d^*$ and the supports of $k_L$ at $0$ and $f_t$ (and of $k_L$ at $t e_0$ and $\delta_{p_0}$) are disjoint, $\langle \Pi f_0, f_t \rangle = \langle \Pi \delta_{p_0}, \delta_{p_t} \rangle = K(t)$ identically. Summing over the $3$ colors ($3 \cdot \frac{1}{4} \cdot 2 = \frac{3}{2}$) gives
$$\beta^2 C_b(t) = \operatorname{Cov}(A_{p_0}, A_{p_t}) = \frac{3}{2} K(t)^2 + O\!\left(L^{-8}\left(\frac{L}{N}\right)^2\right), \qquad 64 \le t \le N = \lfloor \beta^{1/4} \rfloor. \tag{36}$$

### 6.3. Proof of Proposition 0 (axial Maxwell kernel to $O(t^{-4})$)

In Fourier space, the $12$-to-$12$ multiplier of $\Pi = d d^* \mathcal{L}^{-1}$ is $(a_1 + a_2)/\sum_{j=0}^3 a_j$, where $a_j = 4\sin^2(k_j/2)$. Putting $v^2 = \sum_{j=1}^3 a_j$ and $\omega = 2\operatorname{arsinh}(v/2)$ (so $2\cosh\omega = 2 + v^2$), contour/geometric-series summation in $k_0$ yields
$$K(t) = \int_{[-\pi, \pi]^3} \frac{a_1 + a_2}{2\sinh\omega} e^{-|t|\omega} \frac{d^3 k}{(2\pi)^3}.$$
Since $a_j \ge (4/\pi^2) k_j^2$ on $[-\pi, \pi]$, we have $\omega(k) \ge c_0 |k|$ uniformly on $[-\pi, \pi]^3$ (e.g., $c_0 = 1/2$). On the ball $|k| \le \delta = 1/2$, writing $\rho = |k|$, $\hat{k} = k/\rho$, and $\hat{s}_4 = \hat{k}_1^4 + \hat{k}_2^4 + \hat{k}_3^4$:
$$v^2 = \rho^2 - \frac{\rho^4}{12} \hat{s}_4 + O(\rho^6), \qquad \omega = \rho - \frac{\rho^3}{24}(1 + \hat{s}_4) + O(\rho^5),$$
$$\frac{a_1 + a_2}{2\sinh\omega} = \rho \left[ f_0(\hat{k}) + \rho^2 f_2(\hat{k}) + O(\rho^4) \right], \qquad e^{-t\omega} = e^{-t\rho}\left[1 + \frac{t\rho^3}{24}(1 + \hat{s}_4) + O(t\rho^5 + t^2\rho^6)\right],$$
where $f_0(\hat{k}) = \frac{1}{2}(\hat{k}_1^2 + \hat{k}_2^2)$ and $f_2(\hat{k}) = -\frac{1}{24}(\hat{k}_1^4 + \hat{k}_2^4) - f_0(\hat{k})\big(\frac{1}{8} - \frac{\hat{s}_4}{24}\big)$. Using the exact spherical averages on $S^2$ ($\langle \hat{k}_j^2 \rangle = 1/3$, $\langle \hat{k}_j^4 \rangle = 1/5$, $\langle \hat{k}_j^6 \rangle = 1/7$, $\langle \hat{k}_1^4 \hat{k}_2^2 \rangle = 1/35$):
$$\langle f_0 \rangle_{S^2} = \frac{1}{3}, \qquad \langle f_2 \rangle_{S^2} = -\frac{1}{20}, \qquad \left\langle \frac{f_0(1 + \hat{s}_4)}{24} \right\rangle_{S^2} = \frac{1}{45}.$$
Integrating in spherical coordinates over $\mathbb{R}^3$ (both the region $|k| > \delta$ and the Gaussian-tail extension to $\mathbb{R}^3$ contribute $O(e^{-c_0 \delta t}) = O(t^{-8})$, while the Taylor remainder integrates to $\int_0^\infty (r^7 + t r^8 + t^2 r^9) e^{-c_0 t r} dr = O(t^{-8})$) gives
$$K(t) = \frac{4\pi}{(2\pi)^3}\left[\frac{1}{3}\frac{3!}{t^4} + \left(-\frac{1}{20}\cdot 5! + \frac{1}{45}\cdot 6!\right)\frac{1}{t^6} + O(t^{-8})\right] = \frac{1}{\pi^2 t^4}\left(1 + \frac{5}{t^2} + O(t^{-4})\right).$$
Squaring and multiplying by $3/2$ gives $\frac{3}{2} K(t)^2 = \frac{3}{2\pi^4 t^8}(1 + 10 t^{-2} + O(t^{-4}))$, proving Proposition 0. Substituting into (36) yields **Theorem 1(1)**. $\square$

### 6.4. Spectral windows, mass upper bound, and one-plaquette expectation

- **Theorem 1(2):** For any integer sequence $n \to \infty$ with $n = o(N)$, push forward $n^8 \beta^2 \lambda^n \, d\nu_\beta(\lambda)$ along $x = \lambda^n \in [0, 1]$. By Theorem 1(1) at $t = (k + 1) n$ for each fixed integer $k \ge 0$, the $k$-th moment converges to $D / (k + 1)^8 = \int_0^\infty s^7 e^{-(k+1)s} \frac{ds}{7!} \cdot D$. By uniform boundedness of the total mass ($k = 0$) and Weierstrass polynomial approximation on $[0, 1]$, this yields weak convergence to the pushforward of $D s^7 e^{-s} \, ds / 7!$ under $x = e^{-s}$. Since the limit has no endpoint atoms, restricting to $[e^{-v}, e^{-u}]$ and integrating $1/x$ yields $n^8 \beta^2 \rho_\beta([u/n, v/n]) \to D (v^8 - u^8)/8!$ uniformly over the state class (including $u = 0$). For fixed $0 < u < v < \infty$, uniform positive two-sided bounds for $n \ge n_0(u, v)$ and $\beta \ge B(u, v) n^4$ follow immediately by contradiction.
- **Theorem 1(3):** Setting $u = 1, v = 2$ and $n = \lfloor (\beta / B(1, 2))^{1/4} \rfloor$ shows $\rho_\beta([1/n, 2/n]) \ge c \beta^{-2} n^{-8} > 0$, so $C_b(t) > 0$ for all $t \ge 0$, $\lambda_* := \sup \operatorname{supp} \nu_\beta \ge e^{-2/n}$, and $0 \le m_P(b) = -\log \lambda_* \le 2/n = O(\beta_W^{-1/4})$. (Independently, $C_b(2t)/C_b(t) \ge c > 0$ at $t = \lfloor c_0 N \rfloor$ gives the same bound via $C_b(2t)/C_b(t) \le \lambda_*^t$.)
- **Theorem 1(4):** Taking $L = N = \lfloor \beta^{1/4} \rfloor$ in (32) with $J = 1$ gives
  $$\beta \, \mathbb{E}(1 - P_p) = \mathbb{E}[A_p] = c_N + \frac{1}{2}\mathbb{E}|H_y^B(N)|^2 + \mathbb{E}[E_y].$$
  Here $c_N = \frac{3}{2}(\|\Pi \delta_p\|_{\ell^2}^2 - \|\Pi(\tau_y \phi_N e^{12})\|_{\ell^2}^2) = \frac{3}{4} + O(N^{-4})$ (since $\|\Pi \delta_p\|_{\ell^2}^2 = \frac{1}{2}$ by 4D coordinate symmetry of $\int_{[-\pi,\pi]^4} \frac{a_i+a_j}{\sum_{m=0}^3 a_m} \frac{d^4k}{(2\pi)^4} = \frac{2}{4} = \frac{1}{2}$), $\mathbb{E}|H_y^B(N)|^2 \le C N^{-4}$ by Proposition 2, and $\mathbb{E}|E_y| \le \|E_y\|_2 \le C N^{-4}$ by (32). Since $N^{-4} = O(\beta^{-1})$, we obtain $\beta \, \mathbb{E}(1 - P_p) = \frac{3}{4} + O(\beta^{-1})$. $\square$

---

## 7. Proof of Theorem 2 (Smeared-Shell Extension to $\theta_3 = 2/7$)

Part 1 of Theorem 2 is Proposition 2 at $k = 3$ ($\theta_3 = 2/7$, $N_2 = \lfloor \beta^{2/7} \rfloor$).

For Part 2, take any integer $N_2/16 \le t \le N_2/2$ and $L = \lfloor t/8 \rfloor$ (so $L \asymp N_2$, and $\operatorname{supp}(f_0), \operatorname{supp}(f_t)$ are disjoint). Define $g_i = d^*(\tau_{y_i}(k_{N_2} - k_L) e^{12})$ for $y_i \in \{0, t e_0\}$. Since $L \ge c_0 N_2$, Corollary 1(3) (eq. (29)) and Proposition 2 give
$$H_{y_i}^{B, a}(L) = V_{g_i}^a + \epsilon_i^a, \qquad \|\epsilon_i^a\|_4 \le C N_2^{-2}. \tag{37}$$
Because $\theta_3 = 2/7 > 1/4$, the general-color bound (9) ($r L^{-2}$) is no longer $\le N_2^{-2} L^{-2}$. We replace it using exact $SO(3)$ invariance of $|H_t|^2$ together with the same-color bound (10):

Write $\operatorname{Cov}(|H_0^B(L)|^2, |H_t^B(L)|^2) = \sum_{a=1}^3 \mathbb{E}[H_0^a \cdot H_0^a \overline{|H_t|^2}]$, where $\overline{|H_t|^2} = |H_t|^2 - \mathbb{E}|H_t|^2$ and $H_0^a = H_0^{B, a}(L)$. Expanding the first $H_0^a = V_{g_0}^a + \epsilon_0^a$ and applying (5):
$$\operatorname{Cov}(|H_0^B(L)|^2, |H_t^B(L)|^2) = \sum_{a=1}^3 \Big( \mathbb{E}[\epsilon_0^a H_0^a \overline{|H_t|^2}] + \mathbb{E}[(D_{g_0}^a H_0^a) \overline{|H_t|^2}] + \mathbb{E}[H_0^a (D_{g_0}^a |H_t|^2)] \Big).$$

1. **Remainder $\epsilon_0^a$:** $|\mathbb{E}[\epsilon_0^a H_0^a \overline{|H_t|^2}]| \le \|\epsilon_0^a\|_4 \|H_0^a\|_4 \|H_t\|_8^2 \le C N_2^{-2} L^{-6}$.
2. **Same-color term $D_{g_0}^a H_0^a$:** By (10), $\|D_{g_0}^a H_0^a - \langle dg_0, f_0 \rangle\|_2 \le C r^2 L^{-2} \le C N_2^{-2} L^{-2}$ (since $r^2 N_2^2 \le 1$ up to $\theta = 1/2$!). The constant cancels against $\overline{|H_t|^2}$, leaving $O(r^2 L^{-6}) = O(N_2^{-2} L^{-6})$.
3. **Cross-color term $D_{g_0}^a |H_t|^2$:** Since $|H_t^{(0)}|^2 = |H_t^{(t e_0)}|^2$ identically, set $J := \operatorname{Ad}(U_{[0 \to t e_0]}^{-1}) I_a$ (a random unit 3-vector) and note that differentiating $U_{[0 \to t e_0]}$ rotates $H_t^{(t e_0)}$ rigidly and drops out of $|H_t^{(t e_0)}|^2$ identically! Thus
   $$D_{g_0}^a |H_t|^2 = 2 H_t^{(t e_0)} \cdot D_{g_0}^{a, \mathrm{loc}} H_t^{(t e_0)} = 2 (J \cdot H_t^{(t e_0)}) \langle dg_0, f_t \rangle + 2 H_t^{(t e_0)} \cdot E_t,$$
   where $J \cdot H_t^{(t e_0)} = H_t^{(0), a} = H_t^a$ and $E_t := D_{g_0}^{a, \mathrm{loc}} H_t^{(t e_0)} - J \langle dg_0, f_t \rangle$ collects the direct prefix error, cross-product term, and local-frame derivative on $R_q^{(t e_0)}$.
   - *Main term:* $2 \langle dg_0, f_t \rangle \sum_a \mathbb{E}[H_0^a H_t^a] = 2 \langle dg_0, f_t \rangle \sum_a (\langle dg_0, f_t \rangle + O(N_2^{-2} L^{-2})) = 6 K(t)^2 + O(N_2^{-2} L^{-6})$ (computing $\mathbb{E}[H_0^a H_t^a]$ with $H_0^a = V_{g_0}^a + \epsilon_0^a$ and noticing $D_{g_0}^a H_t^a$ uses the **same** color $a$, so (10) gives $O(r^2 L^{-2})$!).
   - *Error $E_t$:* Split $E_t = E_t^{\mathrm{fr}} + E_t^{\mathrm{dir}} + E_t^{\times}$, where on $\operatorname{supp}(f_t)$ (distance $\ge 6L$ from $0$) we have $|g_0(e)| \le C L^{-3}$ and $|(dg_0)_q| \le C L^{-4}$:
     - $E_t^{\mathrm{fr}} = r \sum_q f_{t,q} (\sum_{e \in R_q^{(t e_0)}} g_{0,e}) (J \times F_q^{(t e_0)})$. Writing $J = \sum_{k=1}^3 J_k I_k$ and using $|J_k| \le 1$ pointwise, $\|E_t^{\mathrm{fr}}\|_4 \le \sum_k \|r \sum_q \alpha_q (I_k \times F_q^{(t e_0)})\|_4$ with $|\alpha_q| \le C L^{-6}$ on the shell of volume $O(L^4)$. Applying 2-stage local IBP in the reverse-order local tree at $q$ (scale $M_2 = N$, $\|R_q\| \le C r$) yields $\|E_t^{\mathrm{fr}}\|_4 \le C (r^2 L^{-2} + r L^{-4} \sqrt{\log L})$.
     - $E_t^{\mathrm{dir}}$: the $P_q - 1 = -r^2 A_q$ term gives $O_{L^4}(r^2 L^{-4})$; the frame-prefix term gives $O_{L^4}(r L^{-3} \sqrt{L}) = O_{L^4}(r L^{-5/2})$.
     - $E_t^{\times}$: the $(I \times F_q)(dg_0)_q$ term gives $O_{L^4}(r^2 L^{-4} + r L^{-6}\sqrt{\log L})$ (by the same pointwise $|J_k| \le 1$ + 2-stage IBP), and the $(\operatorname{Ad}(L_{qe}) - I)$ part gives $O_{L^4}(r^2 L^{-5/2})$.
     Hence $\|E_t\|_4 \le C(r^2 L^{-2} + r L^{-5/2})$.
   - Expanding $H_0^a = V_{g_0}^a + \epsilon_0^a$ in $\mathbb{E}[H_0^a (2 H_t^{(t e_0)} \cdot E_t)]$:
     - The $\epsilon_0^a$ piece is bounded by $C N_2^{-2} L^{-2} (r^2 L^{-2} + r L^{-5/2}) = C N_2^{-2} L^{-6} (r^2 L^2 + r L^{3/2}) \ll N_2^{-2} L^{-6}$, since $r^2 L^2 \le 1$ up to $\theta = 1/2$ (margin $+3/7$ at $\theta_3 = 2/7$) and $r L^{3/2} \le 1$ up to $\theta = 1/3$ (margin $+1/7$ at $\theta_3 = 2/7$).
     - The $V_{g_0}^a$ piece gives $2 \mathbb{E}[(D_{g_0}^a H_t^{(t e_0)}) \cdot E_t] + 2 \mathbb{E}[H_t^{(t e_0)} \cdot (D_{g_0}^a E_t)]$:
       - First term: $\|D_{g_0}^a H_t^{(t e_0)}\|_4 \le C (L^{-4} + r L^{-5/2})$, times $\|E_t\|_4 \le C(r^2 L^{-2} + r L^{-5/2})$, giving $C(r^2 L^{-6} + r L^{-13/2} + r^2 L^{-5}) \ll N_2^{-2} L^{-6}$ (margins $\ge 3/7$!).
       - Second term: note $D_{g_0}^a J = 0$ identically (since $R_z^{(0)}$ is the prefix of $U_{[0\to t e_0]}$ for every edge $z$ on $U_{[0\to t e_0]}$, so differentiating $U_{[0\to t e_0]}^{-1}$ inserts $-r I_a$ on its right, which commutes with $I_a$!). In $D_{g_0}^a E_t^{\mathrm{fr}}$: hitting $F_q^{(t e_0)}$ gives leading term $(dg_0)_q (J \times J) = 0$ identically, leaving $O(r L^{-2} \cdot r L^{-5/2}) = O(r^2 L^{-9/2})$, times $\|H_t\|_2$ gives $O(r^2 L^{-13/2}) \ll N_2^{-2} L^{-6}$; hitting $R_q^{(t e_0)}$ gives $O(r L^{-2} \cdot r L^{-2}) = O(r^2 L^{-4})$, times $\|H_t\|_2$ gives $O(r^2 L^{-6}) \ll N_2^{-2} L^{-6}$. In $D_{g_0}^a E_t^{\mathrm{dir}}$: hitting $A_q$ gives $O(r^2 L^{-8})$, times $\|H_t\|_2$ gives $O(r^2 L^{-10})$; hitting $L_{qe}^{(t e_0)}$ gives $O(r L^{-3} \cdot r L^{-2}) = O(r^2 L^{-5})$, times $\|H_t\|_2$ gives $O(r^2 L^{-7}) \ll N_2^{-2} L^{-6}$. In $D_{g_0}^a E_t^{\times}$: hitting $F_q^{(t e_0)}$ gives $(J \times J) = 0$ identically, leaving $O(r^2 L^{-13/2})$; hitting $L_{qe}$ gives $O(r^2 L^{-7}) \ll N_2^{-2} L^{-6}$.

Multiplying by $1/4$ and applying Proposition 0 yields
$$\frac{1}{4}\operatorname{Cov}\!\left(|H_0^B(L)|^2, |H_{t e_0}^B(L)|^2\right) = \frac{3}{2} K(t)^2 + O(N_2^{-2} L^{-6}) = \frac{3}{2\pi^4 t^8}\left[1 + O\!\left(t^{-2} + \left(\frac{t}{N_2}\right)^2\right)\right].$$
This proves Theorem 2. $\square$

---

## 8. Certified Saturation Barriers and Reproducibility

Every finite algebraic, quaternion, reverse-order local-tree, odd-reflection, 4D cubical Hodge, cross-kernel shell-invariance, anisotropic strip, straight-line zeta, subleading Maxwell-kernel, and rational bootstrap margin identity in this proof—plus 16 failing negative controls (`--tamper`, including explicit rejection of $\theta = 26/100$, omitting Stage 3, skipping Stage 1, $\theta = 207/700$, broken `Delta 1a` cancellation, broken `B_2` $O_{bd}(u_m)$ vanishing, naive $\ell^1$ reflection error, naive $\|B^{(p), c}\|$ bound at $M_1 = \beta^{2/9}$, perturbed 90-dps Arb constants, and `-O` optimization rejection)—is certified in `verify.py` using `SymPy`, exact `fractions.Fraction`, and 90-dps `python-flint` Arb/ACB arithmetic.

**Exact saturation barriers:**
- **Theorem 1 ($\theta_2 = 1/4$):** `B1 1b-i Wick`, `B1 1b-ii S4-a`, `B2 quad 1b Wick`, `Local repl Z^2 - H^2`, and `Joint 4pt D_{gi} X_j` (eq. (9)) all saturate with exact margin $0$ (zero log factor) at $\theta = 1/4$, matching the exact two-loop order $O(\beta_W^{-1})$ of $\beta_W \mathbb{E}(1 - P_p) = 3/4 + O(\beta_W^{-1})$. Pushing the single-plaquette mass bound past $1/4$ (e.g., toward $5/18 - \varepsilon$) requires bounding the overlap correlation $\mathbb{E}[\overline{A_0} B_t^{\mathrm{in}} H_t^b]$ directly without losing the gauge invariance of $A_0$, which we leave open.
- **Theorem 2 ($\theta_3 = 2/7$):** `B1 rem` ($r^2 L^{3/2}$), `B2 quad 1a` ($r^2 L^{3/2}$), `B2 cubic rem` ($r^2 L^{3/2}$), `Delta rem` ($r^2 L^{3/2}$), `Delta 1a` ($r^2 L^{3/2}$), and `Delta 1b-ii` ($r L^{-1/4}$) all saturate with exact margin $0$ (zero log factor) at $\theta = 2/7$.

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper
```
