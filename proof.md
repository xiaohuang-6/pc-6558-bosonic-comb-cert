# Rigorous Interval-Arithmetic Positivity Certificates for the Qubit Depolarizing Channel (`PC-6558`)

## 1. Problem Statement and Relation to Prior Work

For the qubit depolarizing channel in the total Pauli error probability convention,
$$
\mathcal{D}_p(\rho) = (1-p)\rho + \frac{p}{3}(X\rho X + Y\rho Y + Z\rho Z) = \eta \rho + (1-\eta)\frac{I}{2}, \qquad \eta = 1 - \frac{4p}{3},
$$
let $Q(\mathcal{D}_p)$ be the unassisted quantum capacity and $p_{\mathrm{th}} = \sup\{p \in [0,1] : Q(\mathcal{D}_p) > 0\}$. The antidegradability (no-cloning) converse gives $Q(\mathcal{D}_p) = 0$ for all $p \ge 1/4$ ($\eta \le 2/3$).

This submission provides a self-contained, exact-rational + `flint.arb` certified **partial result** proving two new positive coherent-information certificates for the emergent bosonic Gaussian channel $\mathcal{G}_\eta = \mathcal{A}_G \circ \mathcal{L}_\tau$ of Ahmed et al. (`arXiv:2609.39747`, Theorem 6):

1. **Mod-3 rank-2 Fock-comb certificate (`witness_M3_p020667.json`):** at exact rational $p = 20667/100000 = 0.20667$ ($\eta = 18111/25000 = 0.72444$), $K = 478$, $Q = 260$, $D = 470$,
   $$
   I_c(\rho, \mathcal{G}_{18111/25000}) \ge 2.2965849296870351784 \times 10^{-52}\text{ bits} > 0,
   $$
   hence $Q(\mathcal{D}_{20667/100000}) > 0$ and $p_{\mathrm{th}} \ge 20667/100000 = 0.20667$. This exceeds the published coding bound of Ahmed et al. (`arXiv:2609.39747`, $p = 0.2029161$) by $+0.0037539$ and the highest Physics-Commons-accepted certificate (`PC-248` issue `#92`, $p = 20603/100000 = 0.20603$) by $+0.00064$.
2. **Mod-4 rank-2 Fock-comb certificate (`witness_M4_p020390.json`):** at exact rational $p = 2039/10000 = 0.20390$ ($\eta = 5461/7500$), $K = 357$, $Q = 220$, $D = 340$,
   $$
   I_c(\rho, \mathcal{G}_{5461/7500}) \ge 6.4538641720731901445 \times 10^{-36}\text{ bits} > 0,
   $$
   hence $Q(\mathcal{D}_{2039/10000}) > 0$ and $p_{\mathrm{th}} \ge 2039/10000 = 0.20390$. This exceeds `arXiv:2609.39747` ($0.2029161$) by $+0.0009839$ using modulus $M = 4$ rather than $M = 3$.

All certified lower bounds are formatted via strict outward rounding (floor) and all upper bounds via strict outward rounding (ceiling) verified against exact rational comparisons in `flint.arb`.

### Prior Issues and Post-Freeze Literature Disclosure

- **GitHub issues checked (`OpenRSI-Foundation/physics-commons`):**
  - `PC-6558`: `#2972` (open challenge requesting reconciliation between the `PC-6558` card value `0.2040974` and higher checked `PC-248` certificates). No accepted `PC-6558` solutions exist in `accepted.json` or live `commons_contributions.json`.
  - `PC-248` (same mathematical threshold in the same total Pauli error convention): `#99` (accepted grade B, `2026-12-03`, $p = 1020487/5000000 = 0.2040974$); `#92` (accepted grade A, `2026-12-03`, `Andyi955/physics-commons-pc-248-depolarizing-capacity`, tiers $0.2031330$, $0.2041180$, $0.2051500$ under unmodified `check.py`, and $0.2060300$ under 80-digit `mpmath.iv`); `#177` (open, $0.2043866$ and $0.2048223$, where the maintainer invited pushing past `0.206030`); `#2250` (open challenge, partly upheld `2026-12-18`, adopting Mao & Fang `arXiv:2612.20522` low-noise hashing equality up to $p = 0.04317166$ and withholding an unrefereed $0.22139222$ positivity claim pending independent verification of its general zero-capacity criterion).
- **Post-`2026-12-05` preprint disclosure (do NOT overclaim world-record priority):** A web search identified a Zenodo preprint by Yi Yu (New York University, December 2026, `https://doi.org/10.5281/zenodo.25074864`), titled *"The quantum capacity of the qubit depolarizing channel is positive for $p \le 0.20835$"*. Direct HTTP fetches to Zenodo returned `HTTP 403 Forbidden`, so this reference is disclosed from search metadata only and was not inspected or reproduced here. Accordingly, this submission is classified honestly as a **`partial result`** that strictly improves both the published paper (`arXiv:2609.39747`, $0.2029161$) and the accepted Physics Commons record (`#92`, $0.2060300$), adds an independently verified `M=4` certificate above $0.2029161$, and provides a standalone `flint.arb` verifier with factored mod-$M$ Gram assembly and zero-trust Ostrowski/Gershgorin certification. It does not claim to exceed $0.20835$ or resolve the withheld $0.22139222$ claim.

---

## 2. Reduction to the Emergent Bosonic Gaussian Channel

Let $\mathcal{G}_\eta = \mathcal{A}_G \circ \mathcal{L}_\tau$ be the composition of a pure-loss bosonic channel $\mathcal{L}_\tau$ and a quantum-limited amplifier $\mathcal{A}_G$ with parameters
$$
\tau = \frac{2\eta^2}{1+\eta}, \qquad G = \frac{1+\eta}{2\eta}, \qquad z = \frac{G-1}{G} = \frac{1-\eta}{1+\eta}, \qquad \eta = 1 - \frac{4p}{3} \in (0, 1).
$$
In the Fock basis $\{|n\rangle : n \ge 0\}$, the Kraus operators are $E_{\ell,q} = A_q K_\ell$ ($\ell, q \ge 0$), where
$$
K_\ell |n\rangle = \sqrt{L_{n,\ell}}\,|n-\ell\rangle \;\;(n \ge \ell, \text{ else } 0), \qquad L_{n,\ell} = \binom{n}{\ell}\tau^{n-\ell}(1-\tau)^\ell,
$$
$$
A_q |u\rangle = G_{u,q}\,|u+q\rangle, \qquad G_{u,q} = \sqrt{\binom{u+q}{q} G^{-(u+1)} z^q}.
$$
Completeness holds identically: $\sum_{\ell=0}^n L_{n,\ell} = 1$ and $\sum_{q=0}^\infty G_{u,q}^2 = G^{-(u+1)}(1-z)^{-(u+1)} = 1$.

**Reduction (`arXiv:2609.39747`, Theorem 6).** For any normalized density matrix $\rho$ supported on $\mathrm{span}\{|n\rangle : 0 \le n \le K\}$ (identified with Dicke states $|D_n^N\rangle \in \mathrm{Sym}^N(\mathbb{C}^2)$ for $N \ge K$),
$$
\left| I_c(\rho, \mathcal{D}_\eta^{\otimes N}) - I_c(\rho, \mathcal{G}_\eta) \right| \le \Delta_{N,K},
$$
where $\Delta_{N,K} \to 0$ as $N \to \infty$ for fixed $K$. Hence certifying $I_c(\rho, \mathcal{G}_\eta) > 0$ implies $I_c(\rho, \mathcal{D}_\eta^{\otimes N}) > 0$ for all sufficiently large $N$, and therefore $Q(\mathcal{D}_p) \ge \frac{1}{N} I_c(\rho, \mathcal{D}_\eta^{\otimes N}) > 0$, proving $p_{\mathrm{th}} \ge p$. (Because Theorem 6 is non-quantitative in $\Delta_{N,K}$, this yields asymptotic positivity without an explicit finite block length $N_0$ or rate constant.)

Note that $\mathcal{G}_\eta$ is a thermal attenuator with transmissivity $\eta$ and environment mean photon number $N_B = (G-1)/(1-\eta) = 1/(2\eta)$ (so $G\tau = \eta$). Its high-energy Gaussian coherent information $\log_2(\eta/(1-\eta)) - g(N_B)$ is strictly negative at both $\eta = 18111/25000$ ($\approx -0.2545$ bits) and $\eta = 0.7294452$ ($\approx -0.2120$ bits), so non-Gaussian Fock-comb inputs are essential.

---

## 3. Exact Results and Proofs

Fix an integer modulus $M \ge 2$, two distinct residue classes $a_0, a_1 \in \{0, \dots, M-1\}$ ($a_0 \ne a_1$), a cutoff $K \ge 0$, a prior $q_0 \in [0, 1]$ (with $q_1 = 1 - q_0$), and nonzero real codewords $|\psi_r\rangle = \sum_{n \equiv a_r \pmod M,\, 0 \le n \le K} \psi_{r,n} |n\rangle$ normalized to $\langle \psi_r | \psi_r \rangle = 1$. Define
$$
\rho = q_0 |\psi_0\rangle\langle\psi_0| + q_1 |\psi_1\rangle\langle\psi_1|, \qquad A_{r,n} = \sqrt{q_r}\,\psi_{r,n},
$$
with purification $|\Psi\rangle_{RB_0} = \sum_{r=0}^1 \sqrt{q_r}\,|r\rangle_R |\psi_r\rangle_{B_0}$ ($\dim R = 2$) and output state
$$
\rho_{RB} = (\mathrm{id}_R \otimes \mathcal{G}_\eta)(|\Psi\rangle\langle\Psi|) = \sum_{\ell=0}^K \sum_{q=0}^\infty |\Phi_{\ell,q}\rangle\langle\Phi_{\ell,q}|, \qquad |\Phi_{\ell,q}\rangle = \sum_{r=0}^1 \sum_{n=\ell}^K A_{r,n}\sqrt{L_{n,\ell}}\,G_{n-\ell,q}\,|r\rangle_R |n-\ell+q\rangle_B.
$$
Note that $K_\ell |\psi_r\rangle = 0$ for all $\ell > K$. Let $\rho_B = \mathrm{Tr}_R \rho_{RB}$.

For integers $Q \ge 0$ and $1 \le D \le K + Q + 1$, let $P_D = \sum_{b=0}^{D-1} |b\rangle\langle b|_B$ and define the subnormalized truncated operators
$$
\rho_{RB}^{(\le Q)} = \sum_{\ell=0}^K \sum_{q=0}^Q |\Phi_{\ell,q}\rangle\langle\Phi_{\ell,q}|, \qquad
\rho_{RB}^{<D,\le Q} = (I_R \otimes P_D)\,\rho_{RB}^{(\le Q)}\,(I_R \otimes P_D), \qquad
\rho_B^{<D,\le Q} = \mathrm{Tr}_R\,\rho_{RB}^{<D,\le Q}.
$$
For any positive semidefinite operator $X$ with eigenvalues $\{\lambda_k\}$ in $[0,1]$, write $S_{\mathrm{sub}}(X) = -\sum_k \lambda_k \log_2 \lambda_k$ (with $0\log_2 0 = 0$), and write $h_2(x) = -x\log_2 x - (1-x)\log_2(1-x)$.

### Lemma 1 (Factored Mod-$M$ Syndrome Gram Decomposition)

1. $\rho_{RB}^{<D,\le Q}$ is block-diagonal across syndromes $s \in \{0, \dots, M-1\}$:
   $$
   \rho_{RB}^{<D,\le Q} = \bigoplus_{s=0}^{M-1} RB^{(s)},
   $$
   where block $RB^{(s)}$ acts on $\mathcal{H}_{RB}^{(s)} = \mathrm{span}\{|r, b\rangle : r \in \{0,1\},\; 0 \le b < D,\; b \equiv a_r + s \pmod M\}$.
2. Partitioning the loss index by $t = \ell \bmod M \in \{0, \dots, M-1\}$, define the loss-Gram matrices $S^{(t)} = X^{(t)} (X^{(t)})^T$, where rows are indexed by $(r, u)$ with $r \in \{0,1\}$, $0 \le u \le K$, $u \equiv a_r - t \pmod M$, columns are indexed by $\ell \in \{0, \dots, K\}$ with $\ell \equiv t \pmod M$, and
   $$
   X^{(t)}_{(r,u),\,\ell} = \begin{cases} A_{r,u+\ell}\sqrt{L_{u+\ell,\ell}}, & u + \ell \le K, \\ 0, & u + \ell > K. \end{cases}
   $$
   Then for all $|r, b\rangle, |r', b'\rangle \in \mathcal{H}_{RB}^{(s)}$,
   $$
   RB^{(s)}_{(r,b),\,(r',b')} = \sum_{t=0}^{M-1} \sum_{\substack{0 \le q \le Q \\ q \equiv s+t \pmod M}} G_{b-q,q}\,G_{b'-q,q}\, S^{(t)}_{(r,b-q),\,(r',b'-q)},
   $$
   with terms understood as zero whenever $b - q < 0$, $b - q > K$, $b' - q < 0$, or $b' - q > K$.
3. The reduced state $\rho_B^{<D,\le Q} = \bigoplus_{c=0}^{M-1} B^{(c)}$ is block-diagonal across $c = b \bmod M$, where $B^{(c)}$ is the sum over $r \in \{0, 1\}$ of the $(r, r)$ diagonal subblock of $RB^{((c - a_r)\bmod M)}$.

**Proof.** In $|\Phi_{\ell,q}\rangle$, every basis state $|r, b\rangle$ satisfies $b = n - \ell + q$ with $n \equiv a_r \pmod M$, hence $b - a_r \equiv q - \ell \pmod M$. Thus each rank-1 projector $|\Phi_{\ell,q}\rangle\langle\Phi_{\ell,q}|$ acts strictly within the single sector $s = (q - \ell) \bmod M$, proving (1). Setting $t = \ell \bmod M$, we have $q - \ell \equiv s \pmod M \iff q \equiv s + t \pmod M$, and $u = b - q = n - \ell \equiv a_r - t \pmod M$ (similarly $u' = b' - q \equiv a_{r'} - t \pmod M$). Factoring out $G_{u,q} G_{u',q}$ leaves
$$
\sum_{\substack{0 \le \ell \le K \\ \ell \equiv t \pmod M}} \mathbf{1}[u+\ell \le K]\,\mathbf{1}[u'+\ell \le K]\,A_{r,u+\ell}\sqrt{L_{u+\ell,\ell}}\,A_{r',u'+\ell}\sqrt{L_{u'+\ell,\ell}} = S^{(t)}_{(r,u),\,(r',u')},
$$
proving (2). Taking $\mathrm{Tr}_R$ sets $r' = r$ and sums over $r \in \{0, 1\}$; a given $b$ with $c = b \bmod M$ appears in $RB^{(s)}$ exactly when $a_r + s \equiv c \pmod M$, i.e., $s = (c - a_r) \bmod M$. Because $a_0 \not\equiv a_1 \pmod M$, the two sectors are distinct and no cross-term survives, proving (3). $\square$

*Note on zero-diagonal pruning:* Because $S^{(t)} = X^{(t)}(X^{(t)})^T \succeq 0$, Cauchy–Schwarz implies $|S^{(t)}_{ij}| \le \sqrt{S^{(t)}_{ii} S^{(t)}_{jj}}$. Hence any index with exact interval ball $S^{(t)}_{ii} = [0 \pm 0]$ has an identically zero row and column and may be omitted safely.

*Complexity:* Direct assembly of $W W^T$ costs $O(D^2 K Q / M^2)$; the factored form costs $O(K^3/M^3 + D^2 Q/M^2)$ using multi-threaded `arb_mat` matrix multiplication for $S^{(t)}$.

---

### Lemma 2 (Untruncated-Channel Lower Bound and Geometric Tail Bound)

Define the exact input photon distribution $p_n = \sum_{r=0}^1 A_{r,n}^2$ ($0 \le n \le K$) and the post-loss distribution $w_u = \sum_{n=u}^K p_n L_{n,n-u}$ ($0 \le u \le K$). Let
$$
\delta_q = \sum_{u=0}^K w_u \sum_{q=Q+1}^\infty G_{u,q}^2, \qquad
c = \sum_{u=0}^K w_u \sum_{q=\max(0,D-u)}^Q G_{u,q}^2, \qquad
t = \mathrm{Tr}(\rho_{RB}^{<D,\le Q}).
$$
Assume $t > 0$ and that for every $u$ with $w_u > 0$,
$$
\rho_u := \frac{u + Q + 2}{Q + 2}\,z < 1.
$$
Then:
1. $t + c + \delta_q = 1$, and
   $$
   \delta_q \le \delta_q^{\mathrm{ub}} := \sum_{u : w_u > 0} w_u\,\frac{G_{u,Q+1}^2}{1 - \rho_u}
   $$
   (with zero subtractions).
2. If $\delta_q^{\mathrm{ub}} \le 1/2$, the full untruncated coherent information satisfies
   $$
   I_c(\rho, \mathcal{G}_\eta) \ge \bigl(S_{\mathrm{sub}}(\rho_B^{<D,\le Q}) - S_{\mathrm{sub}}(\rho_{RB}^{<D,\le Q})\bigr) - (c + \delta_q^{\mathrm{ub}}) - h_2(\delta_q^{\mathrm{ub}}).
   $$
   (For $\delta_q^{\mathrm{ub}} \in (1/2, 1]$, replace $h_2(\delta_q^{\mathrm{ub}})$ by $1$.)

**Proof.**

*Part (1).* Both $A_q^\dagger A_q = \sum_{u=0}^\infty G_{u,q}^2 |u\rangle\langle u|$ and $K_\ell^\dagger |u\rangle\langle u| K_\ell = L_{u+\ell,\ell}|u+\ell\rangle\langle u+\ell|$ are diagonal in the Fock basis, so $\mathrm{Tr}(E_{\ell,q}^\dagger E_{\ell,q}\rho) = \sum_{n=\ell}^K p_n L_{n,\ell} G_{n-\ell,q}^2$. Setting $u = n - \ell$ and summing over $(\ell, q)$ gives $\mathrm{Tr}(\rho_{RB}^{>Q}) = \delta_q$, $\mathrm{Tr}((I_R \otimes (I-P_D))\rho_{RB}^{(\le Q)}) = c$, and $t + c + \delta_q = \mathrm{Tr}(\rho_{RB}) = 1$. For any $q \ge Q + 1$ and $u \ge 0$,
$$
\frac{G_{u,q+1}^2}{G_{u,q}^2} = \frac{u+q+1}{q+1}\,z = \left(1 + \frac{u}{q+1}\right)z \le \left(1 + \frac{u}{Q+2}\right)z = \rho_u < 1.
$$
By induction, $G_{u,Q+1+j}^2 \le G_{u,Q+1}^2 \rho_u^j$ for all $j \ge 0$. Summing the convergent geometric series yields $\sum_{q=Q+1}^\infty G_{u,q}^2 \le G_{u,Q+1}^2 / (1 - \rho_u)$, proving (1).

*Part (2).* Write $\rho_{RB} = \rho_{RB}^{(\le Q)} + \rho_{RB}^{>Q} = (1-\delta_q)\tau_0 + \delta_q \tau_1$, where $\tau_0, \tau_1$ are normalized density matrices (if $\delta_q = 0$, omit the $\tau_1$ term; note for $\eta \in (0,1)$, $G_{u,q} > 0$ so $\delta_q > 0$ strictly). Because $\mathrm{Tr}(\hat n A_G(|u\rangle\langle u|)) = G u + (G-1)$ and $\mathrm{Tr}(\hat n \mathcal{L}_\tau(|n\rangle\langle n|)) = \tau n$, the output mean photon number satisfies
$$
\mathrm{Tr}(\hat n \rho_B) \le G\tau K + (G-1) = \eta K + \frac{1-\eta}{2\eta} < \infty.
$$
Hence $\tau_{1,B} = \mathrm{Tr}_R \tau_1$ has finite mean photon number $\le \mathrm{Tr}(\hat n \rho_B)/\delta_q < \infty$, so $S(\tau_{1,B}) < \infty$ (bounded above by the thermal-state entropy at the same mean energy). Since $\dim R = 2$, the Araki–Lieb triangle inequality implies $S(\tau_1) \le S(\tau_{1,B}) + S(\tau_{1,R}) \le S(\tau_{1,B}) + 1 < \infty$, and likewise $S(\tau_{0,B}), S(\tau_0), S(\rho_B), S(\rho_{RB}) < \infty$.

By concavity of von Neumann entropy, $S(\rho_B) \ge (1-\delta_q) S(\tau_{0,B}) + \delta_q S(\tau_{1,B})$. For the upper bound on $S(\rho_{RB})$, since $(1-\delta_q)\tau_0 \le \rho_{RB}$ and $\delta_q \tau_1 \le \rho_{RB}$ (with $\operatorname{supp}(\tau_j) \subseteq \operatorname{supp}(\rho_{RB})$), monotonicity of relative entropy under finite-rank compressions $\Pi_m \uparrow I_{RB}$ yields $D(\tau_0 \| \rho_{RB}) \le -\log_2(1-\delta_q)$ and $D(\tau_1 \| \rho_{RB}) \le -\log_2 \delta_q$. Because all entropies $S(\tau_0), S(\tau_1), S(\rho_{RB})$ are finite (and writing $\rho_{RB} = \sum_k \lambda_k |e_k\rangle\langle e_k|$ gives $-\sum_j p_j \operatorname{Tr}(\tau_j \log_2 \rho_{RB}) = S(\rho_{RB}) < \infty$ by Tonelli's theorem), expanding gives $S(\rho_{RB}) - (1-\delta_q)S(\tau_0) - \delta_q S(\tau_1) = (1-\delta_q)D(\tau_0\|\rho_{RB}) + \delta_q D(\tau_1\|\rho_{RB}) \le h_2(\delta_q)$. Subtracting and using $S(\tau_{1,B}) - S(\tau_1) \ge -S(\tau_{1,R}) \ge -1$ gives
$$
I_c(\rho, \mathcal{G}_\eta) = S(\rho_B) - S(\rho_{RB}) \ge (1-\delta_q)\bigl(S(\tau_{0,B}) - S(\tau_0)\bigr) - \delta_q - h_2(\delta_q).
$$
Next, apply the local projective pinching CPTP map $\Pi(X) = P_D X P_D + (I - P_D) X (I - P_D)$ on $B$, with Stinespring isometry $V_\Pi |b\rangle_B = |b\rangle_B |0\rangle_C$ ($b < D$) and $V_\Pi |b\rangle_B = |b\rangle_B |1\rangle_C$ ($b \ge D$), $\dim C = 2$. Set $\omega_{RBC} = (\mathrm{id}_R \otimes V_\Pi)\tau_0(\mathrm{id}_R \otimes V_\Pi^\dagger)$, $\tilde\tau_0 = \mathrm{Tr}_C(\omega_{RBC}) = (\mathrm{id}_R \otimes \Pi)(\tau_0)$, and $\tilde\tau_{0,B} = \mathrm{Tr}_R(\tilde\tau_0) = \Pi(\tau_{0,B})$. Because $\hat n$ commutes with $P_D$, $\mathrm{Tr}(\hat n \tilde\tau_{0,B}) = \mathrm{Tr}(\hat n \tau_{0,B}) < \infty$, so $S(\omega_B) = S(\tilde\tau_{0,B}) < \infty$; since $\dim R = \dim C = 2$, Araki–Lieb implies $S(\omega_{RB}) = S(\tilde\tau_0) < \infty$, while isometry invariance gives $S(\omega_{BC}) = S(\tau_{0,B}) < \infty$ and $S(\omega_{RBC}) = S(\tau_0) < \infty$. By strong subadditivity of von Neumann entropy (Lieb–Ruskai, $S(\omega_{RB}) + S(\omega_{BC}) \ge S(\omega_B) + S(\omega_{RBC})$), coherent information does not increase under $\mathrm{id}_R \otimes \Pi$:
$$
S(\tau_{0,B}) - S(\tau_0) = S(\omega_{BC}) - S(\omega_{RBC}) \ge S(\omega_B) - S(\omega_{RB}) = S(\tilde\tau_{0,B}) - S(\tilde\tau_0).
$$
Now $\tilde\tau_0$ and $\tilde\tau_{0,B}$ are genuinely block-diagonal across $P_D$ and $I - P_D$ with identical mixing weights $(t/(1-\delta_q), c/(1-\delta_q))$:
$$
\tilde\tau_0 = \frac{t}{1-\delta_q}\sigma_0 + \frac{c}{1-\delta_q}\sigma_1, \qquad
\tilde\tau_{0,B} = \frac{t}{1-\delta_q}\sigma_{0,B} + \frac{c}{1-\delta_q}\sigma_{1,B},
$$
where $\sigma_0 = \rho_{RB}^{<D,\le Q}/t$ and $\sigma_1 = (I_R \otimes (I-P_D))\rho_{RB}^{(\le Q)}(I_R \otimes (I-P_D))/c$ (omitting $\sigma_1$ if $c=0$; note $\mathrm{Tr}(\sigma_1)=1$ and $S(\sigma_{1,B}), S(\sigma_1) < \infty$ by the same finite-energy bound). The mixing entropy $(1-\delta_q) h_2(c/(1-\delta_q))$ therefore cancels identically between $S(\tilde\tau_{0,B})$ and $S(\tilde\tau_0)$:
$$
(1-\delta_q)\bigl(S(\tau_{0,B}) - S(\tau_0)\bigr) \ge (1-\delta_q)\bigl(S(\tilde\tau_{0,B}) - S(\tilde\tau_0)\bigr) = t\bigl(S(\sigma_{0,B}) - S(\sigma_0)\bigr) + c\bigl(S(\sigma_{1,B}) - S(\sigma_1)\bigr) \ge t\bigl(S(\sigma_{0,B}) - S(\sigma_0)\bigr) - c,
$$
again using Araki–Lieb with $\dim R = 2$. Finally, for any PSD operator $X$ of trace $t > 0$, $t S(X/t) = -\sum_k \lambda_k \log_2(\lambda_k / t) = S_{\mathrm{sub}}(X) + t\log_2 t$; the $t\log_2 t$ terms cancel between $\rho_B^{<D,\le Q}$ and $\rho_{RB}^{<D,\le Q}$, yielding
$$
t\bigl(S(\sigma_{0,B}) - S(\sigma_0)\bigr) = S_{\mathrm{sub}}(\rho_B^{<D,\le Q}) - S_{\mathrm{sub}}(\rho_{RB}^{<D,\le Q}).
$$
Since $0 \le \delta_q \le \delta_q^{\mathrm{ub}}$ and $h_2$ is strictly increasing on $[0, 1/2]$ (and bounded by $1$ on $[0, 1]$), replacing $\delta_q$ by $\delta_q^{\mathrm{ub}}$ proves (2). $\square$

*Remark:* Multiplying $I_c^{\mathrm{ret}} = S_{\mathrm{sub}}(\rho_B^{<D,\le Q}) - S_{\mathrm{sub}}(\rho_{RB}^{<D,\le Q})$ by $t$ is unnecessary (it is already $t[S(\sigma_{0,B}) - S(\sigma_0)]$). For comparison, `verify.py` also checks the strictly weaker bound $t\,I_c^{\mathrm{ret}} - (c + \delta_q^{\mathrm{ub}}) - h_2(\delta_q^{\mathrm{ub}}) > 0$ when $I_c^{\mathrm{ret}} > 0$ (`weak_t_scaled_positive: true` for both certified witnesses).

---

### Lemma 3 (Zero-Trust Ostrowski + Connected-Component Gershgorin Entropy Enclosure)

Let $R_s$ be an $n \times n$ real symmetric positive semidefinite matrix with $\mathrm{Tr}(R_s) \le 1$ (so all eigenvalues $0 \le \mu_1 \le \dots \le \mu_n \le 1$). Let $V \in \mathbb{R}^{n \times n}$ be any exact (zero-radius) real matrix satisfying
$$
\delta := \|V^T V - I\|_\infty < 1.
$$
Let $A = V^T R_s V$ be enclosed entrywise in real interval balls, with midpoints $c_i = \mathrm{mid}(A_{ii})$ and radii $r_i = \mathrm{rad}(A_{ii}) + \sum_{j \ne i} \mathrm{mag}(A_{ij})$ (where $\mathrm{mag}([a,b]) = \max(|a|,|b|)$). Merge the real intervals $[c_i - r_i, c_i + r_i]$ into disjoint connected components $\{(L_\alpha, U_\alpha, m_\alpha)\}$ with $\sum_\alpha m_\alpha = n$. For each $\alpha$, if $U_\alpha \ge 0$, set
$$
\lambda_\alpha^- = \max\!\left(0,\, \frac{\max(0, L_\alpha)}{1+\delta}\right), \qquad \lambda_\alpha^+ = \min\!\left(1,\, \frac{U_\alpha}{1-\delta}\right).
$$
Then $S_{\mathrm{sub}}(R_s) \in \sum_\alpha m_\alpha\, h([\lambda_\alpha^-, \lambda_\alpha^+])$, where $h(x) = -x\log_2 x$ is enclosed on $[a, b] \subseteq [0, 1]$ by the interval hull of $\{h(a), h(b)\}$ together with $h(1/e) = (e\ln 2)^{-1}$ whenever $1/e \in [a, b]$.

**Proof.** Because $E = V^T V - I$ is real symmetric, $\|E\|_2 = \rho(E) \le \|E\|_\infty = \delta < 1$. Thus every eigenvalue of $V^T V$ lies in $[1-\delta, 1+\delta] \subset (0, \infty)$, so $V$ is nonsingular. By Ostrowski's theorem (Horn & Johnson, *Matrix Analysis*, Theorem 4.5.9), the eigenvalues $\lambda_k(A)$ of the congruence $A = V^T R_s V$ satisfy $\lambda_k(A) = \theta_k \mu_k$ for some $\theta_k \in [1-\delta, 1+\delta]$. Because $A$ is real symmetric, its eigenvalues are real and, by the Gershgorin circle theorem (with homotopy continuity along $t \mapsto \mathrm{diag}(A) + t(A - \mathrm{diag}(A))$), each connected component $(L_\alpha, U_\alpha, m_\alpha)$ of the union of real intervals $[c_i - r_i, c_i + r_i]$ contains exactly $m_\alpha$ eigenvalues of $A$ counted with algebraic multiplicity. Since $R_s \succeq 0$ and $V$ is nonsingular, $A \succeq 0$ so every true eigenvalue of $A$ lies in $[\max(0, L_\alpha), U_\alpha]$, forcing $U_\alpha \ge 0$ and yielding the Ostrowski enclosure $\mu_k \in [\lambda_\alpha^-, \lambda_\alpha^+]$ for the $m_\alpha$ eigenvalues assigned to component $\alpha$ (intersected with $[0, 1]$ since $R_s \succeq 0$ and $\mathrm{Tr}(R_s) \le 1$). Finally, $h(x) = -x\log_2 x$ is strictly concave on $[0, 1]$ with unique global maximum at $x = 1/e$, so its extrema on $[a, b]$ are attained at $\{a, b\}$ and (if $1/e \in [a, b]$) at $1/e$. $\square$

*Fail-closed implementation in `verify.py`:* `V` is computed untrusted via `arb_mat.eig(algorithm="approx", right=True)` at `eig_prec`, stripped to exact zero-radius real midpoints, and rigorously verified via `V^T V - I` at `prec`. Off-diagonal transpose entries of each block are required to overlap (`ArithmeticError` otherwise), block and total traces are checked against $[0, 1]$ (`ArithmeticError` otherwise), Gershgorin endpoints are checked to be exact zero-radius point balls before sorting, and `trace + (1-t)_upper` must enclose `1`.

---

## 4. Certified Verification Results (`verify.py` / `check_output.txt`)

Running `python3 -B verify.py` (`flint 0.9.0`) executes deterministically with exit code `0` and produces no wall-clock timing fields for byte-exact replay.

### Built-in Self-Tests (all PASS)

| Self-test | What is verified |
|---|---|
| `parity_M3_01_signed` | Factored mod-3 Gram vs direct unfactored $W W^T$ (signed rational amplitudes, `residues=[0,1]`, `K=9, Q=8, D=12`): entrywise overlap, zero cross-syndrome blocks, `|Ic_f - Ic_d| < 1e-50`. |
| `parity_M4_02_nonadj` | Factored mod-4 Gram vs direct unfactored $W W^T$ (non-adjacent `residues=[0,2]`, signed rational amplitudes, `K=12, Q=7, D=13`): entrywise overlap, zero cross-syndrome blocks, `|Ic_f - Ic_d| < 1e-50`. |
| `geom_tail_bound` | Closed-form $G_{u,Q+1}^2/(1-\rho_u)$ $\ge$ direct sum $\sum_{q=Q+1}^{Q+80} G_{u,q}^2$ and head $+$ bound $\ge 1$ across 4 $(\eta, u, Q)$ pairs including `(18111/25000, 478, 260)` and `(5461/7500, 357, 220)`. |
| `negative_fail_closed` | Confirms `ArithmeticError` / `ValueError` on `Q=0, K=19` ($\rho_{19} \ge 1$), non-overlapping asymmetric matrix, matrix trace $> 1$, and invalid residue index. |
| `outward_rounding` | Verifies `fmt_arb_outward` (big-integer exact `man_exp()` conversion) satisfies exact rational `floor <= a.lower()` and `ceil >= a.upper()` on positive, negative, zero, near-power-of-10, and `1e-91` balls. |
| `straddling_zero_ball` | Verifies a `1x1` zero-straddling ball `[0 +/- 1e-20]` is NOT pruned by `certify_psd_entropy` (`active == 1`, positive entropy upper bound). |

### Certified Witnesses (Exact Outward-Rounded `flint.arb` Bounds)

| Witness file | `M`, res, `U`, `K`, `Q`, `D` | Exact $p$ (and $\eta$) | `prec` / `eig_prec` | `I_c^{ret}` (bits) | $1-t \le$ / $\delta_q \le$ / $h_2(\delta_q) \le$ | Full-channel lower bound (bits) | Active eigs / comps | Max $\delta$ / max rad |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `witness_M4_p020390.json` | `4`, `[0,1]`, `[90,90]`, `357`, `220`, `340` | `2039/10000` (`0.20390`), `5461/7500` | `384` / `512` | `[6.4538641720854423071e-36, 6.4538641720854423072e-36]` | `1.225216254e-47` / `7.954047831e-86` / `2.260037877e-83` | **`>= 6.4538641720731901445e-36`** (`weak_ok=True`) | `1020 / 1020` | `1.59949e-65` / `2.03020e-111` |
| `witness_M3_p020667.json` | `3`, `[0,1]`, `[160,160]`, `478`, `260`, `470` | `20667/100000` (`0.20667`), `18111/25000` | `512` / `640` | `[2.2965856321138326140e-52, 2.2965856321138326141e-52]` | `7.024267959e-59` / `1.071119470e-90` / `3.216754980e-88` | **`>= 2.2965849296870351784e-52`** (`weak_ok=True`) | `1410 / 1410` | `3.86300e-92` / `1.44263e-149` |

Witness SHA-256 digests:
- `witness_M4_p020390.json`: `090c0048205b03a919e7b55a2a662f1317ce4fac3c37c68cd80b5e721db74cb4` (LF-terminated packaged file; pre-trailing-newline hash `70458ac4a1dbdb3345411a2c8c4406410916f291919eae62d36a6f758ec5a9c4`; max $\rho_u \le 0.41030264 < 1$; block entropies all in `[6.8743563368067534925e-1, 6.8743563368067534926e-1]` bits).
- `witness_M3_p020667.json`: `f6410cf4a9344725f655db18da13db81d55686c0d4cf00aad5cd347c3d6bd6e7` (max $\rho_u \le 0.45133449 < 1$; block entropies all in `[7.8256851046924579192e-1, 7.8256851046924579193e-1]` bits).

Both witnesses define exact rational states: every decimal scientific amplitude string in JSON is parsed directly via `fractions.Fraction(s)` and converted via `arb(fmpq(...))`, with zero floating-point ambiguity.

### Comparison Against Published and Accepted Bounds (Total Pauli Error $p$)

| Source | Method / Modulus | Exact / Reported $p$ | Status | Margin of `witness_M3_p020667.json` |
|---|---|---:|---|---|
| Ahmed et al. (`arXiv:2609.39747`) | Gaussian limit, $M=3$, $K \le 220$ | `0.2029161` | Published preprint (2026-09-30) | `+0.0037539` |
| `PC-248` `#99` | Gaussian limit, $M=3$, `check.py` | `1020487/5000000 = 0.2040974` | Accepted grade B (2026-12-03) | `+0.0025726` |
| `PC-248` `#92` Tier C | Gaussian limit, $M=3$, $K \le 220$, `check.py` | `4103/20000 = 0.2051500` | Accepted grade A (2026-12-03) | `+0.0015200` |
| `PC-248` `#92` Tier D | Gaussian limit, $M=3$, $K \le 298$, 80-dps `mpmath.iv` | `20603/100000 = 0.2060300` | Accepted grade A (2026-12-03) | `+0.0006400` |
| **This work (`M=4`)** | Gaussian limit, $M=4$, $K=357$, `flint.arb` | `2039/10000 = 0.2039000` | Certified here (`+0.0009839` vs `0.2029161`) | — |
| **This work (`M=3`)** | Gaussian limit, $M=3$, $K=478$, `flint.arb` | `20667/100000 = 0.2066700` | Certified here (`+0.0006400` vs `#92`) | — |
| Yi Yu (`doi:10.5281/zenodo.25074864`) | Post-freeze Zenodo preprint (Dec 2026; HTTP 403 here) | `0.20835` | Metadata-only via search | `-0.00168` (disclosed) |

---

## 5. Scope, Limitations, and Reproduction Notes

- **State discovery vs. certification:** Witnesses were discovered using a custom 212-bit quad-double (`QD`) optimizer (`opt_qd.c`, smooth $P=8$ log-Chebyshev envelope), which is completely untrusted. Only `verify.py` (pure Python + `flint.arb`) and the two witness JSON files enter the proof certificate.
- **No explicit $N_0$ or finite-rate bound:** By `arXiv:2609.39747` Theorem 6, positivity of $I_c(\rho, \mathcal{G}_\eta)$ establishes $Q(\mathcal{D}_p) > 0$ at sufficiently large qubit block length $N$, without giving an explicit finite $N_0$.
- **Exact threshold remains open:** The true value of $p_{\mathrm{th}}$ between $0.20667$ (certified here; cf. post-freeze $0.20835$ preprint) and the antidegradability converse $1/4$ remains open. Scaling $M=3$ significantly further encounters exponentially vanishing coherent information ($I_c \sim 10^{-52}$ at $K=478$; heuristic runs at $K=538$ reached $I_c \sim -7.8 \times 10^{-58}$, near the ~64-digit `QD` optimizer ceiling) and requires higher-precision multi-hundred-digit optimization and verification.
- **Independent checks not performed:** No check was run against the official `PC-248` `check.py` schema (which caps $n \le 300$, whereas our witnesses use $K = 357$ and $K = 478$).

---

## 6. Sources Opened and Checked

- R. G. Ahmed, S. Bhalerao, S. Lee, F. Leditzky, D. Leung, L. Schaeffer, and G. Smith, *"A depolarizing choir sings in Gaussian harmony"*, arXiv preprint (2026-09-30; v3 online 2026-11-17): `https://arxiv.org/abs/2609.39747`, `https://arxiv.org/html/2609.39747v1`, and `https://arxiv.org/html/2609.39747v3` (Eq. (1), Eqs. (I.14)–(I.15), Theorems 1, 2, 5, 6, and `p = 0.2029161`, `eta = 0.7294452` verified unchanged in v3).
- Authors' companion repository (`Rabsan/States-achieving-new-lower-bound`): `https://raw.githubusercontent.com/Rabsan/States-achieving-new-lower-bound/main/results/report.json`.
- Physics Commons `PC-248` issue `#92` repository: `https://github.com/Andyi955/physics-commons-pc-248-depolarizing-capacity` (`https://raw.githubusercontent.com/Andyi955/physics-commons-pc-248-depolarizing-capacity/main/README.md`).
- Physics Commons GitHub issues: `#92`, `#99`, `#177`, `#2250`, `#2972` on `https://github.com/OpenRSI-Foundation/physics-commons`.
- A. Krohn-Grimberghe, *"A certified lower bound on the quantum-capacity threshold of the depolarizing channel"*, arXiv (2026-08-16): `https://arxiv.org/abs/2608.15870` (abstract/metadata).
- T. V. Kondra, R. Brinster, H. Kampermann, D. Bruß, et al., *"Sharp Quantum Capacity Thresholds: Exponential Strong Converses for Degradable and Antidegradable Channels"*, arXiv (2026-08-02): `https://arxiv.org/abs/2608.01308` (abstract/metadata).
- H. Mao and K. Fang, *"Quantum capacity of all low-noise channels: exact solution and high orders"*, arXiv (2026-12-13): `https://arxiv.org/abs/2612.20522` (abstract/metadata).
- X. Wang, K. Fang, and R. Duan, *"Semidefinite programming converse bounds for quantum communication"*, arXiv (2017-09-01): `https://arxiv.org/abs/1709.00200` (abstract/metadata).
- R. A. Horn and C. R. Johnson, *Matrix Analysis*, Theorem 4.5.9 (Ostrowski's theorem; standard textbook reference).
- **Post-freeze metadata-only disclosure (HTTP 403 directly, not fetched):** Yi Yu, *"The quantum capacity of the qubit depolarizing channel is positive for $p \le 0.20835$"*, Zenodo (December 2026): `https://doi.org/10.5281/zenodo.25074864` (surfaced via web search only; not inspected or reproduced).
