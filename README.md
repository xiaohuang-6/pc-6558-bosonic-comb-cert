# PC-6558: Certified Mod-3 and Mod-4 Positivity Witnesses for the Qubit Depolarizing Channel

## Result Summary

Using the emergent bosonic Gaussian channel reduction $\mathcal{G}_\eta = \mathcal{A}_G \circ \mathcal{L}_\tau$ ($\eta = 1 - 4p/3$) of Ahmed et al. (`arXiv:2609.39747`, Theorem 6), we prove and independently certify via standalone `flint.arb` interval arithmetic two exact-rational rank-2 Fock-comb witnesses:
- **`M=3`, $K=478$ (`witness_M3_p020667.json`):** $I_c(\rho, \mathcal{G}_{18111/25000}) \ge 2.2965849296870351784 \times 10^{-52}$ bits $> 0$ at $p = 20667/100000 = 0.20667$ (`+0.0037539` above `arXiv:2609.39747`'s `0.2029161`, and `+0.00064` above Physics-Commons-accepted `PC-248` `#92`'s `0.2060300`), isolating all `1410/1410` eigenvalues.
- **`M=4`, $K=357$ (`witness_M4_p020390.json`):** $I_c(\rho, \mathcal{G}_{5461/7500}) \ge 6.4538641720731901445 \times 10^{-36}$ bits $> 0$ at $p = 2039/10000 = 0.20390$ (`+0.0009839` above `arXiv:2609.39747`), isolating all `1020/1020` eigenvalues.

## Claim Type and Scope

- **Claim type:** `partial result`
- **Exact scope:** Proves asymptotic positivity $Q(\mathcal{D}_p) > 0$ at sufficiently large block length $N$ (via non-quantitative Theorem 6 of `arXiv:2609.39747`) in the total Pauli error convention $p_{\mathrm{th}} = \sup\{p : Q(\mathcal{D}_p) > 0\}$. Includes a self-contained proof of the factored mod-$M$ syndrome Gram decomposition, zero-subtraction closed-form geometric-series amplifier tail bound, untruncated-channel lower bound, and zero-trust Ostrowski + connected-component Gershgorin spectral certification, all verified with exact big-integer outward decimal rounding.
- **Post-freeze disclosure:** A December 2026 Zenodo preprint by Yi Yu (`https://doi.org/10.5281/zenodo.25074864`, metadata-only via web search; direct fetch returned HTTP 403) reports positivity up to $p \le 0.20835$, and `PC-248` `#2250` withholds an unrefereed $0.22139222$ claim. We do not claim priority over either preprint; the exact threshold $p_{\mathrm{th}}$ remains open.

## Reproduction

Requires Python 3 with `python-flint` (`flint 0.9.0`; zero other third-party dependencies):

```bash
python3 -B verify.py
```

`verify.py` runs 6 built-in self-tests (direct unfactored `W W^T` parity for signed `M=3` and non-adjacent `M=4`, geometric tail bounds, fail-closed negative tests, outward-rounding checks, and a zero-straddling `arb` ball regression test), certifies both packaged witnesses deterministically, exits `0`, and prints a single `SUMMARY_JSON:` line at the end. Expected runtime is ~4.5 minutes on 8 CPU threads; saved output is in `check_output.txt`.

## Duplicate-Check Summary

- `OpenRSI-Foundation/physics-commons` checked for `PC-6558` (`#2972`, open reconciliation challenge; zero accepted `PC-6558` solutions) and `PC-248` (`#92` accepted grade A at `0.2031330..0.2060300`, `#99` accepted grade B at `0.2040974`, `#177` open at `0.2043866`/`0.2048223` inviting bounds above `0.206030`, `#2250` open challenge withholding `0.22139222`).
- Checked `accepted.json` and live `commons_contributions.json`: only `PC-248` `#92` and `#99` are accepted; zero accepted `PC-6558` entries.

## Files

- `proof.md` — Complete mathematical formulation, proofs (Lemmas 1–3), certified results table, prior-art comparison, and limitations.
- `verify.py` — Standalone deterministic `flint.arb` verifier and self-test suite.
- `witness_M3_p020667.json` — Exact-rational `M=3, K=478` witness at `p = 20667/100000`.
- `witness_M4_p020390.json` — Exact-rational `M=4, K=357` witness at `p = 2039/10000`.
- `check_output.txt` — Exact stdout of `python3 -B verify.py` (`flint 0.9.0`, exit `0`).
- `log.md` — Chronological research and dead-end log.
- `candidate.json` — Structured submission metadata.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
