# Step 3A exact elementary verifier audit — 22 December 2026 UTC

**VERDICT: BUGS FOUND & FIXED; FULL EXECUTED REPLAY PASSED.** All 1,205 Gordon-Open elementary rows, exactly 23 positive controls, and all 1,228 corresponding AddressSanitizer/UBSan checks passed. No Step 3B/3C computations were rerun in this phase. The C verifier is supplied as corrected source; the archived Python cells and JSON reports are byte-for-byte unchanged.

## Input integrity and environment

The uploaded ZIP SHA-256 is `93b539de0a487554475a03e78bf0363450f0c4a24dfa1b45d921875e73f76edb` (matched). Its members, with byte sizes, were:

| Member | Bytes |
|---|---:|
| prime_order_gordon_open_exclusions_v5_1227.csv | 37353 |
| gsi_100k_4_schmidt_exclusions.csv | 163 |
| k31_k43_vecs.json | 1495 |
| k31_k43_ckpt.jsonl | 5360 |
| step3b_nf_report.json | 5533 |
| step3c_k31_k43_report.json | 4561 |
| verify_elem.c | 21315 |
| verify_svp_nf.py | 25946 |
| verify_step3c_exact.py | 29604 |
| step3b_exact_report.json | 5594 |
| verify_svp_nf_exact.py | 28742 |
| SHA256SUMS.txt | 995 |

The canonical Step 3C cell was absent from this ZIP but was supplied separately as `step3c_colab_cell(1).py`; its SHA-256 matched the earlier audited cell (`52aefa40cb24f7e2bd86711ab058097d7f63c884c2e0ccdb802a6fe644abccff`). The 11 entries listed in the input ZIP’s own SHA256SUMS.txt also matched. All eight specified pinned hashes (archive, 2 CSVs, primary vector JSON, Step 3C report, secondary Colab Step 3B report, canonical Step 3B cell and canonical Step 3B report) matched. The two Step 3B JSON reports have identical single-prime and compositum record arrays on all 25 rows; they differ in report-level metadata and resulting byte hashes.

- Linux amd64, GCC **14.2.0 (Debian 14.2.0-19)**, Python **3.13.5**; compilation with `gcc -O2 -Wall -Wextra -Werror -o /tmp/verify_elem verifiers/verify_elem.c -lm` succeeded on both the original and final source with no warnings. GP was not necessary for Step 3A; the earlier Step 3B/3C audits record GP 2.15.4.
- Original C SHA-256: `b8bbab5c77c42a904c0569e1ccd1c9955b73178856cc3baf3e6096143a3ff8b0`.
- Corrected C SHA-256: `39f8f54e5d5b6ebb7fe9c2589a07e9edc203b240f482578636a910bd46da8dda`.

## Executed tests

| Category | Expected | Final verified result |
|---|---:|---:|
| 3coset_orbit | 1114 | 1114 KILLED_ORBIT |
| f*_moment_orbit_killed | 52 | 52 KILLED_MOMENT_ORBIT |
| joint_orbit_killed | 20 | 20 KILLED_JOINT_ORBIT |
| joint_norm_killed | 13 | 13 KILLED_JOINT_NORM |
| f6_cyclo_killed | 6 | 6 KILLED_CYCLO |
| Total | 1205 | 1205 |

Each of the 1,227 input rows was checked for distinct v, exact v=4p−1 and primality by trial division; 22 SVP/compositum rows excluded from the C replay. Every printed row matched the corresponding command, and all 1,205 output records were byte-for-byte identical to the original verifier. All 23 controls survived the necessary-condition tests: Singer v=1023 (multiplier 2, order 256, C mode q=31), three previously checked necessary-condition survivors (v=126291 q=11, v=579867 q=283 and v=599571 q=31 in 3/F/F modes), and all 19 qualifying Paley prime-v cases with p<500, odd multiplier order and f in {2,6}. The three necessary-condition survivors are not claimed difference sets. An exploratory stronger cyclotomic control on large survivor cases was stopped rather than treated as evidence; the final 23 controls use their declared necessary-condition tests.

- End-to-end log: `reports/step3a_c_replay.log`; final optimized replay and positive controls both exited 0 (2.619834 s and 0.009276 s respectively). The README reproduction code was also executed successfully (1,205 + 23). CITATION.cff passed validation against the official CFF 1.2.0 JSON schema.
- Independent C unit harness: integer square roots from 0 through LLONG_MAX, exact squares near the limit and adjacent values; bitset shifts across 63/64/65-bit boundaries, zero and over-limit shifts compared against scalar DP; duplicate-valued lexicographic permutation count 12; multiplicative orders for all prime q<300, compared with direct iteration. All passed.
- Negative CLI cases: negative multiplier, oversized q, missing token and overflowed decimal integer all rejected with nonzero exit.
- ASan+UBSan compilation at -O1 first reported a conservative possible null-string printf warning under -Werror; added explicit null-verdict guard. Final compile passed. First instrumented execution produced all 1,228 records but LSan failed in the sandbox's tracing environment. Re-executed with only leak detection disabled (`ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1`): exit 0, empty stderr, all 1,228 records identical. Address and undefined-behavior checks remained enabled. There is no dynamically allocated C heap storage in this source.
- Tested the original joint core with the optional q=3 B mod 3 prune disabled on a diagnostic copy: all 33 joint verdicts identical. The final source now computes both strict and conservative joint tests before crediting an exclusion, so none of the published 1,205 rows relies on a separate unproved B mod 3 rule.

## Bugs and repairs

1. **CLI / integer domain:** original scanf loop could exit successfully on malformed lines, and negative t could produce a negative modulo index. Very large q also could make trial division unbounded/overflow. Replaced CLI parsing by range-checked strtoll, explicit input token count and nonzero failure exits; bounded v,t,q at call entry, made primality loop use d<=n/d. Valid row commands are unchanged.
2. **Budget lifetime:** original DFS reset the 50,000,000-node budget for each u0. A single row could run many times the advertised cap. Now one cumulative 50M-node cap per row, early stop and BUDGET/exit 2 on exhaustion. No selected row exhausted the tightened budget.
3. **Array guards:** added explicit candidate capacity and bitset index assertions. Kept all original field/coset/moment checks. No mathematical filter removed to create a pass.
4. **B mod 3:** the source had a q=3-specific pruning condition without a proof in the supplied package. Its standalone strict-only outcome is now UNRESOLVED_BMOD3, not a certified exclusion. For joint mode both strict and larger unfiltered marginal candidate sets are tested; only an exclusion of the larger set is credited. This strengthens the evidence threshold without weakening any original assertion. No selected row depended on the extra prune.
5. **Null verdict / reporting:** explicit guard eliminates the sanitizer-build warning; flushing each line prevents hidden progress. Invalid/unknown statuses cannot look like an entirely successful process.

## Mathematical / bounds audit (static reasoning plus tests above)

The accepted domain is v<800000, 0<t<v, valid prime q dividing v, and gcd(t,v)=1. For selected rows t=p; the diagnostic Singer control intentionally has t=2. p fixed-translate justification and exact necessary conditions are derived in the technical note.

- All orbit indices remain in [0,v), since bounded positive t is invertible modulo v. Products t*b < 6.4e11 fit signed 64-bit; modular power and large quadratic comparisons use __int128. With q>=3, U<=266666, so the largest bitset needs at most 4167 words <4200. f<=24 means MAX_COSETS=25 covers zero plus all f nonzero classes. F-mode q>=5 gives U<160000, within the 260000-candidate array even before the explicit guard.
- isqrt64 computes an approximate starting square root only, then corrects with exact 128-bit comparisons. For nonnegative signed 64-bit x, the candidate is at most about 3.04e9 and conversion/adjustment safe. All callers use nonnegative square radicands after tests. Norm multiplications on the bounded v domain fit; q1*q2 <= v² < 6.4e11 before divisibility, and actual joint factors divide v. D2 calculations are in 128 bits; the cast of (f−1)D2 to 64 bits is bounded by a loose (f−1)fQ < 9e13. Integer moment radius limits err outward, then exact inequalities prune.
- The 2,048 u0 slots suffice: the interval has width <= 2sqrt(p)+O(1) < 910. The 512 norm-solution arrays are assertion guarded; an unexpected capacity hit aborts rather than excludes. All fixed arrays were exercised for the pinned rows without ASan/UBSan diagnostics.
- Descending bitset update prevents reusing a multiplier orbit; all class cardinalities are checked. Sorted repeated-value DFS chooses/omits each candidate, with exact min/max, Cauchy and secant bounds. Recursion depth is bounded by candidate interval width plus f (indeed D2 <= f²p/q, hence fewer than about 910 values). Lexicographic permutations enumerate every ordering with fixed minimum at index 0; multiplicative cyclic rotation permits this without loss, because all six offset autocorrelations are checked. The W=0 and W!=0 joint branches cover all integer norm solutions by the factorization derived in the note.
- A timeout, cap, malformed input or unmet assumption is not an exclusion. None occurred on the final selected rows. This is a C execution audit plus paper argument, not a Lean kernel proof. No independent manual proof of every external catalogue's historical completeness or all wider prime/composite parameters is claimed.

## Scope

1,205 elementary Gordon-Open rows were actually replayed here. The 345 additional Gordon-No rows from the prior Colab work were not replayed here and are not part of the 1,205-row log. The upstream catalogue row membership and statuses were independently rechecked from all three exact hashed snapshots. Step 3B/3C archived reports retain their own provenance. No Lean files were created or modified.
