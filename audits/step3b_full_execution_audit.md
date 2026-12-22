# Step 3B exact Colab execution audit (2026-12-22 UTC)

**Verdict: BUGS FOUND & FIXED — FULL REPLAY PASSED (25/25).** The replacement is a single complete cell, not a patch to an existing verifier. All 25 selected rows were replayed using the original hash-pinned inputs, with exit code 0.

## Full replay receipt (new execution, 2026-12-22)
- Archive SHA-256: `9f2567dbc0b99774aa54bea88fba4bf9b842bff76f4910baf59028cdd5c8b6b4` — matched.
- prime_order_gordon_open_exclusions_v5_1227.csv SHA-256: `4f96b29773c5c40a777b750aaf1bb4ecb27b0a44d6bf8a4d263c500ec9b37ff9` — matched.
- gsi_100k_4_schmidt_exclusions.csv SHA-256: `73805adba94249b2bd51ba7191118646a2da52bf55e8d3dad663b352d1bbb808` — matched.
- Exact replacement SHA-256: `fd4d3cbd3593a7d0e0fb28594c8125ebc912b15135c9e38723f406f07a65b2d7`. Executed the same full cell with only the absolute Colab directory redirected to an isolated cloud workspace; no mathematics or inputs modified.
- **25/25, 7.66 seconds (worker-reported elapsed), exit code 0.** 21 NORM_KILLED, 2 ORBIT_KILLED, 2 COMP_NORM_KILLED; 1,106 selected-row ideal/mask representatives (excluding control and auxiliary marginal runs). Exact rational LDL enumeration and qfminim matched throughout.
- Independently parsed the JSON and original CSVs: exactly 23 single-prime and 2 compositum rows, 25 distinct v values, matching p, witness and verdict for every row. No v=169291 included. Both compositum integer hit counts were 0.
- JSON SHA-256: `a4e670c3b4d32ebf272230e17e1e4d71266c79bab507d6c7fc13b8d77e5859f9`; 5,948 bytes.
- Complete unedited merged stdout/stderr is attached separately. The final Google module message is the expected non-Colab download fallback, after successful verification and report creation; not a verifier error.
- No Step 3A or Step 3C run was performed. No assertion, bound, hash check, precision setting or certification was loosened.

## Environment and executed checks
- Linux amd64; Python 3.13.5; PARI/GP 2.15.4 (also checked the original controls under 2.15.2); GCC 14.2.0 available. No C/C++ embedded and no compilation needed. The cloud runtime is not Colab itself.
- Parsed the original outer Python and its entire embedded Python worker. Parsed replacement and ran the replacement through its outer entry point in smoke mode, changing only the local test fixture's path and smoke flag. GP flat-brace checks, assigned-name checks and planted error detection passed.
- The four original brute-force LDL controls gave 4, 3, 8, 0 vectors up to sign. Added skew form [[101,10],[10,1]] at bound 2, with 4 sign representatives. Non-PD and cap controls passed. Independently checked 47 deterministic random positive-definite 2D forms using exact coordinate bounds from inverse Gram diagonals; all matched GP exact enumeration.
- Paley v=43: eight ideal masks, eight norm vectors, eight valid quotient candidates; SURVIVED as expected.
- Control v=126291, q=11: two single-prime masks, two vectors and two valid marginals; compositum four masks, 12 vectors, 24 integer-matrix hits. Positive control survived as intended.
- Degree-18 orbit branch q=127, p=1429, v=5715: 30 orbit representatives, zero vectors. Independently executed all 512 masks (orbit reduction disabled in test only): zero vectors. Both exact and GP routine agreed on every tested ideal.
- The two higher composite values discussed by the source were explicitly tested with all candidate degree-six q values inferred from their factorizations. These are bounded real arithmetic runs, **the full replay subsequently verified the pinned witness fields 3*283 and 3*31; 3*307 was an additional bounded control**:

| v | p | q | single-prime masks | unfiltered integer marginals | comp masks | comp vectors | int hits |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 579867 | 144967 | 283 | 8 | 2 | 64 | 12 | 0 |
| 599571 | 149893 | 31 | 8 | 8 | 64 | 192 | 0 |
| 599571 | 149893 | 307 | 8 | 2 | 64 | 12 | 0 |

All three were executed under GP 2.15.4 with the original worker and the fixed worker. All exact norm tests and cross-checks passed.
- Rejected malformed vector count, short vector, duplicate DONE line, invalid arithmetic row, missing CSV and wrong SHA-256. Planted one-second overall timeout killed a sleeping child, printing its log and exception. Smoke mode never creates a 25-row report.

## Bugs and fixes
1. The original cell picks the first ZIP in filesystem order and extracts the entire archive over /content. A stale or wrong ZIP can crash or overwrite unrelated files. Replacement selects hash-matching CSV members only, handles nested member paths, never extracts unrelated members, preserves both exact hashes and fails closed on missing or mismatched inputs. Existing wrong-hash files are still rejected. Actual Colab upload UI could not be exercised.
2. Subprocess GP timeouts are per group, not a total cell budget. The outer verifier has no overall timeout, and the original wrapper can hide output. Replacement streams live output, retains a fresh log, prints a heartbeat during quiet work and caps the entire verifier process group at 3,600 seconds. Existing individual GP timeouts and arithmetic precision are unchanged; the extra cap can stop a slow run without implying an exclusion. GP installation has a separate 300-second timeout.
3. The original worker's single-prime output parser trusts a DONE count without checking it against emitted vectors; silently accepts repeated DONE markers or wrong vector lengths. Replacement validates exact NF marker, dimensions, unique complete records, counts and mask count limits, and rejects unexpected stdout. Compositum parser similarly checks structure. GP stderr checks retained.
4. The original independent brute-force unit-test helper assumes every coordinate is bounded by sqrt(bound). That is not generally valid for PD Gram matrices (e.g. (1,-10) has norm 1 under the skew form above). Original four test forms happen to satisfy the needed bound. Replacement uses determinant/trace^(n-1) as a rigorous lower eigenvalue bound and adds the skew case. This changes only the test oracle, not the actual mathematical enumerator.
5. Arithmetic prerequisites (prime p/q, v=4p-1, q|v, odd multiplicative order, exact even f) were implicit in the hashed rows. Replacement asserts them, plus distinct 25 v values, correct 3*q compositum factors and p ≡ 1 mod 3. It verifies conjugation involutions and the Galois permutation commuting with conjugation before reducing masks. Any failed prerequisite is a blocker, not a nonexistence result.
6. Original main checks the hashes only in the outer cell. Replacement also checks them in the worker when invoked directly. JSON is written atomically only after all 25 reported rows pass; records the exact input hashes and tool versions. Wrapper requires a fresh report after success, preventing a stale JSON from being downloaded as a new result.

## Mathematical audit (static derivation except controls above)
- For prime p, the cyclic multiplier reduction to a p-fixed translate needs the usual prime-power multiplier theorem and gcd(k,v)=1. The latter holds: 2k-v=-1. The cell is a verifier of the reduced problem, not a standalone proof of the multiplier theorem. The upstream theorem and its hypotheses should appear in any publication.
- A character quotient has alpha*conjugate(alpha)=p. In a CM field of degree f in which p splits completely, exactly one prime ideal from each conjugate pair divides the principal ideal. The integral trace form Tr(alpha*conjugate(alpha)) is f*p for a solution. Its positivity and AM–GM explain the short-vector bound; all candidates with equality are checked in the number field. The existing lattice bound f*p+1, max-vector cap 2000, exact rational LDL search and qfminim equality checks are retained.
- For a positive-definite LDL form, descending-coordinate enumeration uses exact rational remaining radius, integer square root, inclusive ceil/floor endpoints, and canonical sign by rightmost nonzero coordinate. Zero is excluded. LLL transformations are checked unimodular; no floating-point-only completeness claim is introduced.
- Galois reductions apply to the single-prime exclusion test because the quotient integrality, mass and orbit constraints are invariant under cyclic coset permutation. Compositum tests use all masks, not reduced candidates. Under these assumptions, the sign loops restore the needed +/- possibilities.
- In single-q reconstruction, u0=(k-d*sum(c))/q, w=u0+c, and the second moment k+(v/q-1)*lambda are necessary. The multiplier cycle subset-sum bitsets enforce per-residue-class attainability. The mod-3 marginal equation A²+3B²=4p follows from the cubic-root character norm. Composite reconstruction checks integrality and bounds against ALL unfiltered q-marginals; it need not prove sufficiency to exclude when zero hits exist. Keeping even a spurious candidate cannot falsely exclude a real solution. No bound, certification, precision, hash, vector limit, or original mathematical assertion was removed or relaxed.
- The full replay verified the exact selected 25 rows in the supplied pinned CSVs, but does not establish the entire 1,227-row headline or the completeness of the upstream database classification.

## How to run
Paste the complete companion step3b_colab_cell.py into one Colab cell. Default SMOKE_ONLY=False runs the full pinned 25-row replay. For smoke only set True; no CSVs needed. The supplied original ZIP was successfully replayed internally; no repeated Colab run is necessary unless a separate local reproduction is desired. If the 3,600-second deadline fires, preserve the log and do not label the run complete.
