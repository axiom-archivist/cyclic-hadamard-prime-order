# Draft for Dan Gordon (not sent)

Subject: Reproducible exclusions for 1,227 cyclic prime-order catalogue entries

Dear Dr. Gordon,

I've assembled a table of exclusion witnesses for the 1,227 cyclic Hadamard difference-set entries of prime order marked Open in your pinned ds.json snapshot (commit 83606cdf94d4409c849c44ebe6d69eadcc4385d4, v ≤ 749,999). The archive includes the exact parameter table, C verifier for 1,205 elementary rows, and PARI/GP exact rational lattice enumerations for the remaining 22. Four separate Schmidt rows already marked No are included as controls.

The checks use necessary multiplier quotient and orbit conditions; the SVP enumeration is cross-checked against qfminim within PARI/GP, not a second CAS or a Lean proof. All 1,205 elementary entries, all 25 Step 3B rows (including the four Schmidt controls), and the final degree-36 Step 3C case have execution receipts. The 1,227 count is catalogue-relative; I make no claim that every individual exclusion was previously unknown. I would welcome your review of the evidence and any guidance on suitable status citations.

Repository (once public): https://github.com/axiom-archivist/cyclic-hadamard-prime-order

Best regards,  
Yassir Essai
