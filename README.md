# Prime-order cyclic Hadamard difference-set catalogue exclusions

Yassir Essai ([axiom-archivist](https://github.com/axiom-archivist)) · Phase 1 computational archive · 22 December 2026

This overlay accompanies a table of necessary-condition exclusions for cyclic (4p−1, 2p−1, p−1) difference sets with p prime. The 1,227 rows exactly match the cyclic prime-order Hadamard entries marked Open in a pinned La Jolla Difference Set Repository snapshot through v=749,999. Four Schmidt exclusions already marked No in that snapshot are included separately for cross-checking. This is a reproducible catalogue-relative result, not a proof of the full Song–Golomb conjecture or a claim of novelty for each row.

## Verification status

- Elementary C tier: 1,205 Gordon-Open rows independently replayed in this archive, and 23 positive controls. All passed GCC 14.2.0 strict compilation and AddressSanitizer/UBSan (leak detector unavailable in sandbox). The previously reported Colab elementary total of 1,550 adds 345 already-No Gordon cases; those additional 345 were not replayed here.
- Exact Step 3B: 25 rows (21 Gordon-Open, four Schmidt cross-checks) using PARI/GP 2.15.4 exact rational LDL enumeration checked against qfminim. All passed; canonical report and secondary Colab report contain identical row arrays.
- Exact Step 3C: v=169,291, p=42,323, degree-36 compositum, 7,328 ideal orbit representatives, exact norm-vector set equality with the primary run and zero integer reconstruction hits. Earlier Colab report archived; not replayed in this Phase 1 run.
- Scope totals: 1,205+21+1=1,227 Gordon-Open rows, and 1,106+7,328=8,434 selected-row SVP lattice representatives. No separate CAS or Lean-kernel verification of SVP is claimed.

[Technical note](paper/technical_note.md) | [Step 3A audit](audits/step3a_c_audit.md) | [Step 3B audit](audits/step3b_full_execution_audit.md) | [Step 3C audit](audits/step3c_execution_audit.md)

Lean 4.35.0 formalization for the elementary tier is in progress for Phase 2. This overlay intentionally contains no Lean files, Lake metadata, comparator or LICENSE; retain the repository template's separate Apache-2.0 LICENSE. AI assistance was used for code auditing and documentation; machine outputs and input provenance are recorded explicitly.

## Reproduce

Start in the directory containing this README, in a clean checkout of the overlay. The checksum manifest pins the archived bytes (report hashes from different successful executions may differ due to timing or versions).

```sh
sha256sum -c SHA256SUMS.txt
gcc -O2 -Wall -Wextra -Werror -o /tmp/verify_elem verifiers/verify_elem.c -lm
```

The following Python 3 script constructs and replays exactly the 1,205 elementary commands and 23 controls, checks command identity and expected verdict, and prints the actual C stdout. It never counts BUDGET, SURVIVED, ERR_ or UNRESOLVED as exclusions. The 345 additional already-No cases are not inputs to this procedure.

```python
import csv, math, collections, subprocess, time
def prime(n):
    return n >= 2 and all(n % d for d in range(2, math.isqrt(n)+1))
def order(a,q):
    x=1
    for d in range(1,q):
        x=x*a%q
        if x==1: return d
    raise AssertionError((a,q))
rows=list(csv.DictReader(open("data/prime_order_gordon_open_exclusions_v5_1227.csv")))
assert len(rows)==1227 and len({r["v"] for r in rows})==1227
jobs=[]; expected=[]; counts=collections.Counter()
for r in rows:
    v,p=int(r["v"]),int(r["p"]); m,w=r["method"],r["witness"]
    assert v==4*p-1 and prime(p)
    if "svp" in m or m=="comp_norm_killed": continue
    if m=="3coset_orbit":
        mode,q1,q2,verdict="3",int(w),0,"KILLED_ORBIT"
    elif m.endswith("_moment_orbit_killed"):
        mode,q1,q2,verdict="F",int(w),0,"KILLED_MOMENT_ORBIT"
    elif m=="f6_cyclo_killed":
        mode,q1,q2,verdict="C",int(w),0,"KILLED_CYCLO"
    elif m in ("joint_orbit_killed","joint_norm_killed"):
        q1,q2=map(int,w.split("*")); mode="J"
        verdict="KILLED_JOINT_ORBIT" if m.startswith("joint_orbit") else "KILLED_JOINT_NORM"
    else: raise AssertionError(r)
    assert prime(q1) and v%q1==0
    if q2: assert prime(q2) and v%q2==0
    jobs.append((mode,v,p,q1,q2)); expected.append(verdict); counts[verdict]+=1
assert counts=={"KILLED_ORBIT":1114,"KILLED_MOMENT_ORBIT":52,
                "KILLED_JOINT_ORBIT":20,"KILLED_JOINT_NORM":13,"KILLED_CYCLO":6}
assert len(jobs)==1205
controls=[("C",1023,2,31,0),("3",126291,31573,11,0),
          ("F",579867,144967,283,0),("F",599571,149893,31,0)]
for p in range(2,500):
    q=4*p-1
    if prime(p) and prime(q):
        d=order(p,q); f=(q-1)//d
        if d%2 and f in (2,6):
            controls.append(("3" if f==2 else "C",q,p,q,0))
assert len(controls)==23
for label,group,result in [("rows",jobs,expected),("controls",controls,["SURVIVED"]*23)]:
    lines=[" ".join(map(str,j)) for j in group]
    start=time.monotonic()
    proc=subprocess.run(["/tmp/verify_elem"],input="\n".join(lines)+"\n",
                        text=True,capture_output=True,timeout=120)
    print(proc.stdout,end=""); print(proc.stderr,end="")
    print(label, "exit",proc.returncode,"elapsed",time.monotonic()-start)
    assert proc.returncode==0 and not proc.stderr
    records=proc.stdout.splitlines(); assert len(records)==len(lines)
    assert all(rec==line+" "+status for rec,line,status in zip(records,lines,result))
print("ALL 1205 ROWS + 23 CONTROLS PASS")
```

For Step 3B/3C use a fresh Google Colab CPU runtime with Python 3.13 and PARI/GP 2.15.4. Upload the three files from `data/` to `/content/`, and upload both canonical cells to `/content/` (do not modify them). Verify their hashes against the manifest before upload. If the runtime has a different GP version, record that version rather than claiming an exact environment match.

```python
# In Colab, with all named files uploaded in /content:
!gp --version-short
!python3 -u /content/step3b_colab_cell.py
!python3 -u /content/step3c_colab_cell.py
```

Install GP first if needed (`!apt-get -qq update && apt-get -qq install -y pari-gp`); Step 3C also requires NumPy. Both cells default to full verification and enforce their own bounds/timeouts and pinned input hashes. The original Step 3C optional backup ZIP step may print that optional legacy files are absent; this does not affect the canonical report creation. Do not mix old checkpoints or report bytes into a new run. The source `verifiers/verify_svp_nf_exact.py` is the **earlier Colab worker for reference**, not a substitute for the corrected canonical Step 3B cell. Use the cell for reproduction. Compare 25 row arrays with the archived reports and the Step 3C canonical vector sets/zero-hit verdict with the archived report, rather than requiring timestamps or timing metadata to match byte-for-byte.

## Data and citation

See section 7 of the technical note for independently verified exact upstream snapshot digests and direct source URLs. See `CITATION.cff` for provisional citation metadata. The repository URL is a placeholder until the author publishes it; no DOI is claimed. The overlay has not been pushed or deposited.
