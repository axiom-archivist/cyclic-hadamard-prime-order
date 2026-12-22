# Paste this entire file into a single Google Colab Python cell.
# False: full Step 3C, requires the original hash-matching primary JSON.
# True: test field setup, all mask orbits and three worker masks only.
SMOKE_ONLY = False

import hashlib
import os
import shutil
import signal
import subprocess
import sys
import time
import zipfile
from pathlib import Path

if shutil.which("gp") is None:
    raise RuntimeError("Install PARI/GP first: !apt-get -qq update && apt-get -qq install -y pari-gp")

script_3c = r'''
import concurrent.futures, hashlib, json, os, re, shutil, subprocess, tempfile, time
from pathlib import Path
from math import gcd
import numpy as np

V_VAL = 169291
P_VAL = 42323
K_VAL = 2 * P_VAL - 1
LAM_VAL = P_VAL - 1
Q1, F1, D1 = 31, 6, 5
Q2, F2, D2 = 43, 6, 7
DEG_F, HALF_R, U12 = 36, 18, 127

def factor_distinct(n):
    res, d = [], 2
    while d * d <= n:
        if n % d == 0:
            res.append(d)
            while n % d == 0: n //= d
        d += 1 if d == 2 else 2
    if n > 1: res.append(n)
    return res

def prim_roots_minmax(q):
    phi = q - 1
    pf = factor_distinct(phi)
    lo = next(g for g in range(2, q) if all(pow(g, phi // r, q) != 1 for r in pf))
    hi = next(g for g in range(q - 1, 1, -1) if all(pow(g, phi // r, q) != 1 for r in pf))
    return lo, hi

EXACT_GP = r"""{
audit_enum_walk(aa_u, aa_d, aa_k, aa_v, aa_rem, aa_hits) =
  my(aa_n=#aa_d, aa_s, aa_den, aa_num, aa_rad, aa_lo, aa_hi, aa_y, aa_cost);
  if(aa_k == 0,
    if(aa_v != vector(aa_n),
      listput(aa_hits, aa_v~);
      if(#aa_hits > 200, error("exact enumeration exceeds the original 200-column cap"));
    );
    return(aa_hits);
  );
  aa_s=sum(aa_j=aa_k+1, aa_n, aa_u[aa_k,aa_j]*aa_v[aa_j]);
  aa_den=denominator(aa_s);
  aa_num=numerator(aa_s);
  aa_rad=sqrtint(floor(aa_rem*aa_den^2/aa_d[aa_k]));
  aa_lo=ceil((-aa_rad-aa_num)/aa_den);
  aa_hi=floor((aa_rad-aa_num)/aa_den);
  if(aa_k == aa_n || sum(aa_j=aa_k+1,aa_n,abs(aa_v[aa_j])) == 0, aa_lo=max(aa_lo,0));
  for(aa_y=aa_lo,aa_hi,
    aa_v[aa_k]=aa_y;
    aa_cost=aa_d[aa_k]*(aa_y+aa_s)^2;
    aa_hits=audit_enum_walk(aa_u,aa_d,aa_k-1,aa_v,aa_rem-aa_cost,aa_hits);
  );
  aa_hits;
};
{
audit_enum(aa_g, aa_b) =
  my(aa_n=matsize(aa_g)[1], aa_u=matid(matsize(aa_g)[1]), aa_d=vector(matsize(aa_g)[1]), aa_h, aa_ml);
  for(aa_i=1,aa_n,
    aa_d[aa_i]=aa_g[aa_i,aa_i]-sum(aa_k=1,aa_i-1,aa_d[aa_k]*aa_u[aa_k,aa_i]^2);
    if(aa_d[aa_i]<=0,error("non-positive exact LDL pivot"));
    for(aa_j=aa_i+1,aa_n,
      aa_u[aa_i,aa_j]=(aa_g[aa_i,aa_j]-sum(aa_k=1,aa_i-1,aa_d[aa_k]*aa_u[aa_k,aa_i]*aa_u[aa_k,aa_j]))/aa_d[aa_i];
    );
  );
  if(aa_u~*matdiagonal(aa_d)*aa_u != aa_g,error("exact LDL identity failed"));
  aa_h=audit_enum_walk(aa_u,aa_d,aa_n,vector(aa_n),aa_b,List());
  aa_ml=matrix(aa_n,#aa_h,aa_i,aa_j,aa_h[aa_j][aa_i]);
  aa_ml;
};
{
audit_sign(aa_v) =
  forstep(aa_i=#aa_v,1,-1,if(aa_v[aa_i]!=0,return(sign(aa_v[aa_i])*aa_v)));
  error("zero vector in nonzero enumeration");
};
{
audit_checked_min(aa_g,aa_b) =
  my(aa_approx=qfminim(aa_g,aa_b,200),aa_exact,aa_as,aa_es);
  if(aa_approx[1]>400 || aa_approx[1]!=2*matsize(aa_approx[3])[2],error("original enumeration cap or count violated"));
  aa_exact=audit_enum(aa_g,aa_b);
  aa_as=Set(vector(matsize(aa_approx[3])[2],aa_i,audit_sign(aa_approx[3][,aa_i])));
  aa_es=Set(vector(matsize(aa_exact)[2],aa_i,audit_sign(aa_exact[,aa_i])));
  if(aa_as!=aa_es || #aa_es!=matsize(aa_exact)[2] || #aa_es*2!=aa_approx[1],error("floating and exact enumeration disagree"));
  [aa_approx[1],aa_approx[2],aa_exact];
};
"""

def to_gp_mat(mat):
    return "[" + "; ".join(",".join(str(x) for x in row) for row in mat) + "]"

SETUP_GP_TMPL = r"""default(realprecision, 150);
default(parisizemax, 512*1024*1024);
{
extract_eta(z) =
  my(P = lift(z), c0 = polcoef(P, 0), cv, rr);
  cv = vector(f, j, rr = reps_q[j]; if(rr == q - 1, -c0, polcoef(P, rr) - c0));
  if(sum(j = 1, f, cv[j] * eta_y[j]) != z, print("ERR_EXTRACT"); quit(1));
  cv;
};
{
q = __Q__; f = __F__; g = __G__; dq = (q - 1) \ f; r = f \ 2;
p = __P__;
Phi = polcyclo(q, 'y);
eta_y = vector(f);
reps_q = vector(f, j, lift(Mod(g, q)^(j - 1)));
for(j = 1, f,
  s = 0;
  for(t = 0, dq - 1,
    ex = lift(Mod(g, q)^(j - 1 + f * t));
    s += 'y^ex;
  );
  eta_y[j] = Mod(s, Phi);
);

V = matrix(f, f);
cur = Mod(1, Phi);
for(m = 1, f,
  V[, m] = extract_eta(cur)~;
  cur *= eta_y[1];
);
detV = abs(matdet(V));
if(detV == 0 || detV % p == 0, print("ERR_DETV"); quit(1));
W = V^(-1);
cf = -W * extract_eta(cur)~;
if(denominator(cf) != 1, print("ERR_CF"); quit(1));
T = 'x^f + Polrev(Vec(cf), 'x);
if(T != polsubcyclo(q, f, 'x), print("ERR_POLSUB"); quit(1));

d = denominator(W);
if((d^f) % detV != 0, print("ERR_DIVD"); quit(1));
det_dW = (d^f) \ detV;
H = mathnfmodid(d * W, d);
if(vecprod(vector(f, i, H[i, i])) != det_dW, print("ERR_HNF"); quit(1));
bas = vector(f, j, Polrev(Vec(H[, j] / d), 'x));

nf = nfinit([T, bas]);
if(nf.sign != [0, r], print("ERR_SIGN"); quit(1));
if(nf.disc != (-1)^r * q^(f - 1), print("ERR_DISC"); quit(1));
if(nfcertify(nf) != [], print("ERR_CERT"); quit(1));

M_zk = matrix(f, f, i, j, polcoef(nf.zk[j], i - 1));
Z2E = V * M_zk;
if(denominator(Z2E) != 1 || abs(matdet(Z2E)) != 1, print("ERR_Z2E"); quit(1));
E2Z = Z2E^(-1);
P_eta = vector(f, j, Polrev(Vec(W[, j]), 'x));
gal_tau = P_eta[r + 1];
for(j = 1, f,
  if(nfalgtobasis(nf, nfgaloisapply(nf, gal_tau, P_eta[j])) != E2Z[, (j - 1 + r) % f + 1],
    print("ERR_TAU_ACT"); quit(1));
);

T2 = matrix(f, f);
for(i = 1, f,
  for(j = i, f,
    val = nfelttrace(nf, nfeltmul(nf, E2Z[, i], E2Z[, (j - 1 + r) % f + 1]));
    if(denominator(val) != 1, print("ERR_T2INT"); quit(1));
    T2[i, j] = val;
    T2[j, i] = val;
  );
);
if(qfsign(T2) != [f, 0], print("ERR_T2POS"); quit(1));

/* Extract homomorphism O_K -> F_p directly from polrootsmod(T, p) */
rts = polrootsmod(T, p);
if(#rts != f, print("ERR_RTS ", #rts); quit(1));
r0 = Mod(lift(rts[f]), p);
ev = vector(f, j, lift(subst(P_eta[j], 'x, r0) * Mod(1, p)));
if(vecsum(ev) % p != p - 1, print("ERR_EVSUM"); quit(1));
for(i = 1, f,
  for(j = i, f,
    pr_ij = extract_eta(eta_y[i] * eta_y[j]);
    if(Mod(ev[i] * ev[j], p) != Mod(sum(l = 1, f, pr_ij[l] * ev[l]), p),
      print("ERR_HOM ", i, " ", j); quit(1));
  );
);
shifts = vector(f, sh, vector(f, j, ev[(j + sh - 2) % f + 1]));
if(#Set(shifts) != f, print("ERR_DUP_SHIFT"); quit(1));

print1("EV");
for(j = 1, f, print1(" ", ev[j]));
print("");
for(i = 1, f,
  print1("T2ROW");
  for(j = 1, f, print1(" ", T2[i, j]));
  print("");
);

/* Enumerate ALL 2^r norm-p vectors in O_K via idealprimedec */
prs = idealprimedec(nf, p);
if(#prs != f, print("ERR_SPLIT"); quit(1));
hnfs = vector(f, i, idealhnf(nf, prs[i]));
conj_i = vector(f);
for(i = 1, f,
  ch = idealhnf(nf, nfgaloisapply(nf, gal_tau, prs[i]));
  ci = 0;
  for(j = 1, f, if(hnfs[j] == ch, ci = j; break));
  if(ci == 0 || ci == i, print("ERR_CONJ"); quit(1));
  conj_i[i] = ci;
);
pairs = List();
for(i = 1, f, if(i < conj_i[i], listput(pairs, [i, conj_i[i]])));
if(#pairs != r, print("ERR_PAIRS"); quit(1));

pR = p^r;
bnd = f * p + 1;
one_p = nfalgtobasis(nf, p);
for(m = 0, 2^r - 1,
  Id = matid(f);
  for(a = 1, r,
    Id = idealmul(nf, Id, prs[if(bittest(m, a - 1), pairs[a][2], pairs[a][1])]);
  );
  BI = mathnfmodid(Z2E * Id, p);
  if(vecprod(vector(f, i, BI[i, i])) != pR, print("ERR_BINORM"); quit(1));
  U0 = qflll(BI);
  if(abs(matdet(U0)) != 1, error("setup U0 not unimodular"));
  B0 = BI * U0;
  U1 = qflllgram(B0~ * T2 * B0);
  if(abs(matdet(U1)) != 1, error("setup U1 not unimodular"));
  Bred = B0 * U1;
  Gred = Bred~ * T2 * Bred;
  res = audit_checked_min(Gred, bnd);
  Vsol = res[3];
  for(kk = 1, matsize(Vsol)[2],
    yv = Vsol[, kk];
    if(yv~ * Gred * yv == f * p,
      cv = Bred * yv;
      al = sum(j = 1, f, cv[j] * E2Z[, j]);
      alc = sum(j = 1, f, cv[j] * E2Z[, (j - 1 + r) % f + 1]);
      if(nfeltmul(nf, al, alc) != one_p, print("ERR_ALNORM"); quit(1));
      print1("SVEC");
      for(j = 1, f, print1(" ", cv[j]));
      print("");
    );
  );
);
print("SETUP_DONE");
quit(0);
};
"""

WORKER_GP_TMPL = r"""default(realprecision, 120);
default(parisizemax, 512*1024*1024);
{
f1 = 6; f2 = 6; p = 42323; F = 36; R = 18;
e1 = __E1__;
e2 = __E2__;
M1 = __M1__;
M2 = __M2__;
Cint = __CINT__;
masks = __MASKS__;

M = matrix(F, F, u, vv,
  my(i1 = (u - 1) \ f2, j1 = (u - 1) % f2, i2 = (vv - 1) \ f2, j2 = (vv - 1) % f2);
  M1[i1 + 1, i2 + 1] * M2[j1 + 1, j2 + 1]
);
H = matrix(F, F, s, u,
  my(s1 = (s - 1) \ f2, s2 = (s - 1) % f2, i = (u - 1) \ f2, j = (u - 1) % f2);
  (e1[(i + s1) % f1 + 1] * e2[(j + s2) % f2 + 1]) % p
);
hrows = vector(F, s, H[s, ]);
if(#Set(hrows) != F, print("ERR_DUP_H"); quit(1));

bnd = F * p + 1;
pR = p^R;
thnf = 0; tlll1 = 0; tlll2 = 0; tmin = 0;
done = 0;
for(idx = 1, #masks,
  m = masks[idx];
  S = vector(R);
  pos = 1;
  for(s1 = 0, 2,
    for(s2 = 0, 5,
      if(bittest(m, s1 * 6 + s2),
        S[pos] = (s1 + 3) * 6 + (s2 + 3) % 6,
        S[pos] = s1 * 6 + s2
      );
      pos++;
    );
  );
  t1 = getwalltime();
  HS = matrix(R, F, a, u, H[S[a] + 1, u]);
  Ker = lift(matker(Mod(HS, p)));
  if(matsize(Ker)[2] != R, print("ERR_RANK ", m); quit(1));
  B = mathnfmodid(Ker, p);
  if(vecprod(vector(F, i, B[i, i])) != pR, print("ERR_DET ", m); quit(1));
  if(Mod(HS, p) * B != 0, print("ERR_MOD ", m); quit(1));
  t2 = getwalltime();
  U0 = qflll(B);
  if(abs(matdet(U0)) != 1, print("ERR_U0 ", m); quit(1));
  B0 = B * U0;
  t3 = getwalltime();
  U1 = qflll(Cint * B0);
  if(abs(matdet(U1)) != 1, print("ERR_U1 ", m); quit(1));
  Bred = B0 * U1;
  Gred = Bred~ * M * Bred;
  t4 = getwalltime();
  res = audit_checked_min(Gred, bnd);
  t5 = getwalltime();
  thnf += t2 - t1; tlll1 += t3 - t2; tlll2 += t4 - t3; tmin += t5 - t4;
  if(res[1] > 400, print("OVERFLOW ", m, " ", res[1]); quit(2));
  Vsol = res[3];
  if(matsize(Vsol)[2] > 0,
    for(kk = 1, matsize(Vsol)[2],
      yv = Vsol[, kk];
      nm = yv~ * Gred * yv;
      if(nm < F * p, print("ERR_SMALL ", m, " ", nm); quit(3));
      if(nm == F * p,
        cv = Bred * yv;
        print1("VEC ", m);
        for(u = 1, F, print1(" ", cv[u]));
        print("");
      );
    );
  );
  done++;
);
print("DONE ", done, " ", thnf, " ", tlll1, " ", tlll2, " ", tmin);
quit(0);
};
"""

def check_flat_braces(name, tmpl):
    depth = 0
    for ch in tmpl:
        if ch == "{":
            depth += 1
            assert depth <= 1, f"Nested brace in {name}!"
        elif ch == "}":
            depth -= 1
            assert depth >= 0, f"Unmatched brace in {name}!"
    assert depth == 0, f"Unclosed brace in {name}!"

def exec_gp(code, label, timeout_s):
    with tempfile.NamedTemporaryFile("w", suffix=".gp", delete=False) as tf:
        tf.write(code); path = tf.name
    try:
        proc = subprocess.run(
            ["gp", "-q", "-f", path],
            stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=timeout_s
        )
    except subprocess.TimeoutExpired as ex:
        out_s = ex.stdout.decode(errors="replace") if isinstance(ex.stdout, bytes) else (ex.stdout or "")
        err_s = ex.stderr.decode(errors="replace") if isinstance(ex.stderr, bytes) else (ex.stderr or "")
        raise RuntimeError(f"GP TIMEOUT ({timeout_s}s) on {label}\nSTDOUT:{out_s[-400:]}\nSTDERR:{err_s[-400:]}")
    finally:
        os.unlink(path)
    diagnostics = [
        line for line in proc.stderr.splitlines() if line.strip()
        and not re.fullmatch(r"\s*\*\*\*\s+Warning: new maximum stack size = 536870912 \(512\.000 Mbytes\)\.", line)
    ]
    if proc.returncode or diagnostics or any(
        line.startswith(("ERR_", "OVERFLOW")) for line in proc.stdout.splitlines()
    ):
        raise RuntimeError(f"GP failed on {label}, rc={proc.returncode}\n"
                           f"STDOUT:{proc.stdout[-700:]}\nSTDERR:{proc.stderr[-1400:]}")
    return proc

def render_gp(template, values):
    keys = set(re.findall(r"__([A-Z0-9]+)__", template))
    if keys != values.keys():
        raise ValueError(f"GP placeholder mismatch: {keys ^ values.keys()}")
    return EXACT_GP + re.sub(r"__([A-Z0-9]+)__", lambda m: str(values[m[1]]), template)

def preflight_gp_names():
    check_flat_braces("SETUP_GP_TMPL", SETUP_GP_TMPL)
    check_flat_braces("WORKER_GP_TMPL", WORKER_GP_TMPL)
    check_flat_braces("EXACT_GP", EXACT_GP)
    own = {"extract_eta"}
    names = set()
    for tmpl in (SETUP_GP_TMPL, WORKER_GP_TMPL, EXACT_GP):
        body = re.sub(r"/\*.*?\*/", "", tmpl, flags=re.S)
        for m in re.finditer(r"(?<![=!<>])\b([A-Za-z_][A-Za-z0-9_]*)\s*=(?!=)", body):
            names.add(m.group(1))
    names -= own
    lines = ["{"]
    for nm in sorted(names):
        lines.append(f'if(type({nm}) != "t_POL", print("COLLISION: {nm} -> ", type({nm})));')
    lines.extend(['print("PREFLIGHT_OK");', "quit(0);", "};"])
    proc = exec_gp("\n".join(lines), "preflight", 15)
    assert "PREFLIGHT_OK" in proc.stdout and "COLLISION:" not in proc.stdout, (
        f"GP preflight failed:\n{proc.stdout}\n{proc.stderr}"
    )

def run_setup(q, f, g, p):
    code = render_gp(SETUP_GP_TMPL, dict(Q=q,F=f,G=g,P=p))
    proc = exec_gp(code, f"setup K_{q}", 30)
    ev, t2, svecs, ok = None, [], [], False
    for line in proc.stdout.splitlines():
        if line.startswith("EV "):
            ev = [int(x) for x in line.split()[1:]]
        elif line.startswith("T2ROW "):
            t2.append([int(x) for x in line.split()[1:]])
        elif line.startswith("SVEC "):
            svecs.append([int(x) for x in line.split()[1:]])
        elif line.strip() == "SETUP_DONE":
            ok = True
    if proc.returncode != 0 or not ok or ev is None or len(t2) != f:
        raise RuntimeError(f"Setup failed for K_{q} rc={proc.returncode}\nSTDOUT:{proc.stdout[-600:]}\nSTDERR:{proc.stderr[-600:]}")
    assert len(ev) == f and all(len(row) == f for row in t2)
    assert all(len(row) == f for row in svecs)
    dq = (q - 1) // f
    for i in range(f):
        for j in range(f):
            assert t2[i][j] == (q - dq if i == j else -dq), f"T2 mismatch at ({i},{j})!"
    return ev, t2, svecs

def comp_orbit_reps_indep():
    # Precompute independent 18-bit shift lookup table for all (ds1, ds2) in Z_6 x Z_6
    def bit_to_pair(k, b):
        s1, s2 = divmod(k, 6)
        return (s1 + 3, (s2 + 3) % 6) if b else (s1, s2)
    def pair_to_bit(t1, t2):
        if t1 < 3:
            return t1 * 6 + t2, 0
        return (t1 - 3) * 6 + (t2 + 3) % 6, 1
    def mask_to_set(m):
        return frozenset(bit_to_pair(k, (m >> k) & 1) for k in range(18))

    shift_tbl = []
    for ds1 in range(6):
        for ds2 in range(6):
            row = []
            for k in range(18):
                s1, s2 = divmod(k, 6)
                nk, fl = pair_to_bit((s1 + ds1) % 6, (s2 + ds2) % 6)
                row.append((1 << nk, fl))
            shift_tbl.append(row)

    seen = bytearray(1 << 18)
    reps = []
    tot_cov = 0
    for m in range(1 << 18):
        if seen[m]: continue
        reps.append(m)
        for row in shift_tbl:
            nm = 0
            for k in range(18):
                bit_mask, fl = row[k]
                if ((m >> k) & 1) ^ fl:
                    nm |= bit_mask
            if not seen[nm]:
                seen[nm] = 1
                tot_cov += 1
    assert tot_cov == (1 << 18) and len(reps) == 7328, f"Orbit count error: cov={tot_cov}, reps={len(reps)}"
    # Spot-check against direct set shifting on first 50 reps
    for m in reps[:50]:
        ms = mask_to_set(m)
        for idx, row in enumerate(shift_tbl):
            ds1, ds2 = divmod(idx, 6)
            nm = 0
            for k in range(18):
                bit_mask, fl = row[k]
                if ((m >> k) & 1) ^ fl:
                    nm |= bit_mask
            expected = frozenset(((a + ds1) % 6, (b + ds2) % 6) for a, b in ms)
            assert mask_to_set(nm) == expected
    return reps

def canon_vec(c):
    best = None
    for sgn in (1, -1):
        for ds1 in range(6):
            for ds2 in range(6):
                t = tuple(sgn * c[((i + ds1) % 6) * 6 + ((j + ds2) % 6)] for i in range(6) for j in range(6))
                if best is None or t < best:
                    best = t
    return best

def build_c0(q, g, f):
    dq = (q - 1) // f
    coset = [-1] * q
    val = 1
    for e in range(q - 1):
        coset[val] = e % f
        val = (val * g) % q
    C0 = [[0] * f for _ in range(f)]
    for y in range(1, q):
        j = coset[y]
        z = (1 + y) % q
        if z == 0:
            for l in range(f): C0[j][l] -= dq
        else:
            C0[j][coset[z]] += 1
    return C0

def verify_comp_norm_exact(c, C0_1, C0_2, target_n):
    prod = [0] * 36
    nz = [(u, c[u]) for u in range(36) if c[u] != 0]
    for u, cu in nz:
        i1, j1 = divmod(u, 6)
        for v, cv in nz:
            i2, j2 = divmod(v, 6)
            cuv = cu * cv
            r1 = C0_1[(i2 + 3 - i1) % 6]
            r2 = C0_2[(j2 + 3 - j1) % 6]
            for l1 in range(6):
                a1 = r1[(l1 - i1) % 6]
                if not a1: continue
                ca1 = cuv * a1
                base = l1 * 6
                for l2 in range(6):
                    a2 = r2[(l2 - j1) % 6]
                    if a2: prod[base + l2] += ca1 * a2
    return all(x == target_n for x in prod)

def unfiltered_single_quotients(q, f, svecs):
    dq = (q - 1) // f
    U = V_VAL // q
    out = set()
    for cr in svecs:
        for sgn in (1, -1):
            c = [sgn * x for x in cr]
            sc = sum(c)
            if (K_VAL - dq * sc) % q != 0: continue
            u0 = (K_VAL - dq * sc) // q
            if not (0 <= u0 <= U): continue
            w = tuple(u0 + x for x in c)
            if all(0 <= x <= U for x in w):
                assert u0 + dq * sum(w) == K_VAL
                assert u0 * u0 + dq * sum(x * x for x in w) == K_VAL + (U - 1) * LAM_VAL
                out.add((u0, w))
    return sorted(out)

PRIMARY_SHA = "22a0f8ca4dacbcb6d4dd73c1124b34efec65bdfb52553dec3af9038a56c14607"

def read_primary(path):
    raw = Path(path).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == PRIMARY_SHA, "Primary SHA-256 mismatch"
    return json.loads(raw)

def compact_json(o):
    return json.dumps(o, separators=(",", ":"), sort_keys=True).encode()

def validate_vectors(vecs, masks):
    assert isinstance(vecs, list)
    for m, c in vecs:
        assert type(m) is int and m in masks and len(c) == 36
        assert all(type(x) is int for x in c)
    return vecs

def main(smoke=False, root="/content"):
    t0 = time.monotonic()
    assert not os.getenv("PYTHONOPTIMIZE"), "Assertions must remain enabled"
    if shutil.which("gp") is None:
        raise RuntimeError("Missing PARI/GP. Install pari-gp before running.")
    root = Path(root)
    old_vecs = None if smoke else read_primary(root / "k31_k43_vecs.json")
    preflight_gp_names()
    print("GP preflight (flat braces + zero variable collisions): OK", flush=True)

    g1_lo, g1_hi = prim_roots_minmax(Q1)
    g2_lo, g2_hi = prim_roots_minmax(Q2)
    assert g1_lo == 3 and g1_hi == 24 and g2_lo == 3 and g2_hi == 34
    a1 = next(a for a in range(1, Q1 - 1) if pow(g1_lo, a, Q1) == g1_hi)
    a2 = next(a for a in range(1, Q2 - 1) if pow(g2_lo, a, Q2) == g2_hi)
    assert gcd(a1, 6) == 1 and gcd(a2, 6) == 1
    print(f"Primitive roots: q1={Q1} (old={g1_lo}, new={g1_hi}=3^{a1}), q2={Q2} (old={g2_lo}, new={g2_hi}=3^{a2})", flush=True)

    e1, M1, svecs1 = run_setup(Q1, F1, g1_hi, P_VAL)
    e2, M2, svecs2 = run_setup(Q2, F2, g2_hi, P_VAL)
    assert e1 != [23204, 36067, 33182, 27811, 25222, 23805], "Expected distinct e1!"
    assert e2 != [33344, 13254, 36285, 8339, 21929, 13817], "Expected distinct e2!"
    print(f"Certified K_31 & K_43 via nfinit+nfcertify+nfelttrace: e1={e1}, e2={e2}", flush=True)
    print(f"Single-prime norm-p vectors: K_31={len(svecs1)}, K_43={len(svecs2)}", flush=True)

    # Independent Cholesky factor scaled by 2048 (primary used 1024)
    M_np = np.kron(np.array(M1, dtype=np.float64), np.array(M2, dtype=np.float64))
    C_np = np.linalg.cholesky(M_np).T
    assert np.max(np.abs(C_np.T @ C_np - M_np)) < 1e-8
    Cint = np.rint(2048.0 * C_np).astype(np.int64).tolist()

    reps = comp_orbit_reps_indep()
    print(f"Enumerated {len(reps)} independent Galois orbits in {time.monotonic()-t0:.2f}s.", flush=True)

    inputs = dict(E1=str(e1), E2=str(e2), M1=to_gp_mat(M1),
                  M2=to_gp_mat(M2), CINT=to_gp_mat(Cint))
    def run_chunk(cid, masks, timeout_s=240):
        code = render_gp(WORKER_GP_TMPL, dict(inputs, MASKS=str(masks)))
        proc = exec_gp(code, f"chunk {cid}", timeout_s)
        vecs, done, times = [], 0, (0, 0, 0, 0)
        for line in proc.stdout.splitlines():
            if line.startswith("VEC "):
                ps = line.split()
                vecs.append((int(ps[1]), [int(x) for x in ps[2:]]))
            elif line.startswith("DONE "):
                ps = line.split()
                assert len(ps) == 6 and done == 0
                done = int(ps[1]); times = tuple(int(x) for x in ps[2:6])
        if proc.returncode != 0 or done != len(masks):
            raise RuntimeError(f"Chunk {cid} failed rc={proc.returncode} done={done}/{len(masks)}\nSTDOUT:{proc.stdout[-500:]}\nSTDERR:{proc.stderr[-500:]}")
        return cid, validate_vectors(vecs, set(masks)), times

    ncpu = min(2, len(os.sched_getaffinity(0)), os.cpu_count() or 2)
    tb = time.monotonic()
    benchmark_n = 3 if smoke else 25
    _, vecs_b, tms_b = run_chunk(-1, reps[:benchmark_n], timeout_s=90)
    dt_b = time.monotonic() - tb
    est = dt_b * (len(reps) / benchmark_n) / ncpu
    print(f"Benchmark {benchmark_n} orbits (realprecision=120): vecs={len(vecs_b)}, wall={dt_b:.2f}s, "
          f"(hnf,lll1,lll2,min)={tms_b}ms, est_full={est:.1f}s ({est/60:.2f} min) on {ncpu} CPUs", flush=True)
    assert len(vecs_b) >= 1 and any(m == 0 for m, _ in vecs_b), "Benchmark missed mask-0 subfield vector!"
    C0_1 = build_c0(Q1, g1_hi, F1)
    C0_2 = build_c0(Q2, g2_hi, F2)
    assert all(verify_comp_norm_exact(c, C0_1, C0_2, P_VAL) for _, c in vecs_b)
    if smoke:
        print("SMOKE PASSED: no sweep, primary cross-check, or release report.")
        return
    if est > 1200:
        raise RuntimeError(f"Stopping: estimated wall time {est/60:.1f} min > 20 min.")

    # Full parallel checkpointed sweep
    ckpt_path = root / "step3c_exact_v1_ckpt.jsonl"
    # Reuse only records made by this exact program, GP executable and inputs.
    fingerprint = hashlib.sha256(Path(__file__).read_bytes() + compact_json(inputs)
                  + hashlib.sha256(Path(shutil.which("gp")).read_bytes()).digest()
                  + bytes.fromhex(PRIMARY_SHA)).hexdigest()
    chunk_size = 200
    all_chunks = [(cid, reps[s:s + chunk_size]) for cid, s in enumerate(range(0, len(reps), chunk_size))]
    done_map = {}
    if os.path.exists(ckpt_path):
        with open(ckpt_path) as f:
            for line in f:
                if not line.strip(): continue
                rec = json.loads(line)
                cid = rec["cid"]
                assert type(cid) is int and 0 <= cid < len(all_chunks) and cid not in done_map, "Invalid or duplicate checkpoint chunk"
                assert rec["fingerprint"] == fingerprint, "Stale checkpoint; move the file aside"
                assert rec["masks_sha"] == hashlib.sha256(str(all_chunks[cid][1]).encode()).hexdigest()
                checksum = rec.pop("record_sha")
                assert hashlib.sha256(compact_json(rec)).hexdigest() == checksum
                done_map[cid] = validate_vectors(rec["vecs"], set(all_chunks[cid][1]))
    done_orbits = sum(len(all_chunks[cid][1]) for cid in done_map)
    todo = [(cid, ms) for cid, ms in all_chunks if cid not in done_map]
    print(f"Resumed {done_orbits}/{len(reps)} orbits | Remaining chunks: {len(todo)}", flush=True)

    ts = time.monotonic()
    start_orbits = done_orbits
    with concurrent.futures.ThreadPoolExecutor(max_workers=ncpu) as ex:
        fut_map = {ex.submit(run_chunk, cid, ms, 240): (cid, ms) for cid, ms in todo}
        for fut in concurrent.futures.as_completed(fut_map):
            cid, ms = fut_map[fut]
            _, vecs, tms = fut.result()
            done_map[cid] = vecs
            with open(ckpt_path, "a") as f:
                rec = {"cid": cid, "fingerprint": fingerprint,
                       "masks_sha": hashlib.sha256(str(ms).encode()).hexdigest(), "vecs": vecs}
                rec["record_sha"] = hashlib.sha256(compact_json(rec)).hexdigest()
                f.write(json.dumps(rec) + "\n")
                f.flush()
            done_orbits += len(ms)
            if len(done_map) % 2 == 0 or done_orbits == len(reps):
                el = time.monotonic() - ts
                rate = (done_orbits - start_orbits) / max(el, 1e-6)
                rem = (len(reps) - done_orbits) / max(rate, 1e-6)
                tot_v = sum(len(vl) for vl in done_map.values())
                print(f"  {done_orbits}/{len(reps)} | vecs={tot_v} | elapsed={el:.1f}s | ETA={rem:.1f}s | last={tms}ms", flush=True)

    assert len(done_map) == len(all_chunks) and done_orbits == len(reps)
    all_vecs = [item for cid in range(len(all_chunks)) for item in done_map[cid]]
    print(f"\nALL {done_orbits} ORBITS DONE | total norm-p vectors = {len(all_vecs)}", flush=True)

    # Exact algebraic norm check in new (24, 34) basis
    C0_1 = build_c0(Q1, g1_hi, F1)
    C0_2 = build_c0(Q2, g2_hi, F2)
    for m, c in all_vecs:
        assert verify_comp_norm_exact(c, C0_1, C0_2, P_VAL), f"Norm failed on mask {m}!"
    print(f"Exact norm-42323 verification passed for all {len(all_vecs)} vectors.", flush=True)

    # Cross-check canonical (C_6 x C_6) x {+-1} orbit set against primary /content/k31_k43_vecs.json
    old_canon = {canon_vec(c) for _, c in old_vecs}
    new_canon = set()
    for _, c_new in all_vecs:
        c_old = [0] * 36
        for i in range(6):
            for j in range(6):
                c_old[((a1 * i) % 6) * 6 + ((a2 * j) % 6)] = c_new[i * 6 + j]
        new_canon.add(canon_vec(c_old))
    assert new_canon == old_canon, f"Canonical set mismatch! |new|={len(new_canon)} |old|={len(old_canon)}"
    print(f"CROSS-CHECK PASSED: exact canonical (C_6 x C_6) x {{+-1}} vector-set match ({len(new_canon)} == {len(old_canon)}) with primary run!", flush=True)

    # Check 7x7 integer matrix reconstruction against ALL unfiltered integer single-prime quotients
    cands1 = unfiltered_single_quotients(Q1, F1, svecs1)
    cands2 = unfiltered_single_quotients(Q2, F2, svecs2)
    print(f"Testing against ALL unfiltered integer single-prime quotients: |cands1|={len(cands1)}, |cands2|={len(cands2)}", flush=True)

    int_hits = 0
    for _, cr in all_vecs:
        for sgn in (1, -1):
            c = [sgn * x for x in cr]
            rsum = [sum(c[i * 6 + j] for j in range(6)) for i in range(6)]
            csum = [sum(c[i * 6 + j] for i in range(6)) for j in range(6)]
            for x_inf, w1_b in cands1:
                for sh1 in range(6):
                    w1 = w1_b[sh1:] + w1_b[:sh1]
                    ok_r, delta = True, []
                    for i in range(6):
                        num = (w1[i] - x_inf) - D2 * rsum[i]
                        if num % Q2 != 0: ok_r = False; break
                        delta.append(num // Q2)
                    if not ok_r: continue
                    sd = sum(delta)
                    for y_inf, w2_b in cands2:
                        num0 = y_inf - D1 * sd
                        if num0 % Q1 != 0: continue
                        b00 = num0 // Q1
                        if not (0 <= b00 <= U12): continue
                        bi0 = [b00 + delta[i] for i in range(6)]
                        if any(x < 0 or x > U12 for x in bi0): continue
                        for sh2 in range(6):
                            w2 = w2_b[sh2:] + w2_b[:sh2]
                            ok_c, b0j = True, []
                            for j in range(6):
                                num = (w2[j] - y_inf) - D1 * csum[j]
                                if num % Q1 != 0: ok_c = False; break
                                val = b00 + num // Q1
                                if not (0 <= val <= U12): ok_c = False; break
                                b0j.append(val)
                            if not ok_c: continue
                            ok_b = True
                            for i in range(6):
                                base_i = bi0[i] - b00
                                for j in range(6):
                                    val = c[i * 6 + j] + base_i + b0j[j]
                                    if not (0 <= val <= U12): ok_b = False; break
                                if not ok_b: break
                            if ok_b:
                                int_hits += 1

    assert int_hits == 0, f"UNEXPECTED: found {int_hits} valid 7x7 integer matrices!"
    report = {
        "v": V_VAL, "p": P_VAL, "q1": Q1, "q2": Q2, "deg": DEG_F,
        "g1": g1_hi, "g2": g2_hi, "e1": e1, "e2": e2,
        "realprecision": 120, "cholesky_scale": 2048, "enumeration": "exact LDL with GP cross-check",
        "orbits": len(reps), "total_vecs": len(all_vecs),
        "canonical_orbits_matched_primary": len(new_canon),
        "unfiltered_cands1": len(cands1), "unfiltered_cands2": len(cands2),
        "int_hits": int_hits, "verdict": "COMP_NORM_KILLED",
        "elapsed_s": round(time.monotonic() - t0, 2),
        "vecs": all_vecs,
    }
    rep_path = root / "step3c_k31_k43_report.json"
    with open(rep_path, "w") as f:
        json.dump(report, f, indent=2)
    with open(rep_path, "rb") as f:
        rep_sha = hashlib.sha256(f.read()).hexdigest()

    print(f"\n=== STEP 3C PASSED: v = 169,291 INDEPENDENTLY VERIFIED COMP_NORM_KILLED (int_hits=0) ===")
    print(f"Saved {rep_path} | SHA-256={rep_sha}")
    print("Scope: Step 3C only. Other exclusion rows were not replayed by this cell.")
    print(f"Total elapsed: {time.monotonic()-t0:.2f}s")

if __name__ == "__main__":
    import sys
    main(smoke="--smoke" in sys.argv)
'''

root = Path("/content")
script = root / "verify_step3c_exact.py"
script.write_text(script_3c, encoding="utf-8")
cmd = [sys.executable, "-u", str(script)]
if SMOKE_ONLY:
    cmd.append("--smoke")
env = dict(os.environ)
env.pop("PYTHONOPTIMIZE", None)
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    env[key] = "1"

# One hard budget for the verifier, including retries/queueing and Python postprocessing.
# The whole process group includes the GP subprocesses.
started = time.monotonic()
with subprocess.Popen(cmd, stdin=subprocess.DEVNULL, start_new_session=True, env=env) as proc:
    try:
        rc = proc.wait(timeout=1200)
    except BaseException:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
        proc.wait(timeout=5)
        raise
if rc != 0:
    raise subprocess.CalledProcessError(rc, cmd)

def sha256_file(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

if not SMOKE_ONLY:
    bundle = [
        root / "prime_order_gordon_open_exclusions_v5_1227.csv",
        root / "gsi_100k_4_schmidt_exclusions.csv",
        root / "k31_k43_vecs.json",
        root / "step3b_nf_report.json",
        root / "step3c_k31_k43_report.json",
        root / "verify_elem.c",
        root / "verify_svp_nf.py",
        script,
    ]
    missing = [p.name for p in bundle if not p.is_file()]
    if missing:
        print("Step 3C passed; optional release ZIP not built. Missing:", ", ".join(missing))
    else:
        zp = root / "cyclic_hadamard_step3c_backup_2026-12-21.zip"
        tmp = zp.with_suffix(".zip.tmp")
        with zipfile.ZipFile(tmp, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for p in bundle:
                print(f"PACK {p.name} ({p.stat().st_size} B) SHA-256={sha256_file(p)}")
                zf.write(p, arcname=p.name)
        tmp.replace(zp)
        print(f"FINAL BUNDLE: {zp} ({zp.stat().st_size} B) SHA-256={sha256_file(zp)}")
        try:
            from google.colab import files
            files.download(str(zp))
        except Exception as ex:
            print("Download the ZIP from the Colab Files sidebar:", ex)
