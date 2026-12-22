# Step 3B exact independent audit (single complete Colab cell).
# False = full 25-row audit, requires pinned CSVs. True = controls only.
SMOKE_ONLY = False
TOTAL_TIMEOUT_S = 3600  # Hard total verifier deadline; GP per-call limits unchanged.

import hashlib, os, shutil, subprocess, zipfile, sys, time, signal, threading, queue
from pathlib import Path

ROOT = Path("/content")
ROOT.mkdir(parents=True, exist_ok=True)
if not shutil.which("gp"):
    subprocess.run(["bash", "-lc", "apt-get -qq update && apt-get -qq install -y pari-gp"],
                   stdin=subprocess.DEVNULL, check=True, timeout=300)
print("PARI/GP:", subprocess.check_output(["gp", "--version-short"], stdin=subprocess.DEVNULL, timeout=15).decode().strip(), flush=True)
if not __debug__:
    raise RuntimeError("Python assertions are disabled; do not run with -O.")

req_csvs = {
    "prime_order_gordon_open_exclusions_v5_1227.csv": "4f96b29773c5c40a777b750aaf1bb4ecb27b0a44d6bf8a4d263c500ec9b37ff9",
    "gsi_100k_4_schmidt_exclusions.csv": "73805adba94249b2bd51ba7191118646a2da52bf55e8d3dad663b352d1bbb808",
}
def ensure_inputs():
    missing = [fn for fn in req_csvs if not (ROOT / fn).exists()]
    if missing:
        zips = sorted(ROOT.glob("*cyclic_hadamard*.zip"))
        if not zips:
            from google.colab import files
            print("Upload cyclic_hadamard_verified_1227_2026-12-21.zip", flush=True)
            up = files.upload()
            zips = [ROOT / n for n in up if n.endswith(".zip")]
        candidates = []
        for z in zips:
            with zipfile.ZipFile(z) as zf:
                items = {}
                for fn in missing:
                    matches = [i for i in zf.infolist() if not i.is_dir() and Path(i.filename).name == fn]
                    if len(matches)!=1 or matches[0].file_size > 20*1024*1024:
                        break
                    raw=zf.read(matches[0])
                    if hashlib.sha256(raw).hexdigest()!=req_csvs[fn]:
                        break
                    items[fn]=raw
                if set(items)==set(missing):
                    candidates.append(items)
        if not candidates:
            raise RuntimeError("No ZIP contains all missing CSVs with the expected SHA-256. Upload the exact archive.")
        # All candidate bytes are hash-matched; extract only these specific filenames.
        for fn,raw in candidates[0].items():
            tmp=ROOT/(fn+".tmp")
            tmp.write_bytes(raw); os.replace(tmp, ROOT/fn)
    for fn,exp in req_csvs.items():
        got=hashlib.sha256((ROOT/fn).read_bytes()).hexdigest()
        assert got==exp, f"SHA mismatch on {fn}: {got}"
    print("Both input SHA-256 checks passed.",flush=True)

if not SMOKE_ONLY:
    ensure_inputs()

script_3b_exact = r'''
import csv, hashlib, json, os, re, subprocess, tempfile, time
from collections import defaultdict
from math import isqrt
from pathlib import Path
import sys

REQ_CSVS = {'prime_order_gordon_open_exclusions_v5_1227.csv': '4f96b29773c5c40a777b750aaf1bb4ecb27b0a44d6bf8a4d263c500ec9b37ff9', 'gsi_100k_4_schmidt_exclusions.csv': '73805adba94249b2bd51ba7191118646a2da52bf55e8d3dad663b352d1bbb808'}

def verify_inputs():
    for name, want in REQ_CSVS.items():
        got = hashlib.sha256((Path("/content") / name).read_bytes()).hexdigest()
        assert got == want, f"SHA mismatch on {name}: {got}"

def validate_row(v,p,q=None):
    assert v == 4*p-1 and is_prime(p), (v,p)
    if q is not None:
        assert is_prime(q) and v % q == 0 and p % q != 0, (v,p,q)
        o = mult_order_prime(p,q)
        assert (q-1)%o == 0 and o%2 == 1 and pow(p,o,q)==1, (v,p,q,o)
        f=(q-1)//o
        assert f>=2 and f%2==0, (v,p,q,f)
        return f

STACK_WARN_RE = re.compile(r"^\s*\*\*\*\s+Warning: new maximum stack size = \d+ \(\d+\.\d+ Mbytes\)\.\s*$")

def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    if n % 3 == 0: return n == 3
    d = 5
    while d * d <= n:
        if n % d == 0 or n % (d + 2) == 0: return False
        d += 6
    return True

def factor_distinct(n):
    res, d = [], 2
    while d * d <= n:
        if n % d == 0:
            res.append(d)
            while n % d == 0: n //= d
        d += 1 if d == 2 else 2
    if n > 1: res.append(n)
    return res

def mult_order_prime(a, q):
    d = q - 1
    for r in factor_distinct(d):
        while d % r == 0 and pow(a, d // r, q) == 1:
            d //= r
    return d

def largest_prim_root(q):
    phi = q - 1
    pf = factor_distinct(phi)
    for g in range(q - 1, 1, -1):
        if all(pow(g, phi // r, q) != 1 for r in pf):
            return g
    raise RuntimeError(f"No primitive root for {q}")

def render_template(tmpl, mapping):
    found = set(re.findall(r"__[A-Z0-9_]+__", tmpl))
    expected = set(mapping.keys())
    assert found == expected, f"Placeholder mismatch: found={found}, expected={expected}"
    out = tmpl
    for k, v in mapping.items():
        out = out.replace(k, v)
    return out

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

def exec_gp_strict(code, label, timeout_s):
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
    bad_err = [ln for ln in proc.stderr.splitlines() if ln.strip() and not STACK_WARN_RE.match(ln)]
    bad_out = [ln for ln in proc.stdout.splitlines() if ln.startswith(("ERR_", "OVERFLOW"))]
    if proc.returncode != 0 or bad_err or bad_out:
        raise RuntimeError(
            f"GP strict failure on {label} (rc={proc.returncode})\n"
            f"BAD_STDERR: {bad_err[:5]}\nBAD_STDOUT: {bad_out[:5]}\n"
            f"STDOUT_TAIL:\n{proc.stdout[-500:]}\nSTDERR_TAIL:\n{proc.stderr[-500:]}"
        )
    return proc.stdout

EXACT_ENUM_GP = r"""{
canon_sign(v) =
  my(k = #v);
  while(k >= 1 && v[k] == 0, k--);
  if(k >= 1 && v[k] < 0, -v, v);
};
{
exact_enum(Gm, bnd, maxv) =
  my(n = matsize(Gm)[1], Qg, Dv, Um, yv, hi, rem, sv, nz, out, ovf, lv, init_lv, r_in, nz_in, s, bv, av, rad2, tv, lx, hx, xv, rn, nzn);
  if(matsize(Gm)[2] != n || Gm~ != Gm, print("ERR_SYM"); quit(1));
  Qg = qfgaussred(Gm);
  Dv = vector(n, i, Qg[i, i]);
  for(i = 1, n, if(type(Dv[i]) != "t_INT" && type(Dv[i]) != "t_FRAC", print("ERR_DTYPE"); quit(1)));
  for(i = 1, n, if(Dv[i] <= 0, return([-1, List()])));
  Um = matrix(n, n, i, j, if(i == j, 1, if(i < j, Qg[i, j], 0)));
  if(Um~ * matdiagonal(Dv) * Um != Gm, print("ERR_LDL"); quit(1));
  yv = vector(n); hi = vector(n); rem = vector(n); sv = vector(n); nz = vector(n);
  out = List(); ovf = 0;
  lv = n; init_lv = 1; r_in = bnd; nz_in = 0;
  while(lv <= n,
    if(init_lv,
      rem[lv] = r_in;
      nz[lv] = nz_in;
      s = sum(j = lv + 1, n, Um[lv, j] * yv[j]);
      sv[lv] = s;
      bv = denominator(s);
      av = numerator(s);
      rad2 = floor(r_in * bv^2 / Dv[lv]);
      if(rad2 < 0,
        yv[lv] = 1; hi[lv] = 0,
        tv = sqrtint(rad2);
        lx = ceil((-tv - av) / bv);
        hx = floor((tv - av) / bv);
        if(!nz_in && lx < 0, lx = 0);
        yv[lv] = lx; hi[lv] = hx;
      );
      init_lv = 0;
    );
    if(yv[lv] > hi[lv],
      lv++;
      if(lv <= n, yv[lv]++),
      xv = yv[lv];
      rn = rem[lv] - Dv[lv] * (xv + sv[lv])^2;
      if(rn < 0, print("ERR_RNEXT"); quit(1));
      nzn = nz[lv] || (xv != 0);
      if(lv == 1,
        if(nzn,
          if(#out >= maxv, ovf = 1; break);
          listput(out, vector(n, i, yv[i]));
        );
        yv[1]++,
        lv--;
        r_in = rn; nz_in = nzn; init_lv = 1;
      );
    );
  );
  [ovf, out];
};
"""

SINGLE_GP_TMPL = r"""default(realprecision, __PREC__);
default(parisizemax, 1024*1024*1024);
""" + EXACT_ENUM_GP + r"""{
extract_eta(z) =
  my(P = lift(z), c0 = polcoef(P, 0), cv, rr);
  cv = vector(f, j, rr = reps_q[j]; if(rr == q - 1, -c0, polcoef(P, rr) - c0));
  if(sum(j = 1, f, cv[j] * eta_y[j]) != z, print("ERR_EXTRACT"); quit(1));
  cv;
};
{
q = __Q__; f = __F__; g = __G__; dq = (q - 1) \ f; r = f \ 2;
plist = __PLIST__;
use_orbits = __USE_ORBITS__;
max_vecs = 2000;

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
if(detV == 0, print("ERR_DETV"); quit(1));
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
print("NF_OK ", q, " ", f);

M_zk = matrix(f, f, i, j, polcoef(nf.zk[j], i - 1));
Z2E = V * M_zk;
if(denominator(Z2E) != 1 || abs(matdet(Z2E)) != 1, print("ERR_Z2E"); quit(1));
E2Z = Z2E^(-1);
P_eta = vector(f, j, Polrev(Vec(W[, j]), 'x));
gal_sig = P_eta[2];
gal_tau = P_eta[r + 1];
if(subst(T, 'x, Mod(gal_tau, T)) != 0 || subst(gal_tau, 'x, Mod(gal_tau, T)) != Mod('x, T) || Mod(gal_tau, T) == Mod('x, T),
  print("ERR_TAU"); quit(1));
if(subst(T, 'x, Mod(gal_sig, T)) != 0, print("ERR_SIGMA"); quit(1));
for(j = 1, f,
  if(nfalgtobasis(nf, nfgaloisapply(nf, gal_tau, P_eta[j])) != E2Z[, (j - 1 + r) % f + 1],
    print("ERR_TAU_ACT ", j); quit(1));
  if(use_orbits,
    if(nfalgtobasis(nf, nfgaloisapply(nf, gal_sig, P_eta[j])) != E2Z[, j % f + 1],
      print("ERR_SIG_ACT ", j); quit(1));
  );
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

for(pidx = 1, #plist,
  p = plist[pidx];
  prs = idealprimedec(nf, p);
  if(#prs != f, print("ERR_SPLIT ", p); quit(1));
  hnfs = vector(f, i, if(prs[i].e != 1 || prs[i].f != 1, print("ERR_EF"); quit(1)); idealhnf(nf, prs[i]));
  conj_i = vector(f);
  sig_i = vector(f);
  for(i = 1, f,
    ch = idealhnf(nf, nfgaloisapply(nf, gal_tau, prs[i]));
    ci = 0;
    for(j = 1, f, if(hnfs[j] == ch, ci = j; break));
    if(ci == 0 || ci == i, print("ERR_CONJ ", p); quit(1));
    conj_i[i] = ci;
    if(use_orbits,
      sh = idealhnf(nf, nfgaloisapply(nf, gal_sig, prs[i]));
      si = 0;
      for(j = 1, f, if(hnfs[j] == sh, si = j; break));
      if(si == 0, print("ERR_SIGP ", p); quit(1));
      sig_i[i] = si;
    );
  );
  for(i=1,f,if(conj_i[conj_i[i]]!=i,print("ERR_CONJ_INV");quit(1)));
  if(use_orbits,
    if(Set(Vec(sig_i))!=Set(vector(f,i,i)),print("ERR_SIG_PERM");quit(1));
    for(i=1,f,if(sig_i[conj_i[i]]!=conj_i[sig_i[i]],print("ERR_SIG_COMMUTE");quit(1)));
  );
  pairs = List();
  pos_of = vector(f);
  bit_of = vector(f);
  for(i = 1, f,
    if(i < conj_i[i],
      listput(pairs, [i, conj_i[i]]);
      pos_of[i] = #pairs - 1; bit_of[i] = 0;
      pos_of[conj_i[i]] = #pairs - 1; bit_of[conj_i[i]] = 1;
    );
  );
  if(#pairs != r, print("ERR_PAIRS ", p); quit(1));

  N = 2^r;
  masks = List();
  if(!use_orbits,
    for(m = 0, N - 1, listput(masks, m)),
    seen = vectorsmall(N);
    tot_cov = 0;
    for(m = 0, N - 1,
      if(seen[m + 1], next);
      listput(masks, m);
      curm = m;
      while(!seen[curm + 1],
        seen[curm + 1] = 1;
        tot_cov++;
        nxt = 0;
        for(a = 1, r,
          pr_idx = if(bittest(curm, a - 1), pairs[a][2], pairs[a][1]);
          img = sig_i[pr_idx];
          if(bit_of[img], nxt += 2^pos_of[img]);
        );
        curm = nxt;
      );
    );
    if(tot_cov != N, print("ERR_COV ", tot_cov, " ", N); quit(1));
  );

  pR = p^r;
  bnd = f * p + 1;
  one_p = nfalgtobasis(nf, p);
  nvecs = 0;
  for(mi = 1, #masks,
    m = masks[mi];
    Id = matid(f);
    for(a = 1, r,
      pr = prs[if(bittest(m, a - 1), pairs[a][2], pairs[a][1])];
      Id = idealmul(nf, Id, pr);
    );
    if(vecprod(vector(f, i, Id[i, i])) != pR, print("ERR_INORM"); quit(1));
    BI = mathnfmodid(Z2E * Id, p);
    if(vecprod(vector(f, i, BI[i, i])) != pR, print("ERR_BINORM"); quit(1));
    U0 = qflll(BI);
    if(abs(matdet(U0)) != 1, print("ERR_U0"); quit(1));
    B0 = BI * U0;
    U1 = qflllgram(B0~ * T2 * B0);
    if(abs(matdet(U1)) != 1, print("ERR_U1"); quit(1));
    Bred = B0 * U1;
    Gred = Bred~ * T2 * Bred;
    if(Gred~ != Gred, print("ERR_GSYM"); quit(1));

    ex_res = exact_enum(Gred, bnd, max_vecs);
    if(ex_res[1] != 0, print("OVERFLOW_EX ", p, " ", ex_res[1]); quit(2));
    ex_list = ex_res[2];
    ex_set = Set(Vec(ex_list));

    res = qfminim(Gred, bnd, max_vecs);
    if(res[1] > 2 * max_vecs, print("OVERFLOW_QF ", p, " ", res[1]); quit(2));
    if(res[1] != 2 * #ex_list, print("ERR_CNT_MISMATCH ", p, " ", res[1], " ", #ex_list); quit(3));
    Vsol = res[3];
    qf_set = Set(vector(matsize(Vsol)[2], kk, canon_sign(Vec(Vsol[, kk]))));
    if(ex_set != qf_set, print("ERR_SET_MISMATCH ", p); quit(3));

    for(kk = 1, #ex_list,
      yv = ex_list[kk]~;
      nm = yv~ * Gred * yv;
      if(nm < f * p, print("ERR_SMALL ", nm); quit(4));
      if(nm == f * p,
        cv = Bred * yv;
        al = sum(j = 1, f, cv[j] * E2Z[, j]);
        alc = sum(j = 1, f, cv[j] * E2Z[, (j - 1 + r) % f + 1]);
        if(nfeltmul(nf, al, alc) != one_p, print("ERR_ALNORM ", p); quit(4));
        print1("VEC ", p);
        for(j = 1, f, print1(" ", cv[j]));
        print("");
        nvecs++;
      );
    );
  );
  print("DONE ", p, " ", #masks, " ", nvecs);
);
quit(0);
};
"""

COMP_GP_TMPL = r"""default(realprecision, 150);
default(parisizemax, 1024*1024*1024);
""" + EXACT_ENUM_GP + r"""{
ext2(z) =
  my(P = lift(z), c0 = polcoef(P, 0), cv, rr);
  cv = vector(f2, j, rr = reps2[j]; if(rr == q2 - 1, -c0, polcoef(P, rr) - c0));
  if(sum(j = 1, f2, cv[j] * eta2[j]) != z, print("ERR_EXT2"); quit(1));
  cv;
};
lmul(u, v) = [u[2]*v[2] - u[1]*v[2] - u[2]*v[1], u[1]*v[1] - u[1]*v[2] - u[2]*v[1]];
ext_comp(u) = concat(ext2(u[1]), ext2(u[2]));
conj_idx(u) = my(i = (u - 1) \ f2, j = (u - 1) % f2); (1 - i) * f2 + ((j + r2) % f2) + 1;
{
q2 = __Q2__; f2 = __F2__; g2 = __G2__; d2 = (q2 - 1) \ f2; r2 = f2 \ 2;
p = __P__;
F = 2 * f2; R = f2;
max_vecs = 2000;

Phi = polcyclo(q2, 'y);
eta2 = vector(f2);
reps2 = vector(f2, j, lift(Mod(g2, q2)^(j - 1)));
for(j = 1, f2,
  s = 0;
  for(t = 0, d2 - 1,
    ex = lift(Mod(g2, q2)^(j - 1 + f2 * t));
    s += 'y^ex;
  );
  eta2[j] = Mod(s, Phi);
);

th_gen = [Mod(1, Phi) - eta2[1], -eta2[1]];
V = matrix(F, F);
cur = [Mod(-1, Phi), Mod(-1, Phi)];
for(m = 1, F,
  V[, m] = ext_comp(cur)~;
  cur = lmul(cur, th_gen);
);
detV = abs(matdet(V));
if(detV == 0, print("ERR_DETV"); quit(1));
W = V^(-1);
cf = -W * ext_comp(cur)~;
if(denominator(cf) != 1, print("ERR_CF"); quit(1));
T = 'x^F + Polrev(Vec(cf), 'x);

d = denominator(W);
if((d^F) % detV != 0, print("ERR_DIVD"); quit(1));
det_dW = (d^F) \ detV;
H = mathnfmodid(d * W, d);
if(vecprod(vector(F, i, H[i, i])) != det_dW, print("ERR_HNF"); quit(1));
bas = vector(F, j, Polrev(Vec(H[, j] / d), 'x));

nf = nfinit([T, bas]);
exp_disc = (-1)^R * 3^f2 * q2^(2 * (f2 - 1));
if(nf.sign != [0, R], print("ERR_SIGN"); quit(1));
if(nf.disc != exp_disc, print("ERR_DISC"); quit(1));
if(nfcertify(nf) != [], print("ERR_CERT"); quit(1));

M_zk = matrix(F, F, i, j, polcoef(nf.zk[j], i - 1));
Z2E = V * M_zk;
if(denominator(Z2E) != 1 || abs(matdet(Z2E)) != 1, print("ERR_Z2E"); quit(1));
E2Z = Z2E^(-1);
P_eta = vector(F, u, Polrev(Vec(W[, u]), 'x));

tau_elem = [-eta2[r2 + 1], Mod(1, Phi) - eta2[r2 + 1]];
gal_tau = Polrev(Vec(W * ext_comp(tau_elem)~), 'x);
if(subst(T, 'x, Mod(gal_tau, T)) != 0 || subst(gal_tau, 'x, Mod(gal_tau, T)) != Mod('x, T),
  print("ERR_TAU"); quit(1));
for(u = 1, F,
  if(nfalgtobasis(nf, nfgaloisapply(nf, gal_tau, P_eta[u])) != E2Z[, conj_idx(u)],
    print("ERR_TAU_ACT ", u); quit(1));
);

T2 = matrix(F, F);
for(u = 1, F,
  for(vv = u, F,
    val = nfelttrace(nf, nfeltmul(nf, E2Z[, u], E2Z[, conj_idx(vv)]));
    if(denominator(val) != 1, print("ERR_T2INT"); quit(1));
    T2[u, vv] = val;
    T2[vv, u] = val;
  );
);
if(qfsign(T2) != [F, 0], print("ERR_T2POS"); quit(1));
print("CNF_OK ", q2, " ", F);

prs = idealprimedec(nf, p);
if(#prs != F, print("ERR_SPLIT"); quit(1));
hnfs = vector(F, i, idealhnf(nf, prs[i]));
conj_p = vector(F);
for(i = 1, F,
  ch = idealhnf(nf, nfgaloisapply(nf, gal_tau, prs[i]));
  ci = 0;
  for(j = 1, F, if(hnfs[j] == ch, ci = j; break));
  if(ci == 0 || ci == i, print("ERR_CONJ"); quit(1));
  conj_p[i] = ci;
);
for(i=1,F,if(conj_p[conj_p[i]]!=i,print("ERR_CONJ_INV");quit(1)));
pairs = List();
for(i = 1, F, if(i < conj_p[i], listput(pairs, [i, conj_p[i]])));
if(#pairs != R, print("ERR_PAIRS"); quit(1));

pR = p^R;
bnd = F * p + 1;
one_p = nfalgtobasis(nf, p);
N = 2^R;
nvecs = 0;
for(m = 0, N - 1,
  Id = matid(F);
  for(a = 1, R,
    Id = idealmul(nf, Id, prs[if(bittest(m, a - 1), pairs[a][2], pairs[a][1])]);
  );
  if(vecprod(vector(F, i, Id[i, i])) != pR, print("ERR_INORM"); quit(1));
  BI = mathnfmodid(Z2E * Id, p);
  if(vecprod(vector(F, i, BI[i, i])) != pR, print("ERR_BINORM"); quit(1));
  U0 = qflll(BI);
  if(abs(matdet(U0)) != 1, print("ERR_U0"); quit(1));
  B0 = BI * U0;
  U1 = qflllgram(B0~ * T2 * B0);
  if(abs(matdet(U1)) != 1, print("ERR_U1"); quit(1));
  Bred = B0 * U1;
  Gred = Bred~ * T2 * Bred;
  if(Gred~ != Gred, print("ERR_GSYM"); quit(1));

  ex_res = exact_enum(Gred, bnd, max_vecs);
  if(ex_res[1] != 0, print("OVERFLOW_EX ", m, " ", ex_res[1]); quit(2));
  ex_list = ex_res[2];
  ex_set = Set(Vec(ex_list));

  res = qfminim(Gred, bnd, max_vecs);
  if(res[1] > 2 * max_vecs, print("OVERFLOW_QF ", m, " ", res[1]); quit(2));
  if(res[1] != 2 * #ex_list, print("ERR_CNT_MISMATCH ", m, " ", res[1], " ", #ex_list); quit(3));
  Vsol = res[3];
  qf_set = Set(vector(matsize(Vsol)[2], kk, canon_sign(Vec(Vsol[, kk]))));
  if(ex_set != qf_set, print("ERR_SET_MISMATCH ", m); quit(3));

  for(kk = 1, #ex_list,
    yv = ex_list[kk]~;
    nm = yv~ * Gred * yv;
    if(nm < F * p, print("ERR_SMALL ", nm); quit(4));
    if(nm == F * p,
      cv = Bred * yv;
      al = sum(u = 1, F, cv[u] * E2Z[, u]);
      alc = sum(u = 1, F, cv[u] * E2Z[, conj_idx(u)]);
      if(nfeltmul(nf, al, alc) != one_p, print("ERR_ALNORM"); quit(4));
      print1("VEC");
      for(u = 1, F, print1(" ", cv[u]));
      print("");
      nvecs++;
    );
  );
);
print("DONE ", N, " ", nvecs);
quit(0);
};
"""

def preflight_and_unit_tests():
    check_flat_braces("SINGLE_GP_TMPL", SINGLE_GP_TMPL)
    check_flat_braces("COMP_GP_TMPL", COMP_GP_TMPL)
    # 1. Confirm exec_gp_strict rejects a GP runtime error that still reaches quit(0)
    rejected = False
    try:
        exec_gp_strict('1/0;\nprint("FAKE_OK");\nquit(0);\n', "stderr-gate-test", 10)
    except RuntimeError:
        rejected = True
    assert rejected, "exec_gp_strict failed to reject stderr error with exit 0!"

    # 2. Check assigned variable names for built-in collisions
    own = {"canon_sign", "exact_enum", "extract_eta", "ext2", "lmul", "ext_comp", "conj_idx"}
    names = set()
    for tmpl in (SINGLE_GP_TMPL, COMP_GP_TMPL):
        body = re.sub(r"/\*.*?\*/", "", tmpl, flags=re.S)
        for m in re.finditer(r"(?<![=!<>])\b([A-Za-z_][A-Za-z0-9_]*)\s*=(?!=)", body):
            names.add(m.group(1))
    names -= own
    lines = ["{"] + [f'if(type({nm}) != "t_POL", print("ERR_COLL ", "{nm}"));' for nm in sorted(names)] + ['print("PRE_OK");', "quit(0);", "};"]
    out = exec_gp_strict("\n".join(lines), "name-preflight", 15)
    assert "PRE_OK" in out

    # 3. Brute-force unit tests on 4 small positive-definite forms + 2 non-PD + 1 cap test
    import itertools
    def bf_enum(G, bnd):
        n = len(G)
        # det/trace^(n-1) is a rigorous lower bound on the smallest eigenvalue
        from fractions import Fraction
        M = [[Fraction(x) for x in row] for row in G]
        det = Fraction(1)
        for i in range(n):
            pivot=M[i][i]; assert pivot>0
            det*=pivot
            for j in range(i+1,n):
                fac=M[j][i]/pivot
                for k in range(i,n): M[j][k]-=fac*M[i][k]
        trace=sum(G[i][i] for i in range(n))
        R=isqrt(int(Fraction(bnd*trace**(n-1),1)//det))
        res = set()
        for y in itertools.product(range(-R, R + 1), repeat=n):
            if not any(y): continue
            # rightmost nonzero positive
            for x in reversed(y):
                if x != 0:
                    if x < 0: y = None
                    break
            if y is None: continue
            nm = sum(y[i] * G[i][j] * y[j] for i in range(n) for j in range(n))
            if nm <= bnd:
                res.add(y)
        return sorted(res)

    cases = [
        ([[2, 0], [0, 3]], 6),
        ([[2, -1], [-1, 3]], 5),
        ([[2, 1, 0], [1, 3, -1], [0, -1, 4]], 6),
        ([[5, 0], [0, 7]], 4),
        ([[101, 10], [10, 1]], 2),
    ]
    def gp_m(M): return "[" + "; ".join(",".join(str(x) for x in r) for r in M) + "]"
    def gp_set(vs): return "Set([" + ",".join("[" + ",".join(str(x) for x in v) + "]" for v in vs) + "])"
    tlines = [EXACT_ENUM_GP, "{"]
    for idx, (G, bnd) in enumerate(cases):
        exp = bf_enum(G, bnd)
        tlines.append(f"r{idx} = exact_enum({gp_m(G)}, {bnd}, 500);")
        tlines.append(f"if(r{idx}[1] != 0 || Set(Vec(r{idx}[2])) != {gp_set(exp)}, print(\"ERR_UT_{idx}\"); quit(1));")
    tlines.append('if(exact_enum([1,2;2,1], 5, 500)[1] != -1, print("ERR_NONPD1"); quit(1));')
    tlines.append('if(exact_enum([0,0;0,1], 5, 500)[1] != -1, print("ERR_NONPD2"); quit(1));')
    tlines.append('if(exact_enum([1,0;0,1], 2, 2)[1] != 1, print("ERR_CAP"); quit(1));')
    tlines.append('print("UT_OK"); quit(0); };')
    out_ut = exec_gp_strict("\n".join(tlines), "exact-enum-unit-tests", 15)
    assert "UT_OK" in out_ut
    print(f"Preflight + stderr-gate + 5 brute-force LDL unit tests ({[len(bf_enum(G,b)) for G,b in cases]}) + non-PD + cap: OK", flush=True)

def brute_orbit_bitsets_single(v, p, q, g, f, max_u0, max_w):
    dq = (q - 1) // f
    U = v // q
    coset = [-1] * q
    val = 1
    for e in range(q - 1):
        coset[val] = e % f
        val = (val * g) % q
    seen = bytearray(v)
    S = [1] * (f + 1)
    mask0 = (1 << (max_u0 + 1)) - 1
    mask1 = (1 << (max_w + 1)) - 1
    csum = [0] * (f + 1)
    for a in range(v):
        if seen[a]: continue
        b, L = a, 0
        while not seen[b]:
            seen[b] = 1; L += 1; b = (p * b) % v
        assert b == a
        r = a % q
        if r == 0:
            if L <= max_u0: S[0] = (S[0] | (S[0] << L)) & mask0
            csum[0] += L
        else:
            c = coset[r]
            assert L % dq == 0
            step = L // dq
            if step <= max_w: S[c + 1] = (S[c + 1] | (S[c + 1] << step)) & mask1
            csum[c + 1] += step
    assert all(x == U for x in csum)
    for c in range(2, f + 1):
        assert S[c] == S[1]
    return S[0], S[1]

def run_single_group(q, f, plist, timeout_s=360):
    g = largest_prim_root(q)
    use_orbits = 1 if f >= 18 else 0
    prec = 200 if f >= 16 else 150
    code = render_template(SINGLE_GP_TMPL, {
        "__PREC__": str(prec), "__Q__": str(q), "__F__": str(f), "__G__": str(g),
        "__PLIST__": "[" + ",".join(str(p) for p in plist) + "]",
        "__USE_ORBITS__": str(use_orbits),
    })
    out = exec_gp_strict(code, f"(q={q}, f={f})", timeout_s)
    vecs_by_p = defaultdict(list)
    meta_by_p = {}
    nf_ok = False
    for line in out.splitlines():
        if not line.strip(): continue
        ps=line.split()
        if ps[0]=="NF_OK":
            assert not nf_ok and ps == ["NF_OK",str(q),str(f)], line
            nf_ok=True
        elif ps[0]=="VEC":
            assert nf_ok and len(ps)==f+2, line
            pp=int(ps[1]); assert pp in plist and pp not in meta_by_p, line
            vecs_by_p[pp].append([int(x) for x in ps[2:]])
        elif ps[0]=="DONE":
            assert nf_ok and len(ps)==4, line
            pp,nm,nv=map(int,ps[1:])
            assert pp in plist and pp not in meta_by_p and nv==len(vecs_by_p[pp]), line
            assert 1<=nm<=2**(f//2) and (use_orbits or nm==2**(f//2)), line
            meta_by_p[pp]=(nm,nv)
        else: raise RuntimeError(f"Unexpected GP output: {line}")
    assert nf_ok and set(meta_by_p) == set(plist), f"Incomplete output for (q={q}, f={f})"
    return g, vecs_by_p, meta_by_p

def run_comp_field(q2, f2, p, timeout_s=240):
    g2 = largest_prim_root(q2)
    code = render_template(COMP_GP_TMPL, {
        "__Q2__": str(q2), "__F2__": str(f2), "__G2__": str(g2), "__P__": str(p),
    })
    out = exec_gp_strict(code, f"(3*{q2}, p={p})", timeout_s)
    vecs, cnf_ok, nmasks = [], False, None
    for line in out.splitlines():
        if not line.strip(): continue
        ps=line.split()
        if ps[0]=="CNF_OK":
            assert not cnf_ok and ps==["CNF_OK",str(q2),str(2*f2)], line
            cnf_ok=True
        elif ps[0]=="VEC":
            assert cnf_ok and nmasks is None and len(ps)==2*f2+1, line
            vecs.append([int(x) for x in ps[1:]])
        elif ps[0]=="DONE":
            assert cnf_ok and nmasks is None and len(ps)==3, line
            nmasks=int(ps[1]); assert int(ps[2])==len(vecs)
        else: raise RuntimeError(f"Unexpected GP output: {line}")
    assert cnf_ok and nmasks == (1 << f2), f"Incomplete comp output for (3*{q2}, p={p})"
    return g2, vecs, nmasks

def filter_single_quotients(v, p, q, g, f, vecs):
    k, lam = 2 * p - 1, p - 1
    dq = (q - 1) // f
    U = v // q
    cands = []
    for c_raw in vecs:
        for sgn in (1, -1):
            c = [sgn * x for x in c_raw]
            sc = sum(c)
            if (k - dq * sc) % q != 0: continue
            u0 = (k - dq * sc) // q
            if not (0 <= u0 <= U): continue
            w = tuple(u0 + x for x in c)
            if any(x < 0 or x > U for x in w): continue
            assert u0 + dq * sum(w) == k
            assert u0 * u0 + dq * sum(x * x for x in w) == k + (U - 1) * lam
            cands.append((u0, w))
    if not cands:
        return "NORM_KILLED", [], []
    S0, S1 = brute_orbit_bitsets_single(v, p, q, g, f, max(u for u, _ in cands), max(max(w) for _, w in cands))
    valid = [(u, w) for u, w in cands if ((S0 >> u) & 1) and all((S1 >> x) & 1 for x in w)]
    return ("SURVIVED" if valid else "ORBIT_KILLED"), cands, valid

def mod3_triples_all(v, p):
    k, U3 = 2 * p - 1, v // 3
    out = set()
    for B in range(isqrt(4 * p // 3) + 1):
        rem = 4 * p - 3 * B * B
        A = isqrt(rem)
        if A * A != rem: continue
        for sA in (A, -A):
            if (k + sA) % 3 != 0: continue
            x0 = (k + sA) // 3
            if (k - x0 + B) & 1: continue
            y, z = (k - x0 + B) // 2, (k - x0 - B) // 2
            if 0 <= x0 <= U3 and 0 <= y <= U3 and 0 <= z <= U3:
                out.add((x0, y, z)); out.add((x0, z, y))
    return sorted(out)

def count_comp_int_matrices(v, p, q2, f2, vecs, m2_cands):
    d2 = (q2 - 1) // f2
    U12 = v // (3 * q2)
    m1_all = mod3_triples_all(v, p)
    hits = 0
    for c_raw in vecs:
        for sgn in (1, -1):
            c = [sgn * x for x in c_raw]
            r0, r1 = sum(c[:f2]), sum(c[f2:])
            cs = [c[j] + c[f2 + j] for j in range(f2)]
            for x_inf, x0, x1 in m1_all:
                n0, n1 = (x0 - x_inf) - d2 * r0, (x1 - x_inf) - d2 * r1
                if n0 % q2 != 0 or n1 % q2 != 0: continue
                del0, del1 = n0 // q2, n1 // q2
                for y_inf, w2 in m2_cands:
                    if (y_inf - del0 - del1) % 3 != 0: continue
                    b00 = (y_inf - del0 - del1) // 3
                    b10, b20 = b00 + del0, b00 + del1
                    if not (0 <= b00 <= U12 and 0 <= b10 <= U12 and 0 <= b20 <= U12): continue
                    b0j, ok = [], True
                    for j in range(f2):
                        nj = (w2[j] - y_inf) - cs[j]
                        if nj % 3 != 0: ok = False; break
                        val = b00 + nj // 3
                        if not (0 <= val <= U12): ok = False; break
                        b0j.append(val)
                    if not ok: continue
                    if all(0 <= c[j] + del0 + b0j[j] <= U12 and 0 <= c[f2 + j] + del1 + b0j[j] <= U12 for j in range(f2)):
                        hits += 1
    return hits

def positive_controls():
    # Fast positive controls (Paley f=6 + deg-4 survivor v=126,291 + marginals for 579867 & 599571)
    g43, v43, _ = run_single_group(43, 6, [11], timeout_s=60)
    assert filter_single_quotients(43, 11, 43, g43, 6, v43[11])[0] == "SURVIVED"
    g11, v11, _ = run_single_group(11, 2, [31573], timeout_s=60)
    _, _, val11 = filter_single_quotients(126291, 31573, 11, g11, 2, v11[31573])
    _, cv126, _ = run_comp_field(11, 2, 31573, timeout_s=60)
    assert count_comp_int_matrices(126291, 31573, 11, 2, cv126, val11) >= 1
    print("Positive controls (Paley v=43 f=6 + compositum v=126291 3*11): OK\n", flush=True)


def main():
    t0 = time.time()
    verify_inputs()
    preflight_and_unit_tests()

    with open("/content/prime_order_gordon_open_exclusions_v5_1227.csv") as f:
        v5 = list(csv.DictReader(f))
    with open("/content/gsi_100k_4_schmidt_exclusions.csv") as f:
        s4 = list(csv.DictReader(f))

    single_rows, comp_rows = [], []
    for r in v5 + s4:
        v, p, m, wit = int(r["v"]), int(r["p"]), r["method"], r["witness"]
        if m == "comp_norm_killed":
            if v == 169291: continue
            q1,q2=map(int,wit.split("*"))
            assert q1==3 and q2!=3 and v%(3*q2)==0
            assert validate_row(v,p,q2)==6
            assert p%3==1
            comp_rows.append((v, p, wit))
        elif "svp" in m:
            q = int(wit)
            f=validate_row(v,p,q)
            single_rows.append((v,p,q,f,m))
    assert len(single_rows) == 23 and len(comp_rows) == 2
    assert len({r[0] for r in single_rows+comp_rows}) == 25

    positive_controls()

    # 23 single-prime SVP rows (exact rational LDL == qfminim on EVERY ideal)
    by_qf = defaultdict(list)
    for v, p, q, f, m in single_rows:
        by_qf[(f, q)].append((v, p, m))

    report = {"method": "exact_rational_LDL_cross_checked_with_qfminim", "input_sha256": REQ_CSVS, "python_version": sys.version, "gp_version": subprocess.check_output(["gp","--version-short"],stdin=subprocess.DEVNULL,text=True,timeout=15).strip(), "single_prime": [], "compositum": []}
    for (f, q) in sorted(by_qf):
        tg = time.time()
        items = sorted(by_qf[(f, q)])
        plist = [p for _, p, _ in items]
        tlim = 600 if f >= 16 else 180
        print(f"  Running K_{q} (f={f}, n={len(plist)}, {'orbits' if f>=18 else 'ALL 2^r'})...", flush=True)
        g, vbp, mbp = run_single_group(q, f, plist, timeout_s=tlim)
        dt = time.time() - tg
        for v, p, orig_m in items:
            st, cands, _ = filter_single_quotients(v, p, q, g, f, vbp[p])
            nmasks, nvecs = mbp[p]
            assert st in ("NORM_KILLED", "ORBIT_KILLED"), f"FAILED on v={v} q={q}: {st}"
            print(f"    PASS v={v} p={p} [{dt:.2f}s] -> {st} (masks={nmasks}, vecs={nvecs}, cands={len(cands)})", flush=True)
            report["single_prime"].append({
                "v": v, "p": p, "q": q, "f": f, "g": g, "masks": nmasks,
                "vecs": nvecs, "int_cands": len(cands), "verdict": st, "orig": orig_m,
            })

    # 2 deg-12 compositum SVP rows (ALL 64 ideals, unfiltered mod-q2 integer quotients)
    print("\n  Running 2 deg-12 compositum rows (ALL 64 ideals each)...", flush=True)
    for v, p, wit in sorted(comp_rows):
        q1, q2 = map(int, wit.split("*"))
        assert q1 == 3
        f2 = (q2 - 1) // mult_order_prime(p, q2)
        assert f2 == 6
        tc = time.time()
        g2, vq2, _ = run_single_group(q2, f2, [p], timeout_s=120)
        _, cands2, _ = filter_single_quotients(v, p, q2, g2, f2, vq2[p])
        g2_c, vecs, nmasks = run_comp_field(q2, f2, p, timeout_s=300)
        assert g2_c == g2 and len(vecs) >= 6
        ih = count_comp_int_matrices(v, p, q2, f2, vecs, cands2)
        dt = time.time() - tc
        assert ih == 0, f"FAILED on v={v} (3*{q2}): ih={ih}"
        print(f"    PASS v={v} p={p} (3*{q2}, deg=12, ALL {nmasks} ideals) [{dt:.2f}s] -> COMP_NORM_KILLED (vecs={len(vecs)}, int_hits=0)", flush=True)
        report["compositum"].append({
            "v": v, "p": p, "q1": 3, "q2": q2, "deg": 12, "g2": g2,
            "masks": nmasks, "vecs": len(vecs), "int_hits": ih, "verdict": "COMP_NORM_KILLED",
        })

    assert len(report["single_prime"]) == 23 and len(report["compositum"]) == 2
    out_path = "/content/step3b_exact_report.json"
    tmp_path = out_path + ".tmp"
    with open(tmp_path, "w") as f:
        json.dump(report, f, indent=2)
        f.flush(); os.fsync(f.fileno())
    os.replace(tmp_path,out_path)
    with open(out_path, "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    print(f"\n=== STEP 3B-EXACT PASSED: 25 / 25 (EXACT RATIONAL LDL == qfminim) in {time.time()-t0:.2f}s ===")
    print(f"Saved {out_path} | SHA-256={sha}")
    print("Scope: Step 3B-exact only (the 25 non-169291 SVP rows).")

if __name__ == "__main__":
    if sys.argv[1:] == ["--smoke"]:
        preflight_and_unit_tests()
        positive_controls()
        g,vs,meta=run_single_group(127,18,[1429],timeout_s=60)
        assert meta[1429][0]==30
        assert filter_single_quotients(5715,1429,127,g,18,vs[1429])[0]=="NORM_KILLED"
        print("SMOKE PASSED: positive controls and orbit branch; no 25-row release report.",flush=True)
    elif not sys.argv[1:]:
        main()
    else:
        raise SystemExit("Unexpected arguments")
'''

worker=ROOT/"verify_svp_nf_exact.py"
worker.write_text(script_3b_exact)
log=ROOT/("step3b_smoke.log" if SMOKE_ONLY else "step3b_full.log")
report=ROOT/"step3b_exact_report.json"
old_stat=report.stat().st_mtime_ns if report.exists() else None
cmd=[sys.executable,"-u",str(worker)]
if SMOKE_ONLY: cmd.append("--smoke")
env=os.environ.copy()
env.pop("PYTHONOPTIMIZE",None)
env["PYTHONUNBUFFERED"]="1"
p=subprocess.Popen(cmd,stdin=subprocess.DEVNULL,stdout=subprocess.PIPE,
                   stderr=subprocess.STDOUT,text=True,bufsize=1,
                   start_new_session=True,env=env)
lines=queue.Queue()
def pump():
    try:
        for line in p.stdout:
            lines.put(line)
    finally:
        lines.put(None)
thread=threading.Thread(target=pump,daemon=True)
thread.start()
start=time.monotonic()
last_heartbeat=start
try:
    with log.open("w") as out:
        eof=False
        while not eof or p.poll() is None:
            rem=TOTAL_TIMEOUT_S-(time.monotonic()-start)
            if rem<=0: raise TimeoutError(f"Total verifier deadline {TOTAL_TIMEOUT_S}s reached.")
            try:
                line=lines.get(timeout=min(1,rem))
            except queue.Empty:
                if time.monotonic()-last_heartbeat>=30:
                    print(f"[still working: {time.monotonic()-start:.0f}s elapsed]",flush=True)
                    last_heartbeat=time.monotonic()
                continue
            if line is None:
                eof=True
            else:
                out.write(line); out.flush()
                print(line,end="",flush=True)
                last_heartbeat=time.monotonic()
        rc=p.wait(timeout=max(0.01,TOTAL_TIMEOUT_S-(time.monotonic()-start)))
except BaseException:
    try: os.killpg(p.pid,signal.SIGKILL)
    except ProcessLookupError: pass
    p.wait(timeout=5)
    print("Verifier stopped. See log:",log,flush=True)
    raise
print("Exit code:",rc,flush=True)
if rc!=0:
    raise RuntimeError(f"Verifier failed with code {rc}. See {log}")
if not SMOKE_ONLY:
    assert report.exists() and report.stat().st_mtime_ns!=old_stat, "No fresh report produced"
    print("Report SHA-256:",hashlib.sha256(report.read_bytes()).hexdigest(),flush=True)
    try:
        from google.colab import files
        files.download(str(report))
    except Exception as ex:
        print("Download from Colab sidebar:",ex)
