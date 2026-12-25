"""Round 163 skeptic: (rows) recompute every 'product kills' row of rounds/162/toolsmith_k0cert.out with skeptic_k0res;
(ret) first returns of all uniserials at the six by rounds/159/skeptic_nu3 (stable category, no K0), against the pairs
and the one-factor lists; (chi) which one-digit neighbours passing the recorded pair have the same Coxeter polynomial.
Usage (repo root): .venv/bin/python workshop/rounds/163/skeptic_k0cmp.py rows|ret|chi"""
import ast, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); mode = sys.argv[1]
sys.argv = ['x', 'none']
src = open(os.path.join(H, 'skeptic_k0res.py')).read().rsplit('\n{', 1)[0]
exec(compile(src, 'skeptic_k0res', 'exec'))
R = os.path.join(H, '..')
def digits(name):
    m = re.fullmatch(r'N_(\d+)\((\d+)\)', name) or re.fullmatch(r'(\d+):(\d+)', name)
    return (m[2] * (int(m[1]) - int(m[2])) + '0' * (int(m[2]) - 2)) if m else name
if mode == 'rows':
    n = bad = 0
    for l in open(os.path.join(R, '162/toolsmith_k0cert.out')):
        if 'product kills' not in l: continue
        name = l.split()[0]; f, g = map(ast.literal_eval, re.findall(r'\(\d+, \d+\)', l.split('|')[1])[:2])
        k = int(re.search(r'kills (\d+)/', l)[1])
        al = [ast.literal_eval(x) if x[0] == '[' else [] for x in re.findall(r"alone (\[.*?\]|-)", l)]
        A = Lna(digits(name)); mine = (len(A.killed(f, g)), A.killed(f), A.killed(g)); n += 1
        if not A.ok or mine != (k, al[0], al[1]): bad += 1; print('DIFFERS', l.strip()[:120], mine)
    print(f'rows recomputed {n}, different {bad}')
elif mode == 'ret':
    sys.path.insert(0, os.path.join(R, '159')); import skeptic_nu3 as nu3
    for name, (d, f, g) in SIX.items():
        alg = nu3.Alg(d); assert not nu3.builtin(alg); c = {}; simp = {}
        for o, a, b in nu3.objects(alg, 'U'):
            r = nu3.first_return(alg, a, b, max(sum(f), sum(g)), 4000)[0]
            if r: c[r] = c.get(r, 0) + 1; simp.setdefault(r, []).extend([a] if a == b else [])
        A = Lna(d)
        print(f'{name:12} returns (p, q): number {c}; simples {simp}; = K0 lists: {sorted(simp.get(f, [])) == A.killed(f) and sorted(simp.get(g, [])) == A.killed(g)}; pairs = recorded: {set(c) == {f, g}}')
else:
    import sympy as sp
    for name, (d, f, g) in SIX.items():
        chi = lambda A: sp.Matrix(A.col).charpoly().all_coeffs()
        A0 = Lna(d); ref = chi(A0); seen = {tuple(A0.U[1:])}; p = same = diff = lists = 0
        for i, c in cart(range(len(d)), '023456789'):
            try: A = Lna(d[:i] + c + d[i + 1:])
            except ValueError: continue
            if tuple(A.U[1:]) in seen: continue
            seen.add(tuple(A.U[1:])); q = chi(A) == ref; pas = len(A.killed(f, g)) == A.n
            p += pas; same += pas and q; diff += q and not pas
            lists += pas and (A.killed(f), A.killed(g)) == (A0.killed(f), A0.killed(g))
        print(f'{name:12} neighbours passing {p}, of these same chi {same}, same one-factor lists {lists}; same chi but not passing {diff}')
