"""Round 145 referee (experimentalist): numerical check of scholar's L1 lemma and of C2.
Lambda = kQ/I over Q (exact rationals, sympy), I = given relations + all paths of length >= N (admissible).
Paths are tuples of arrow names in traversal order (first arrow first); Fosse writes them right to left.
P_j = Lambda e_j = paths starting at j; arrow a acts on the left by appending a at the end.
LHS (independent of the e_i Lambda e_j identification): sum_j dim of
  { f in Hom_Lambda(P_i, P_j) (solved as linear maps commuting with arrows and idempotents) :
    f(p*alpha) = 0 for every arrow alpha out of i, p in P_t(alpha) }   (p*alpha = "alpha then p")
  = dim Hom_K(P_i^*[1], Lambda) (no homotopies, two-term complex in degrees -1, 0).
RHS (the lemma): sum_j dim { x in e_i Lambda e_j (paths j -> i) : alpha.x = 0 (x then alpha) }.
Also reports the j = i summand S and whether e_i Lambda e_i = k e_i.
usage: .venv/bin/python workshop/rounds/145/experimentalist_lemma.py [nrandom] [seed]"""
import itertools, random, sys
import sympy as sp


class Alg:
    def __init__(self, n, arrows, rels, N):
        self.n, self.arrows = n, arrows  # arrows: dict name -> (s, t)
        paths = [((), v) for v in range(n)]  # (tuple, start vertex) ; trivial path e_v
        frontier = list(paths)
        for L in range(1, N + 1):
            new = []
            for p, s in frontier:
                end = self.end(p, s)
                for a, (sa, ta) in arrows.items():
                    if sa == end:
                        new.append((p + (a,), s))
            paths += new; frontier = new
        self.allp = paths; self.idx = {q: k for k, q in enumerate(paths)}
        W = []
        for p, s in paths:
            if len(p) >= N:
                W.append(self.vec({(p, s): 1}))
        for r in rels:  # r: dict path-tuple -> coeff, all paths same start/end
            (p0, ) = list(r)[:1]
            s0 = arrows[p0[0]][0]; e0 = self.end(p0, s0)
            for u, su in paths:  # prefix u ends at s0, suffix v starts at e0
                if self.end(u, su) != s0:
                    continue
                for v, sv in paths:
                    if sv != e0:
                        continue
                    d = {}
                    for p, c in r.items():
                        q = u + p + v
                        if len(q) <= N:
                            d[(q, su)] = d.get((q, su), 0) + c
                    if d:
                        W.append(self.vec(d))
        self.W = sp.Matrix.hstack(*W) if W else sp.zeros(len(paths), 0)
        self.Wr = self.W.rank() if W else 0

    def end(self, p, s):
        return self.arrows[p[-1]][1] if p else s

    def vec(self, d):
        v = sp.zeros(len(self.allp), 1)
        for q, c in d.items():
            v[self.idx[q]] += c
        return v

    def quotient_dim(self, vecs):
        """dim of span(vecs) in Lambda = V/W"""
        if not vecs:
            return 0
        M = sp.Matrix.hstack(self.W, *vecs) if self.Wr else sp.Matrix.hstack(*vecs)
        return M.rank() - self.Wr

    def basis(self, start=None, endv=None):
        """quotient basis (list of path keys) of paths with given start/end"""
        cand = [q for q in self.allp if (start is None or q[1] == start)
                and (endv is None or self.end(q[0], q[1]) == endv)]
        B = []; cur = [self.W[:, k] for k in range(self.W.shape[1])]
        base = sp.Matrix.hstack(*cur) if cur else None
        r0 = self.Wr
        for q in cand:
            v = self.vec({q: 1})
            M = sp.Matrix.hstack(base, v) if base is not None else v
            if M.rank() > r0:
                B.append(q); base = M; r0 += 1
        return B, base  # base spans W + span(B)

    def coords(self, d, B, base):
        """coordinates of vector d (dict) in quotient basis B; base = [W | B]"""
        v = self.vec(d)
        sol = base.gauss_jordan_solve(v)[0]
        sol = sol.subs({s: 0 for s in sol.free_symbols})
        return list(sol[-len(B):]) if B else []


def lhs_rhs(A, i):
    out = [a for a, (s, t) in A.arrows.items() if s == i]
    lhs = rhs = S = 0
    Bi, basei = A.basis(start=i)
    for j in range(A.n):
        Bj, basej = A.basis(start=j)
        # unknown linear map f: P_i -> P_j, matrix F (len Bj x len Bi)
        F = sp.Matrix(len(Bj), len(Bi), lambda r, c: sp.Symbol(f'f{r}_{c}'))
        eqs = []
        def img(d):  # f applied to element d (dict over path keys starting at i)
            c = sp.Matrix(A.coords(d, Bi, basei)) if Bi else sp.zeros(0, 1)
            return F * c
        def act(dvec_coords, a, B, base, start):  # left action of arrow a on element given by coords
            d = {}
            for k, q in enumerate(B):
                if dvec_coords[k] != 0 and A.end(q[0], q[1]) == A.arrows[a][0] and len(q[0]) < 50:
                    nq = (q[0] + (a,), q[1])
                    if nq in A.idx:
                        d[nq] = d.get(nq, 0) + dvec_coords[k]
            return sp.Matrix(A.coords(d, B, base)) if d else sp.zeros(len(B), 1)
        # module map: f(a.q) = a.f(q) for each basis q of P_i and arrow a; f(e_v q) = e_v f(q)
        for k, q in enumerate(Bi):
            eq = sp.zeros(len(Bi), 1); eq[k] = 1
            fq = F * eq
            ev = A.end(q[0], q[1])
            for r, q2 in enumerate(Bj):  # idempotent: f(q) supported on paths ending at ev
                if A.end(q2[0], q2[1]) != ev:
                    eqs.append(fq[r])
            for a in A.arrows:
                if A.arrows[a][0] != ev:
                    continue
                nq = (q[0] + (a,), q[1])
                left = img({nq: 1}) if nq in A.idx else sp.zeros(len(Bj), 1)
                # a . f(q): f(q) is a combination; compute symbolically per basis element
                right = sp.zeros(len(Bj), 1)
                for r, q2 in enumerate(Bj):
                    if A.end(q2[0], q2[1]) == ev:
                        n2 = (q2[0] + (a,), q2[1])
                        if n2 in A.idx:
                            right += fq[r] * sp.Matrix(A.coords({n2: 1}, Bj, basej))
                eqs += list(left - right)
        homeqs = list(eqs)
        # kill-condition: f(p*alpha) = 0, p in P_t(alpha)
        for a in out:
            Bt, _ = A.basis(start=A.arrows[a][1])
            for q in Bt:
                nq = ((a,) + q[0], i)
                if nq in A.idx:
                    eqs += list(img({nq: 1}))
        syms = list(F)
        def nulldim(E):
            if not syms:
                return 0
            M = sp.Matrix([[sp.diff(e, s) for s in syms] for e in E]) if E else sp.zeros(1, len(syms))
            return len(syms) - M.rank()
        lhs += nulldim(eqs)
        # RHS: x in e_i Lambda e_j = paths j -> i ; alpha.x = x then alpha
        Bx, basex = A.basis(start=j, endv=i)
        if Bx:
            Bfull, basefull = A.basis(start=j)
            cols = []
            for q in Bx:
                imgs = []
                for a in out:
                    nq = (q[0] + (a,), j)
                    imgs += A.coords({nq: 1}, Bfull, basefull) if nq in A.idx else [0] * len(Bfull)
                cols.append(imgs)
            M = sp.Matrix(cols).T
            d = len(Bx) - M.rank()
            rhs += d
            if j == i:
                S = d
    eii = len(A.basis(start=i, endv=i)[0])
    return lhs, rhs, S, eii


def show(name, A, i):
    l, r, S, eii = lhs_rhs(A, i)
    print(f'{name}: vertex {i}: Hom(P*[1],L)={l} lemma={r} {"OK" if l == r else "MISMATCH"} '
          f'J={r - S} S(j=i)={S} dim e_iLe_i={eii}')
    return l, r, S, eii


if __name__ == '__main__':
    # 1. 2-cycle i=0 -a-> 1 -b-> 0, relation b a b = 0 (traversal b,a,b): e_0 L e_0 = <e_0, ab>, yet S = 0
    A = Alg(2, {'a': (0, 1), 'b': (1, 0)}, [{('b', 'a', 'b'): 1}], 4)
    show('2-cycle, I=(bab)', A, 0)
    # 2. same quiver, I=(aba): S != 0 (the C2 extra term)
    A = Alg(2, {'a': (0, 1), 'b': (1, 0)}, [{('a', 'b', 'a'): 1}], 4)
    show('2-cycle, I=(aba)', A, 0)
    # 2b. I=(aba, bab): J = 0 but S = 1, so Fosse's hypothesis fails while the record's J says go
    A = Alg(2, {'a': (0, 1), 'b': (1, 0)}, [{('a', 'b', 'a'): 1}, {('b', 'a', 'b'): 1}], 4)
    show('2-cycle, I=(aba,bab)', A, 0)
    # 3. commutative square 0->1->3, 0->2->3 with a c - b d, vertex 0 and 1
    A = Alg(4, {'a': (0, 1), 'c': (1, 3), 'b': (0, 2), 'd': (2, 3)}, [{('a', 'c'): 1, ('b', 'd'): -1}], 3)
    for v in (0, 1, 2):
        show('comm. square', A, v)
    # 4. A3 linear with zero relation, vertex 1: Fosse's own "not possible" example
    A = Alg(3, {'a': (0, 1), 'b': (1, 2)}, [{('a', 'b'): 1}], 3)
    show('A3, ab=0', A, 1)
    # 5. random monomial/binomial algebras, n <= 4, possibly cyclic, no loops
    nr = int(sys.argv[1]) if len(sys.argv) > 1 else 40
    rnd = random.Random(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    bad = cnt = sneq = 0
    for t in range(nr):
        n = rnd.randint(2, 4)
        arr = {}
        for k in range(rnd.randint(n - 1, n + 2)):
            s, u = rnd.sample(range(n), 2)
            arr[f'x{k}'] = (s, u)
        N = rnd.randint(2, 4)
        A0 = Alg(n, arr, [], N)
        long = [q for q, s in A0.allp if 2 <= len(q) <= N - 1]
        rels = []
        for _ in range(rnd.randint(0, 2)):
            if long:
                p = rnd.choice(long)
                same = [q for q, s in A0.allp if len(q) >= 2 and q != p and q[0] and
                        arr[q[0]][0] == arr[p[0]][0] and arr[q[-1]][1] == arr[p[-1]][1]]
                if same and rnd.random() < 0.4:
                    rels.append({p: 1, rnd.choice(same): -1})
                else:
                    rels.append({p: 1})
        A = Alg(n, arr, rels, N)
        for v in range(n):
            if not any(s == v for s, _ in arr.values()):
                continue
            l, r, S, eii = lhs_rhs(A, v)
            cnt += 1
            if l != r:
                bad += 1; print('MISMATCH', n, arr, rels, N, v, l, r)
            if eii > 1 and S == 0:
                sneq += 1
    print(f'random: {nr} algebras, {cnt} vertices with an out-arrow, {bad} mismatches, '
          f'{sneq} vertices with e_iLe_i != k e_i but S = 0')
