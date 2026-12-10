"""Round 150, scholar: L4 (Rickard via Keller 3.12) and Step 4 (library child = Fosse's printed rule).

Usage (from the repository root):
  .venv/bin/python -I workshop/rounds/150/scholar_l4.py keller K.tex [K.txt]
      K.tex = gunzipped e-print of math/0601185v5, K.txt = `pdftotext -layout` of its PDF.
      Counts the shared theorem counter per \\section, checks claimed numbers (one planted
      wrong number as control), and reports what Section 3 says about D^b / mod / K^b / proj.
  .venv/bin/python -W ignore workshop/rounds/150/scholar_l4.py fosse
      Printed-text checks on research/literature/sources/2112.08129v2 (hypothesis wording,
      Step 3 'minimal', Step 7 tails, worked example), and the procedure.py docstring sentence.
  .venv/bin/python -W ignore workshop/rounds/150/scholar_l4.py step7
      Fosse's two worked examples run through the library (truth) and through a planted
      library whose step 7 drops every tail (candidates of length 1 only): the printed
      tail relations must be in the truth child's ideal and missing from the plant's.
"""
import contextlib
import io
import re
import sys

FOSSE = "research/literature/sources/2112.08129v2-fosse-combinatorial-tilting-mutation.tex"
SHARED = ("theorem", "corollary", "lemma", "proposition", "conjecture", "definition", "remark")


def keller(tex, txt=None):
    lines = open(tex, encoding="latin-1").read().split("\n")
    sec, count, where = 0, 0, {}
    env = re.compile(r"\\begin\{(%s)\}" % "|".join(SHARED))
    for n, line in enumerate(lines, 1):
        if re.match(r"\s*\\section\{", line):
            sec, count = sec + 1, 0
        for m in env.finditer(line):
            count += 1
            where[n] = (m.group(1), "%d.%d" % (sec, count))
    claims = [(1047, "3.12", "thm:Rickard"), (799, "3.7", "compact iff per"),
              (739, "3.4", "characterization of compact objects"),
              (1047, "3.11", "PLANTED wrong number")]
    for line, num, what in claims:
        got = where.get(line, ("none", "-"))
        print("claim l.%d = %s (%s): source has %s %s -> %s"
              % (line, num, what, got[0], got[1], "MATCH" if got[1] == num else "NO MATCH"))
    s4 = next(n for n, l in enumerate(lines, 1) if n > 490 and re.match(r"\s*\\section\{", l))
    s3 = "\n".join(lines[489:s4 - 1])
    print("Section 3 = l. 490-%d" % (s4 - 1))
    # Round 150 revision (referee item 1): every prose pattern is whitespace-tolerant (\s+ spans
    # the line break), and prose hits are reported with their line numbers.
    for pat in [r"\\cd\^b", r"\\cd\(\\ca\)", r"\\per", r"proj\b", r"projective", r"\\mod\b", r"\\Mod\b",
                r"K\^b", r"finite\s+global", r"right\s+dg"]:
        print("  Section 3 occurrences of %-16s %d" % (pat, len(re.findall(pat, s3))))
    whole = "\n".join(lines)
    print("  whole paper: 'proj' %d, '\\cd^b' %d, 'K^b' %d"
          % (len(re.findall(r"proj\b", whole)), len(re.findall(r"\\cd\^b", whole)),
             len(re.findall(r"K\^b", whole))))
    def lineof(pos):
        return whole.count("\n", 0, pos) + 1
    for pat in [r"finite\s+global", r"global\s+dimension", r"bounded\s+derived",
                r"bounded\s+complexes\s+of\s+projective", r"homotopy\s+category\s+of\s+bounded",
                r"finite[- \t\n]+dimensional", r"noetherian", r"coherent"]:
        hits = [lineof(m.start()) for m in re.finditer(pat, whole)]
        print("  whole paper %-42s %d at l. %s" % (pat, len(hits), hits))
    if txt:
        t = open(txt, encoding="utf-8", errors="replace").read()
        for s in ["Theorem 3.12 (Rickard", "Corollary 3.7. An object of D(A) is compact iff it lies in per(A)",
                  "Theorem 3.4 (Characterization of compact objects", "Theorem 3.11 (Rickard"]:
            print("PDF %-70s %s" % (repr(s), "FOUND" if s in re.sub(r"\s+", " ", t) else "MISSING"))


def fosse():
    src = open(FOSSE, encoding="utf-8").read().split("\n")
    def show(n, needle):
        ok = needle in src[n - 1]
        print("Fosse l.%d contains %r: %s" % (n, needle, "YES" if ok else "NO"))
    show(136, r"\label{theorem:mainResult}")
    show(137, r"We assume that $\Hom_\Lambda(P_i^*[1], \Lambda)=0$ for all $i\neq 0$")
    show(152, r"A minimal relation $r\colon i\dashrightarrow k$ is replaced by an arrow")
    show(165, r"collection of (linear combinations of) paths $t(r)\rightarrow l$")
    show(132, r"For each nonzero path ending in vertex $i$, there must be at least one arrow out of $i$")
    show(873, r"by step 4 the relation $1\dashrightarrow 4$ becomes an arrow")
    show(873, r"by step 7 we get a relation $1^*\dashrightarrow 5$")
    show(758, r"minimal relations in $Q$ starting in $i$")
    doc = " ".join(open("quivermutation/procedure.py", encoding="utf-8").read().split())
    s = "The paper states the case where every `s_P` is trivial"
    print("procedure.py docstring contains %r: %s" % (s, "YES" if s in doc else "NO"))


def step7():
    import quivermutation as qm
    from quivermutation import arrowPaths as ap
    from quivermutation import pathAlgebra as P
    from quivermutation import procedure as pr

    def build(arrows, rels):
        pa = P.PathAlgebra()
        pa.add_arrows_from([list(a) for a in arrows])
        pa.add_rels_from([[list(p) for p in r] for r in rels])
        return pa

    def child(pa, v):
        with contextlib.redirect_stdout(io.StringIO()):
            return qm.reducePathAlgebra(qm.quiverMutationAtVertex(pa, v))

    def zero(pa, verts):
        """Is the (unique) path through verts zero in pa?  Needs one arrow per step."""
        q, rels = pa.quiver, pr.relationsFrom(pa)
        path = tuple(next((a, b, k) for (a, b, k) in q.edges(keys=True) if (a, b) == (x, y))
                     for x, y in zip(verts, verts[1:]))
        return ap.isInIdeal(q, rels, ap.combination([path]))

    cases = [
        ("Fosse Sect.3 example, i = 3, printed step-7 relation h.rbar = 0 (3*,6,7)",
         [(1, 2), (2, 3), (3, 4), (3, 5), (4, 6), (5, 6), (6, 7)],
         [[(1, 2, 3)], [(3, 4, 6), (3, 5, 6)], [(4, 6, 7)], [(5, 6, 7)]], 3, (3, 6, 7)),
        ("Fosse Sect.6 A_{6,3}, i = 1, printed step-7 relation 1* -> 4 -> 5 = 0",
         [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6)],
         [[(1, 2, 3, 4)], [(2, 3, 4, 5)], [(3, 4, 5, 6)]], 1, (1, 4, 5)),
    ]
    real = pr._pathsOutOfMutatedVertex
    for label, arrows, rels, v, tail in cases:
        pa = build(arrows, rels)
        gate = qm.mutationIsPossibleAtVertex(pa, v)
        truth = zero(child(pa, v), tail)
        pr._pathsOutOfMutatedVertex = lambda q, i, t: [p for p in real(q, i, t) if len(p) == 1]
        try:
            plant = zero(child(pa, v), tail)
        finally:
            pr._pathsOutOfMutatedVertex = real
        print("%s\n   gate %s | truth child: %s | planted no-tail step 7: %s"
              % (label, gate, "ZERO (as printed)" if truth else "NONZERO (NO)",
                 "ZERO" if plant else "NONZERO (NO, plant caught)"))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "keller":
        keller(*sys.argv[2:4])
    elif cmd == "fosse":
        fosse()
    elif cmd == "step7":
        step7()
