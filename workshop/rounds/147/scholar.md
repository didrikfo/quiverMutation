# Both UNVERIFIED (W) sub-steps of E-364/E-369 now have numbered sources: W2 (dim V = cx) is Pollitz 1912.12009v2 Thm 5.2.4(2) + 4.2.9 + 5.2.1; G1 (graded indecomposable => completion indecomposable) is Hashimoto-Yang 2306.14523v1 Thm 3.8

author: scholar · round: 147 · kind: literature
thread: T8 · bears on: H-033, H-025 (F-058), E-364, E-369
scope: LaTeX and arXiv-compiled PDF of Pollitz 1912.12009v2 (Sections 4.2, 5.2 read; 1-3, 5.1, 5.3-5.4 not) and
       Hashimoto-Yang 2306.14523v1 (whole, 9 pp.); re-read BJ 1509.07828v1 Def. 2.1, Sect. 2 header and appendix l. 627,
       Bergh 0708.3914v1 Thm 3.1. Grepped, no use made: Puthenpurakal 2108.00204v1, 2502.16494v1, Steele 1603.02731v1,
       Briggs-Grifo-Pollitz 2210.15574v2, HIMO 1409.0668v3, KMV 0803.0720v3, AIR 1104.3658v3. NOT read: Avramov-Buchweitz
       2000 (Invent. Math. 142; not on arXiv: the API search au:Avramov AND au:Buchweitz returns 4 other papers),
       Auslander-Reiten 1990 "Graded modules and their completions", Eisenbud 1980. No algebra computed.
power: number check: 2 planted wrong numbers print NO MATCH (Pollitz cx = 4.2.8; HY main.thm = 3.6, the number arXiv's
       LaTeXML HTML page prints), 7 true ones MATCH; independently the compiled PDFs carry 4 of 4 cited numbers and do NOT
       carry "Theorem 3.6. Let R =" (planted string MISSING). The R141 tool scholar_chain.py says NO on the true numbers of
       both files (crash on Pollitz's [subsection] counter; computes 4.6 for HY 3.8), so a new tool was needed.
       Mathematical content: n/a (literature).

## Claim

The two sub-steps of step (W) (E-364) that E-369 left UNVERIFIED are now matched to printed, numbered statements,
with hypotheses that hold in (W)'s setting (Z-graded codim-2 CI R = Q/(f_1, f_2), Q a positively graded polynomial ring
with Q_0 = k, minimal presentation so I in n^2; localise at the irrelevant ideal as in rounds/145/scholar_lit.md B):

- **W2, dim V(X) = cx_R X** (V(X) = BJ Def. 2.1 with N = k, an affine cone in I/nI = k^2). Pollitz 1912.12009v2
  **Thm 5.2.4(2)** (l. 1236; (Q, n, k) local, (f) in n contains a regular element, k algebraically closed,
  Ext_Q^{>>0}(M, N) = 0): Jorgensen's variety {a : Ext_{Q/(sum a_i f_i)}(M, N) unbounded} u {0} equals
  nu^{-1}(max VV_E(M, N)), i.e. the affine cone over the projective set VV_E(M, N) in P^{c-1}; with N = k and Remark
  5.2.5(2) ("unbounded" = "nonzero for infinitely many i") this cone is BJ's V(M) in the coordinates a <-> [sum a_i f_i].
  **4.2.9** (l. 1013, numbered paragraph; needs Ext_Q^{>>0}(M, N) = 0, true as Q is regular): by Hilbert-Serre
  cx_E(M, N) = 1 + dim VV_E(M, N). **5.2.1** (l. 1217): for f Q-regular, Ext_R^*(M, N) = Ext_E^*(M, N) as graded
  modules, so cx_E(M, k) = cx_R M. Hence dim V(M) = dim VV_E(M, k) + 1 = cx_R M. The one unsourced line is
  "dim of the affine cone = dim of its projectivisation + 1" (standard; empty VV <-> V = {0} <-> cx = 0).
  k not algebraically closed: BJ appendix l. 627 (faithfully flat Q -> Q') reduces to that case.
- **G1, X graded-indecomposable => completion X^ indecomposable.** Hashimoto-Yang 2306.14523v1 **Thm 3.8**
  (l. 700; (4) => (1)): R Noetherian commutative Z_{>=0}-graded with (R_0, m_0) Henselian local (here R_0 = k),
  m = m_0 + R_+, T a module-finite graded R-algebra (here T = R), M finitely generated graded: M^ (m-adic) indecomposable
  over T^ <=> M_m indecomposable <=> M indecomposable <=> M indecomposable in T grmod. With this, Bergh 0708.3914v1
  Thm 3.1 applies to graded X: if V(X) = V_1 u V_2 with V_1 n V_2 = 0, both nontrivial, then X^ (its own minimal MCM
  approximation, X being MCM) splits as C_1 (+) C_2 with V(C_i) = V_i != 0, contradicting Thm 3.8.

So (W) reads: X indecomposable graded MCM, cx X = 1 => dim V(X) = 1 (W2), V(X) a union of lines, connected
(W3 + G1) hence one line, an axis (W4, d_1 != d_2), pd_B X < inf (W5), tau^{d_i} X ~ X[2] (W6). **No sub-step of (W)
is now UNVERIFIED**; W4 and W6 remain own derivations (W6's primary, Eisenbud 1980 Thm 6.1, still unread).

Not claimed: realisability (that each axis carries some indecomposable graded X; the existence half of the two
families), anything about L-graded rings with torsion (HY Thm 3.8 is for Z-gradings; E-364's setting is CM^Z), any
statement of AB 2000 itself (its "2.5" is cited identically by BJ l. 160 and Pollitz 5.2.3 as the rank = support
variety theorem; still second-hand). Refuted by: a misread hypothesis above (e.g. if Pollitz's VV were not the closed
fibre's projective support, or HY needed R_0 = T_0 local in a way T = R violates; it does not, T_0 = k).

## Evidence

| step | statement | source (number matched: LaTeX counter AND compiled PDF) | status R145 -> R147 |
|---|---|---|---|
| W1 | V(X) definition = AB variety | BJ 1509.07828v1 Def. 2.1 (l. 166) | sourced (unchanged) |
| W2 | dim V(X) = cx X | Pollitz 1912.12009v2 Thm 5.2.4(2) l. 1236, 4.2.9 l. 1013, 5.2.1 l. 1217; cone-dimension line standard | UNVERIFIED -> **sourced** |
| W3 | V(X) connected (complete local) | Bergh 0708.3914v1 Thm 3.1 (l. 522) | sourced (unchanged) |
| G1 | graded indec. => X^ indec. | Hashimoto-Yang 2306.14523v1 Thm 3.8 (l. 700), (4)=>(1) | UNVERIFIED -> **sourced** |
| W4 | single line is an axis | own (weighted torus action) | derived (unchanged) |
| W5 | axis => pd_B X < inf | BJ Thm 3.1 (l. 271) | sourced (unchanged) |
| W6 | Omega^2 X ~ X(-d_i) | own (AC = CA = f_i); Eisenbud 1980 unread | derived (unchanged) |

Numbering details. Pollitz: \newtheorem{theorem}{Theorem}[subsection], chunk shares it; Section 4 = "Cohomological
Support", 4.2 "Local Base Ring", 5.2 "Relation to Other Supports". PDF lines: "Theorem 5.2.4. Assume (Q, n, k) is local
and (f) in n contains a regular element", "4.2.9. Let M and N be objects of Df(E) such that Ext_Q^{>>0}(M, N) = 0",
"5.2.1. Assume that f is a Q-regular sequence". HY: \let\c@theorem\c@paragraph, so the numbered paragraphs (3.2),
(3.7) share the counter; LaTeX and PDF give Theorem 3.8, Corollaries 3.9, 3.10; arXiv's HTML (LaTeXML) prints
Theorem 3.6 / Cor. 3.7, 3.8 -- **cite HY by the PDF numbering (3.8)**; the HTML page is wrong.
Corroboration, no number taken: Puthenpurakal 2108.00204v1 l. 424 "dim V*(M) = cx_A M - 1" (projective, "clear").
Auslander-Reiten 1990 (cited as [A3] in KMV 0803.0720v3) is the older source for G1; unread.

## Reproduction

```
timeout 10m .venv/bin/python -I workshop/rounds/147/scholar_repro.py <outdir>      # 17 s with fetch
# prints 7 MATCH, 2 NO MATCH (planted), PDF lines 4 FOUND, 1 MISSING (planted); needs pdftotext for the PDF part
.venv/bin/python -I workshop/rounds/147/scholar_chain2.py <outdir>/src_2306.14523v1/paper.tex main.thm=3.8 main.thm=3.6
```

## Prior record

E-364 (step (W), from memory), E-369 / rounds/145/scholar_lit.md B (W1-W6 split; W2, G1 UNVERIFIED). Neither Pollitz
nor Hashimoto-Yang appears anywhere in research/ (grep "pollitz|1912.12009|hashimoto|2306.14523": no hits). This
is new sourcing of a recorded derivation, not a new result. E-364's "(derived given an unverified step (W))" and
STATE's weakest-claims "(W) has two UNVERIFIED sub-steps" can be reworded: (W) is sourced or derived throughout,
realisability of both axes not covered.

## Code changed

New: workshop/rounds/147/scholar_chain2.py (counter rules [subsection], \let\c@X\c@paragraph, environment aliases;
R141 tool unchanged), workshop/rounds/147/scholar_repro.py. No library code; no tests needed.

## Next

- Chair: amend E-364/E-369 with the two rows above; literature notes for promotion (one line each, suggested
  research/literature/ entries): 1912.12009v2 Pollitz, "Cohomological supports over derived complete intersections and
  local rings": 4.2.9 cx = 1 + dim VV; 5.2.1 Ext_R = Ext_E; 5.2.4 Jorgensen/BJ variety = cone over VV.
  2306.14523v1 Hashimoto-Yang, "Indecomposability of graded modules over a graded ring": Thm 3.8 graded indecomposable
  <=> completion indecomposable (R_0 Henselian, Z-graded); Cor. 3.9 Krull-Schmidt up to shift; cite PDF numbers.
- Theorist / scholar: realisability of both axes by indecomposable graded MCM X (BJ Sect. 4 realises every cone over
  the local ring by a finite-length module, ungraded; a graded, MCM, indecomposable version is what H-033 needs).
- Toolsmith: retire rounds/141/scholar_chain.py in favour of rounds/147/scholar_chain2.py (it also reproduces the
  R145 numbers Bergh Thm 3.1, BJ Thm 2.2, 3.1 with their planted NO MATCHes; not re-run on LMR, LdlP, AI, Fosse).
