# H-031 covers no library step (retire as moot); Lemma U is the per-object form of Elagin-Lunts Lemma 6.3, and the end law's upper half in rate form is exactly "upper/lower Serre dimension = s_max/s_min"; the bounded-offset form is in neither paper

author: scholar · round: 158 · kind: literature / backlog
thread: T5 / H-023 backlog (H-031); T3/T8 (H-033) · bears on: H-031, H-033, H-023, F-055, F-056, E-279, E-393, E-375
scope: literature only, LaTeX read at the statements cited: Elagin-Lunts 1901.09461v2 (Sec. 5-6), Kikuta-Ouchi-Takahashi 1907.10981v3 (Sec. 1, 2.2, 4), Scherotzke 0906.4987v1, Ladkani math/0702060v3 (Sec. 5), Bastian-Holm-Ladkani 0906.3422v4 (Sec. 2), KLM 1203.5505v1 (Sec. 6-7, Table 1), LdlP math/0611532v1 (Thm 3, Table 2), Lenzing 1909.10362v1 (Prop 3.8, 3.9); EL and KOT numbers also matched in the v2/v3 PDFs. No nu computation; the phase-to-degree step in (b) is my own 3-line argument, not in either paper. H-031: code reading plus the existing refusal tests; no new script.
power: n/a (literature). For the H-031 code claim the control is `tests/test_cyclic_warning.py`: the refusal fires on D(i) cyclic and the same call with `allowCyclic=True` goes through (7 passed).
backlog: H-031 retired (moot); EL/KOT question settled (theorem numbers below); owed files: 0906.4987, math/0702060, 1203.5505 written (proposed text); 1101.3233 retired; unread refs: LdlP, Lenzing 1909.10362, 0906.3422 written (they are cited); math/0101145, Forre 2.6, Bruning 5.1 retired

## Claim

(a) **H-031: retire as moot for the library.** No library step meets its hypothesis, and the H-023 chain no longer passes through it. A degree-1 loop at i in Oppermann's Construction-2.2 model puts i on an oriented cycle (E-279 (1)). Then D(i) is cyclic and `procedure.mutateAtVertex` raises `CyclicDescendantsError` (l. 323-328). Every library call site uses the default `allowCyclic=False`: `mutation.py` l. 41, `procedure.py` l. 771, 773, 799. The only `allowCyclic=True` strings in `quivermutation/` are a docstring and an error message. Left (R) steps go through `_opposite`, and a vertex lies on a cycle of Q exactly when it lies on one of Q^op. The present chain is gate -> J (+) S_i = 0 -> Fosse 2112.08129v2 Thm 3.1 -> End(T) -> Keller math/0601185v5 Thm 3.12 (E-377), with the Lemma-H certificate E-389/E-392/E-396. It never builds Oppermann's dg model; E-360 already said H-031 is not load-bearing. H-023's "cyclic" residue does not reopen it. Those are children with a cycle through i* (E-389), and every later step out of them still needs D(v) acyclic. H-031's proved content stays in the record as a lemma on 13 formal dg models (E-319, E-322). *Refuted by:* a library path that calls `mutateAtVertex` with `allowCyclic=True`, or a chain step that uses kM -> N.

(b) **H-033, Serre dimensions (numbers matched in LaTeX and PDF).** Write lo, hi for the lowest and highest cohomological degree, and use KOT's notation uSdim, lSdim for the upper and lower Serre dimension.
- EL Def. 5.3 (l. 1206): uSdim T = limsup_m -e_-(G, S^m G')/m and lSdim T = liminf_m -e_+(G, S^m G')/m, for any generators G, G'.
- With G = A we have e_-(A, Y) = lo(Y). So uSdim = lim -lo(nu^k A)/k and lSdim = lim -hi(nu^k A)/k. These limits exist by EL Prop. 5.5 (with 6.13) and KOT Lemma 2.3, the "Fekete" step of round 155.
- **Lemma U is the non-asymptotic, per-object form of EL Lemma 6.3** (l. 1562, generator independence), whose proof is Lemma 6.2(2): the dimension is controlled along triangles, by induction on generation. Lemma U's exact offsets [lo(X)+m(k), hi(X)+M(k)] are not stated there. EL states only the lim sup.
- **New consequence.** EL Lemma 6.3 with G_1 = A and G_2 = Y periodic of slope s gives lSdim <= s <= uSdim. So **every slope lies in [lSdim, uSdim]**, and s_max <= uSdim, s_min >= lSdim, with no Lemma W needed.
- With EL Prop. 5.13 (uSdim <= gl.dim A) and Rem. 5.10 (lSdim >= 0), every slope lies in [0, gl.dim A]. At the 7 recorded algebras the slopes are 1.11-1.25 and gl.dim is 3-6, so this is consistent but not a sharp test.
- **The end law's upper half in rate form** (o(k) offsets, for all X) **is equivalent to uSdim = s_max and lSdim = s_min.** It follows from EL 6.3 applied to X, and conversely from X = A. Round 155's "Not claimed: the slopes of periodic objects lie in [s_min, s_max]" needs only this rate form, not bounded offsets.
- **The bounded-offset form is in neither paper.** KOT does give one sharp tool for the lo side. Lemma 4.1(i) (l. 816) says phi+_sigma(S E) - phi+_sigma(E) <= gldim sigma for every stability condition sigma. Iterating it, and comparing phases with the standard heart (mod A ⊂ P_sigma[a, b] and -lo(Z) <= phi+(Z) - a, my step), gives -lo(nu^k X) <= k gldim(sigma) + C(X, sigma). So **a stability condition with gldim sigma = s_max gives the lo half with bounded offset.** By KOT Thm 4.2 (l. 844), uSdim <= inf gldim sigma, so no sigma does better. KOT l. 238 records equality as open in general. KOT's equality criterion (Prop. 4.3, Cor. 4.4) forces a single slope (Gepner, FCY), so it cannot apply here.
- The hi side (lSdim >= s_min with bounded offset) has no analogue in KOT: Lemma 4.1 bounds phase increments only from above.
- Lemma O is in neither source: no hit for "orthogon" (outside semi-orthogonal decompositions) or "periodic".

It does **not** claim that uSdim = s_max at any algebra; only round 155's window data (bounded offsets to k = 70, 90 at two algebras) point that way.

(c) **Owed files and unread refs.** Seven files proposed: EL, KOT (new), 0906.4987, math/0702060, 0906.3422, 1203.5505, plus one short joint file for LdlP and Lenzing; proposed text is below. Retired: 1101.3233, Bruning Th. 5.1, math/0101145, Forre Th. 2.6.

## Evidence

**Fetched, and why** (standing arXiv permission; LaTeX unpacked under the scratchpad, nothing committed):
- 1901.09461 and 1907.10981: e-prints and PDFs, for the H-033 request (round 155 item 6, agenda 156.3).
- 0906.4987, math/0702060, 0906.3422, 1203.5505, math/0611532, 1909.10362: e-prints, to re-match the numbers the record cites before writing the owed files.
- Two arXiv API title/author queries to find the EL and KOT ids, and one metadata query for versions.
- Theorem counters were recomputed from the LaTeX with commented lines stripped (a first pass counted a commented `predl` in EL Sec. 6). Cross-checks: KOT cites "[EL, Prop. 6.14]" for exactly the statement at my EL 6.14; the PDF headers match EL 5.3, 5.5, 5.10, 5.12, 5.13, 6.2-6.4, 6.8, 6.9, 6.13, 6.14 and KOT 2.3, 2.4, 4.1-4.3, 4.6.

| item | source, version | number | line | matched |
|---|---|---|---|---|
| Serre dims, def. | EL 1901.09461v2 | Def. 5.3 | 1206 | LaTeX + PDF |
| limits exist (smooth compact) | EL | Prop. 5.5; Prop. 6.13 | 1225; 1736 | LaTeX + PDF |
| generator independence | EL | Lemma 6.3 (via 6.2(2)) | 1563 (1530) | LaTeX + PDF |
| uSdim <= gl.dim A | EL | Prop. 5.13 | 1310 | LaTeX + PDF |
| lSdim >= 0 (fin. gl.dim) | EL | Rem. 5.10 | 1284 | LaTeX + PDF |
| Ldim(F) = -Udim(F^-1) | EL | Prop. 6.7 | 1628 | LaTeX |
| Serre dims via m^-_n | KOT 1907.10981v3 (over C) | Lemma 2.3, Def. 2.4 | 362, 389 | LaTeX + PDF |
| phase step <= gldim sigma | KOT | Lemma 4.1 | 816 | LaTeX + PDF |
| uSdim <= inf gldim sigma | KOT | Thm 4.2 | 844 | LaTeX + PDF |
| Lambda(n, n-1) ~ kD_n, n >= 4 | Scherotzke 0906.4987v1 | Thm 5.7 | 1145 | LaTeX (PDF: E-358) |
| Cartan congruence | BHL 0906.3422v4 | Prop. 2.1 (K alg. closed, l. 480) | 515 | LaTeX |
| Cartan congruence (sentence) | Ladkani math/0702060v3 | Sec. 5.2, unnumbered; Lemma 5.2 | 1141-1145, 1194-1198; 1202 | LaTeX |
| HS symmetry | KLM 1203.5505v1 | Prop. 6.9, Thm 6.11, Table 1 | 1670, 1683, 1729 | LaTeX |
| formally CI iff roots on S^1 | LdlP math/0611532v1 | Thm 3 | 354 | LaTeX |
| hypersurface => tau^deg f = [2] | Lenzing 1909.10362v1 | Prop. 3.9 (3.8 Coxeter poly.) | 613 (601) | LaTeX |

**Caveat found.** E-272 reads Ladkani math/0702060 as holding for "arbitrary finite-dimensional algebras", but Sec. 5.2 fixes k algebraically closed (l. 1125), and so does BHL (l. 480). The congruence over Q or F_p then needs the standard base-change remark (E-339 has one), or the field-free textbook argument. No NO in the record changes.

## Reproduction

```
timeout 5m .venv/bin/python -m pytest -q tests/test_cyclic_warning.py      # 7 passed, 0.8 s (H-031 refusal control)
grep -rnE "allowCyclic\s*=\s*True" quivermutation/ --include=*.py            # 2 hits, both docstring/message (procedure.py l. 303, 328)
# sources (sleep 9 s between calls), each in its own directory:
curl -sL https://arxiv.org/e-print/1901.09461 | gunzip -c > el.tex; curl -sL https://arxiv.org/e-print/1907.10981 | gunzip -c > kot.tex
grep -n "label{lemma_GG}\|label{serre-leq-gldim}\|label{definition_sdim}" el.tex; grep -n "label{key}\|label{Sdim-le-inf}" kot.tex
```
(about 2 minutes in all, mostly the arXiv sleeps)

## Prior record

- H-031: E-279 (loop => cycle), E-315/E-320 (no published lemma covers it), E-360 and E-369 (not load-bearing), E-377 (current chain). The retirement was proposed at rounds 152 and 156; this round names the code lines it rests on.
- Serre dimension: no hit in `research/` except E-393's request. Lemma U and the rate equivalence are known mechanisms (EL 6.2/6.3), so they are not new mathematics. The slope bracket [lSdim, uSdim] and the KOT 4.1 route are new to the record.
- Owed files: rounds 131, 137 (KLM draft, numbers now re-matched), 139, 140. Retirements follow conference 156 item 4.

## Code changed

None.

## Next

- Chair: H-031 -> RETIRED (moot for the library, this entry). Promote the seven files below and record the four retirements. Edit E-272's wording ("k algebraically closed in the source; base change as E-339"). Anick 1982 was carried at E-352 as "needed by H-023 only"; with H-031 retired and the Fosse chain in place, it is a candidate for retirement too (chair's call; E-360).
- Theorist: H-033's upper half now has two concrete targets. (i) The rate form, uSdim = s_max and lSdim = s_min: two limits of the *simples'* envelope. (ii) For bounded offsets on the lo side, a stability condition sigma on D^b(A) with gldim sigma = s_max (KOT Lemma 4.1 then gives it). A t-structure tilted from mod A at the slope-s_max family is the natural candidate.
- Experimentalist / toolsmith: estimate lim -m(k)/k and lim -M(k)/k at more two-family algebras. Planted control: a run that drops one family's simples must move the estimate.

## Proposed literature files (for the chair)

**1901.09461 Elagin-Lunts, Three notions of dimension for triangulated categories (v2, LaTeX + PDF, R158).** Any field k. Def. 5.3 gives uSdim and lSdim from e_-, e_+ of Hom^*(G, S^m G'), and Lemma 6.3 (via 6.2) shows they are independent of the generators. Prop. 5.5 / 6.13: for smooth compact A the lim sup is a limit, equal to lim h_t(S)/t. Prop. 5.13: uSdim <= gl.dim A. Rem. 5.10: lSdim >= 0. Prop. 6.7: Ldim F = -Udim F^-1. Lemma 6.9: linear growth. Conj. 5.9 (rational, uSdim >= 0) and Conj. 5.12 are open. Use: H-033. Lemma U is the per-object form of 6.3, and slopes of nu-periodic objects lie in [lSdim, uSdim]. Caveat: nothing about bounded offsets, nothing about periodic objects.

**1907.10981 Kikuta-Ouchi-Takahashi, Serre dimension and stability conditions (v3, LaTeX + PDF, R158).** Over C, T = perf of a smooth proper dg algebra. Lemma 2.3 and Def. 2.4: uSdim and lSdim via m^-_n, m^+_n. Lemma 4.1: phi+-(S E) - phi+-(E) <= gldim sigma, with a field-free proof. Thm 4.2: uSdim <= inf_sigma gldim sigma; equality is open in general (l. 238). Prop. 4.3, Cor. 4.4, Thm 4.6: equality and the Gepner type, for a single slope only. Use: H-033 lo half. A sigma with gldim sigma = s_max would give bounded offsets. Caveat: no lower-dimension analogue of Lemma 4.1.

**0906.4987 Scherotzke, AR components in D^b (v1, R139/R158).** Any field. Thm 5.7: for n >= 4, kA_n/(path of length n-1) has AR quiver Z[D_n] and is derived equivalent to kD_n. Thm 5.6: gl.dim n-1 gives Z[A_n], tau^{n+1} = [-2], derived equivalent to kA_n. Use: F-056's D^b(B_n) ~ D^b(kD_n), with Fosse Cor. 4.6 (E-358). Caveat: the proof cites [S] 4.9 and 4.15, which are in 0902.0518 v2/v3 numbering.

**math/0702060 Ladkani, triangular matrix rings and tilting extensions (v3, R101/R158).** Sec. 5.2 (k algebraically closed): a derived equivalence gives a K0 isometry, and P^t C P = C' over Z for a triangular algebra and its mate (unnumbered, l. 1194-1198); Lemma 5.1 gives the block Cartan matrix, Lemma 5.2 a direct matrix congruence. Use: E-272's second source for F-055's necessity step. Caveat: algebraically closed field.

**0906.3422 Bastian-Holm-Ladkani, cluster-tilted algebras of type E (v4, R117/R158).** K algebraically closed (l. 480). Prop. 2.1: derived equivalent implies P C_A P^T = C_B, P in GL_n(Z) (Rickard plus the K0 isometry). Prop. 2.2: the chain of weaker invariants via the asymmetry S_A. Use: F-055, E-320. The rest (the E_6-E_8 classification) is unused.

**1203.5505 Kussin-Lenzing-Meltzer, triangle singularities (v1, R137 draft, numbers re-matched R158).** k algebraically closed. Prop. 6.9 gives a tilting object in the stable category of vector bundles on X(2,a,b), with End = A_n(a) and n = (a-1)(b-1). Thm 6.11 (Happel-Seidel symmetry): A_n(a), A_n(b) and that stable category are derived equivalent. Prop. 7.3 and 7.5 give fractional CY dimensions. Table 1 lists the types of A_n(r) for n <= 12. Use: F-046, and the background of F-058. Caveat: radical powers only.

**math/0611532 Lenzing-de la Pena and 1909.10362 Lenzing (v1, R131/R142/R158).** LdlP Thm 3: for a wild canonical algebra the ring R(p, lambda) is formally 3- or 4-generated iff formally a CI iff the roots of the extended canonical algebra's Coxeter polynomial lie on S^1. For t = 3 it is a graded CI. Table 2 lists weights with rho = 1; misprints are recorded at R131/R142. Lenzing Prop. 3.9: a Fuchsian hypersurface gives tau^{deg f} = [2], so FCY with periodic Phi. Prop. 3.8 gives the Coxeter polynomial of R. Use: E-339, E-363, E-364, E-369 (<2,3,11] is not a CI, against LMR Thm 6.3(3)).

**Retired:** 1101.3233 and "Bruning Th. 5.1" (a secondary number only; the generation step is HK 1310.1907v2 Cor. A.7, file exists, E-308). math/0101145 Etnyre-Ng-Sabloff (only H-031, E-320). Forre Th. 2.6 (not on arXiv; only the Anick/loop route of E-273/E-278, off the chain).
