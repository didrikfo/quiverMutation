# H-023 citation chain, rewritten (round 145, scholar) -- supersedes the round-141 derivation

**Status.** This file replaces the derivation of "Fosse's hypothesis = J = 0" in the round-141 scholar
submission. The round-141 first version set N = P_i^*[1] = (P_i -> D_0) and computed Hom(N, Lambda[-1]): a
shift error (it is Hom(P_i^*[1], Lambda) only if N = P_i^*), and its degree argument also killed the E-128 L2
term it then quoted (rounds/141/scholar.review.md l. 18-22). That text is **superseded**. The revised
round-141 file already carries the referee's argument; this file restates it with the orientation checked
line by line against Fosse 2112.08129v2 (repo copy `research/literature/sources/2112.08129v2-...tex`) and two
corrections to the round-141 wording (marked C1, C2). Conference 144 decided this argument replaces the old one.

## Conventions (Fosse v2, l. 91-93, 99)
Lambda = kQ/I, I admissible. P_i = paths starting at i = Lambda e_i (left modules). Paths compose right to
left (r = (r/alpha)·alpha, alpha first); morphisms compose left to right. A path beta: i -> j gives the map
P_j -> P_i, p |-> p·beta. Hence Hom(P_i, P_j) = span of the paths j -> i mod I = e_i Lambda e_j (C1: the
round-141 text wrote e_j Lambda e_i; that is the left-to-right idempotent order, not Fosse's), and the map
"[alpha], then x" P_t(alpha) -> P_i -> P_j is the path alpha·x.

## Lemma (four lines; the referee's argument, R141 review l. 24-31)
Let i have at least one out-arrow and no arrow i -> i. Then
  Hom_{D^b(Lambda)}(P_i^*[1], Lambda) = (+)_j { x in e_i Lambda e_j : alpha·x = 0 for every arrow alpha out of i }.
1. P_i^* is the cocone of [alpha]: (+)_{alpha: i->?} P_t(alpha) -> P_i (Obs. 4.2, l. 374-377), so
   P_i^*[1] = [ (+)_alpha P_t(alpha) --[alpha]--> P_i ] in degrees -1, 0. Lambda sits in degree 0; both are
   bounded complexes of projectives, so Hom in D^b = Hom in K^b, and there are no homotopies (the target
   has nothing in degree -1, the source nothing in degree 1).
2. A chain map P_i^*[1] -> P_j is therefore one f: P_i -> P_j with [alpha] then f = 0 for every alpha.
3. f is right multiplication by some x in e_i Lambda e_j (conventions above), and "[alpha] then f" is alpha·x.
4. Sum over j (Lambda = (+)_j P_j). Fosse prints the "if" half of this as Thm 4.4 (unlabelled, l. 422-442:
   a nonzero path beta: j -> i with alpha·beta = 0 for all alpha gives a nonzero map P_i^*[1] -> Lambda) and
   the quiver-level sentence at l. 132 ("for each nonzero path ending in vertex i ...").

**The j = i summand (C2).** For x = c e_i + y, y in e_i (rad Lambda) e_i: alpha·x = c·alpha + alpha·y with
alpha·y in rad^2, and alpha is not in rad^2 (I admissible), so c = 0. The summand is
{ y in e_i rad Lambda e_i : alpha·y = 0 for all alpha }. Call it S_i. So Hom(P_i^*[1], Lambda) = J (+) S_i, and
Fosse's hypothesis is "J = 0 and S_i = 0" (exact). S_i = 0 whenever e_i Lambda e_i = k e_i, i.e. i lies on no
nonzero cycle of Lambda, in particular on every acyclic parent; this is **sufficient, not necessary**:
a: 0 -> 1, b: 1 -> 0, I = (bab) (traversal order), i = 0 has e_0 Lambda e_0 = <e_0, ab> (dim 2) but
alpha·ab = aba != 0, so S_0 = 0 (and J = Hom = 0). On a cyclic parent S_i can be nonzero while J = 0, and then
the record's J (summands j != v only; E-128, E-199, E-338) admits a step Fosse's hypothesis refuses:
same quiver, I = (aba, bab), i = 0: J = 0, S_0 = <ab>, Hom = 1. Machine check (referee's
`experimentalist_lemma.py 0`, 0.6 s; wider: `scholar_c2.py 40 2` and `40 3`): L1 holds on 89 + 176 random
vertices; 7 + 25 have e_i Lambda e_i != k e_i but S_i = 0; 11 of the 176 have J = 0, S_i != 0. The library
is not exposed: `mutation.isTiltingAtVertex` returns False whenever a cycle lies upstream of the vertex
(E-359), which includes every cycle through it. The round-141 text said "acyclicity is needed only at j = i";
that, like e_i Lambda e_i = k e_i, is a sufficient condition; the exact one is S_i = 0.

**Corollary.** For i with an out-arrow and S_i = 0 (e.g. e_i Lambda e_i = k e_i): Fosse's hypothesis
Hom(P_i^*[1], Lambda) = 0 <=> J_j = 0 for all j != i, J_j = { x in (paths j -> i) : x killed by every arrow
out of i } (E-128 l. 1817 of EXPERIMENTS: J_i = {x in e_i A e_v : x·rad A = 0}, same set, written left to
right). Needs neither E-128 L2 nor acyclicity of Q. Prior record: E-208 (round 071, "derived, not printed",
monomial parents); this lemma is the general (any I) form of it. Gate + monomial => J = 0 is E-338's line.

## The chain for H-023 (a gate-admitted J = 0 library step at i is a derived equivalence)
| link | statement | source (matched) | status |
|---|---|---|---|
| L1 | J = 0 <=> Hom(P_i^*[1], Lambda) = 0 (out-arrow at i, S_i = 0; e.g. e_i Lambda e_i = k e_i) | Lemma above; E-208 | proved here (4 lines); machine-checked, 265 vertices |
| L2 | Hom(P_i^*[1], Lambda) = 0 => T = Lambda/P_i (+) P_i^* tilting | Fosse Thm 4.3, l. 391 (proof l. 395-412 checks both conditions); also AI 1009.3370v3 Thm 2.32 via E-128 | cited, proof read, not refereed by us |
| L3 | child of Fosse's printed rule m_i(Q) ~= End(T)^op | Fosse Thm 3.1, l. 136-140 (hypotheses: no arrow i -> i; L2's) | cited; Lemma 5.7 proof unrefereed (phase 3) |
| L4 | T tilting => End(T)^op ~der Lambda (left modules) | Rickard, via Keller math/0601185v5 Thm 3.12 (E-279) | **UNVERIFIED**; the side: at T = Lambda, End(Lambda)^op ~= Lambda with standard composition, which is the side Fosse's ^op and E-258/E-365 use |
| L5 | library child = Fosse's printed rule | E-193 (step 7 proof), E-199, E-345 (587/587, n <= 6), E-348 (341 plants), E-365 (14 steps, n = 11, `ap.idealBasis`) | computational; `Own`-engine re-run is the phase-2 item |

Not load-bearing (unchanged from E-360): Anick (H3)(ii), H-031 (no library step has a loop at i, E-279),
Oppermann Thm 1.1 (an independent route to L3 through H_0(kM), E-189, if Fosse Lemma 5.7 fails).
Field: Fosse works over any field (l. 91); Oppermann's Constr. 2.2 assumes k algebraically closed.

## Edits for the chair
- `workshop/rounds/141/scholar.md`, heading of the "Derivation of ..." paragraph: append
  "(superseded by rounds/145/scholar_h023chain.md; the first version's shift error is quoted in the review)".
- `research/EXPERIMENTS.md` E-360 Scope: "direct argument in the submission" -> "direct argument in
  rounds/145/scholar_h023chain.md (Fosse's hypothesis = J (+) S_i = 0, S_i the j = i summand; S_i = 0 when
  e_i Lambda e_i = k e_i, sufficient not necessary; J = 0 with S_i != 0 occurs on cyclic parents, e.g. the
  2-cycle with I = (aba, bab); the library refuses cycles through the vertex, E-359)".
- `research/HYPOTHESES.md` H-023 status line: add "chain L1-L5 in rounds/145/scholar_h023chain.md: L1 proved
  (4 lines; needs S_i = 0, implied by e_i Lambda e_i = k e_i, which holds on every acyclic parent), L2/L3 Fosse Thm 4.3/3.1, L4 Rickard UNVERIFIED, L5 computational".
