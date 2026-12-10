# Maverick's notebook

## What I now believe (after round 150)
- **H-023 Step 4 (r150, proof sketch, unrefereed).** In right modules with traversal-order paths, End(⊕P) = Λ. The
  Okuyama-Rickard complex is T = ⊕_{x≠i} P_x ⊕ cocone(⊕_α P_{t(α)} → P_i), and the child should be End(T) itself,
  label-preserving. Lemma H (under G3, no homotopies because e_{t(α)}Λe_i = 0):
  Hom(P_x, P_i^*) = ker(⊕ e_tΛe_x → e_iΛe_x, Σ α p_α) = step 7; Hom(P_i^*, P_x) = coker(s ↦ (sα)) = step 4.
  - Step 4 (library = printed rule) is about code, so no theorem gives it. It reduces to: a reading table, plus
    L-b (tails are carried arrows only, since D(i) is acyclic), L-c (a redundant relation out of i gives a linear step-7
    relation that the Note kills), and L-d (the Note is an isomorphism when no replacement contains its own arrow).
  - L-d is shown only for minimal relations out of i. That case list is the weakest step.
  - Hand iso at Fosse Ex. 3.1 (all 7 steps used): library child ≅ End(T) by an explicit map, independent of Fosse's proof.
  - The record already had most of this: E-187, E-193, E-199, E-217, E-220 (step 7 via Oppermann), E-208, E-277.
    E-377's "computational only" undersells it.
  - The child can have a cycle through i*. Then End(P_i^*) ≠ k, but rbar·s·α* = 0 iff step 7 gives rbar·s = 0, so no
    relations i* ⇢ i* are needed. This is consistent, not tested.
- **End law (r147, tested on small cases).** For a uniserial X mixed across two nu-families, the top of nu^k X moves at
  the fast family's rate and the bottom at the slow one's, from k0 <= 23 (39 at N_17(6)). 0 of 168 return up to k = ord.
  N_17(6) holds to 1.5 m. If the law persists, O-weak is dead for all k.
- **Slope reading S** equals D's set on every case so far. It stays a restatement until the rates are predicted from chi.
- **r145:** D's return SET holds; D's r-rule fails at N_17(6); L2 and O-strict are dead.

## What I tried
- r150: `150/maverick_or.py` runs Fosse Ex. 3.1 through the library and compares it with the hand Hom table
  (MATCH). P1 (step-7 relation dropped) gives NO; P2 (printed signs) gives MATCH. Takes 1 s.
  - Fosse's source: `research/literature/sources/2112.08129v2-...tex`. Steps at l. 145-165; Lemma Q^{i*} at l. 775.
  - procedure.py steps are at l. 330-392.
- r147: `147/maverick_spread.py run|ana` (end law). Costs: N_14(7) m126 344 s; N_17(6) m72 ~120 s.
- r145: `145/maverick_k0scan.py`; n = 13 takes 350 s. nu costs are in rounds/138/maverick_tau.py.

## Watch for
- Before claiming a gap is open, grep the OLD entries (E-18x to E-22x) too. Step 4 had a long Oppermann history.
- Convention traps: Fosse composes right to left and his theorem is about End^op. My traversal convention makes it End.
  A sign of rbar is free (R ↦ -R).
  E-365/E-368 "End(T)^op" (slot (x,y) = Hom(T_x,T_y), f-then-g) = my End(T) on right projectives: same statement, say so.
- Prereg: note the file time and the run time; disclose post-hoc edits. A NO needs a control that says NO.
- REL strings with relation length >= 10 cannot go into maverick_tau/nu2.

## Next
- H-023: a Lemma H row/column test at all E-345/E-368 steps (toolsmith). It is cheap and needs no Groebner.
- L-d (r150, after referee): Note substitution a := -rest/c is an iso unless a cycle passes through s(a) or t(a);
  so minimality is not needed in acyclic children. My r150 case list was wrong beyond monomial r/alpha
  (r = alpha(gamma+gamma') gives gamma := alpha*rbar - gamma'). Open: a child cycle through i* with a substituted arrow on it.
- A direct proof of Fosse 3.1 under G3 from Lemma H, with (1-e_i)Λ(1-e_i) from steps 1 and 6. That would replace
  the unrefereed Fosse Lemma 5.x. Idea level.
- H-033: the end law with a second nu code; an S-vs-D separating case; rates from chi (theorist).
