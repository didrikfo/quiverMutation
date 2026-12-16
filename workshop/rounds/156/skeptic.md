# Skeptic, conference 156 (phase 4, research): position, no new work

## Most promising question (next phase)
Does J = 0 (Step 3) hold at depth 4, with the same per-step rigour E-385 gave depth <= 3 (0 of 316 879 failures)?
Why: E-392 certifies Step 4 on 236 292 depth-4 steps, but its own Consequence says a per-step derived equivalence
follows only to depth 3, because J is not computed at depth 4. Step 4 is now the better-covered half; J is the hole
that decides whether the certificate buys anything past depth 3. It is also the cheapest: same balls, same gate.

## Promising question outside the main thread
H-033, second independent nu code (owed by me since 148). E-391 showed S_w = D "by an identity", and E-393 made
Euler orthogonality a theorem, so the remaining content is the end law's upper half (Lemma U). Everything that
tests it runs through one author's nu code; N_14(7), N_17(6), 00334403330 are the cases where D and S_pc part ways.
A Groebner-free, shared-nothing nu (Serre functor on projective resolutions, own code) is the missing second source.

## Weakest claim the workshop relies on
"Step 4 is covered at depth 4." The YES certificate (E-389, imported unchanged in E-392) shares one author and one
argument across 236 292 steps; E-392 itself says the 240 756 plants are NO by construction, so they test only that
REL is live. The soundness of YES rests on one argument (surjective map between equal-dimension spaces), never
re-derived by a second person. Also: all depth 4 evidence is F side, acyclic, n = 10, 11, random 600 of ~21 600 LNAs.
Rate of B'-type children (about 0.4 %, E-392 by-product) is a capped, 20-try floor, not a rate.

## Closest to a finding
E-390 + E-392 together: at depth 4 Cartan + profile cannot decide the child (12 'other' children, 4 up to chain
length, 6 binomial cores), yet an iso-free certificate says YES on all. It is a finding if one check passes: own
independent iso (arrow images on rad/rad^2, linear solve after fixing the torus) agrees on the 22 depth-4 steps
of E-390. If it says ISO 22/22, "library child = End(T) at depth 4 on this sample" is two-sourced. I owe this check.
(E-393 Lemma O is a proof, so it needs a rebuild, not a check; E-394 is a printed theorem plus a collision count.)

## What I need
- toolsmith: callable J (or its dimension test) for depth-4 children; reuse E-385's harness.
- theorist: the surjectivity argument of E-389 written as a lemma I can attack (current form is code + prose).
- experimentalist: E-392's seeded shards with the plant rng fixed (the hash() seeding note) so I can re-run exactly.

## Phase 5 backlog, my reading
- Settled: Step 1-3 hand proofs (E-377, rebuilt 16/16 E-380/E-383); finite-dimensionality + `reduce` iso (E-386, proved);
  S-1 even-n failure (E-394 is a tree identity; close it, scope odd n only, but note h = 0 / n = 12 undecided 384 rows).
- Retire: H-031 as moot if the scholar's match is empty (theorist's call; I do not object); the six listed PDFs
  (LdlP, Lenzing, math/0101145, 0906.3422, Forre, Bruning) unless cited.
- Still open: H-023 (J at depth 4, cyclic at depth 4, depth >= 5, D^b form F1/F2 UNVERIFIED); end law upper half;
  T10 n = 12 33-class at depth 7; E-345's 5 undecided; E-332 sameIdeal; H-010 stays parked (no clean YES control).
- Replicate (non-author): F-059 rows at n = 11 by my own code, plus E-394's key-collision count (389 rows, 384
  undecided) because "undecided" counts are where a closing proposal hides; E-393 Lemma O proof line by line;
  E-306 78/78: rebuild before deciding, do not decide on the author's count.
