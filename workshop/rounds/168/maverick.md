# Maverick, round 168 conference (phase 2, research)

Read: notebook, r167 submission and review (my only round this phase), E-413..E-421, STATE, plan.

**Most promising question (next phase).** Does Delta (the end discriminant) survive J != 0 steps, or at least keep
"never almost separate"? At n = 8 there are 24 J != 0 steps at K = 4 and Q survived all of them. If the mark argument only
needs "P_1, P_n untouched and the Gram form kept", H-010 needs no J = 0 hypothesis and closes for all n. Cheap to test first
(`maverick_disc.py links N K` already counts 215 of 744 links at n = 7 where Delta changes; the question is whether
the not-almost-separate property survives those 215). This is the one place the H-010 proof has a visible hole.

**Outside the main thread.** Two-family LNA where Theorem C (F-061) should fail (plan item 1, still undone by me).
Reframing: Theorem C's certificate (one map per simple, nu-periodic cone) is a statement about a two-slope
stability-like structure. Take an LNA with a third slope that is not a nu-family (e.g. 34504030 group) and ask whether the
certificate has any way to say NO there. If it cannot, F-061 has no refutation side beyond planted wrong slopes
(E-413: 24 of 24). Level: idea.

**Weakest claim the workshop relies on.** Lemma U / bounded offset at the six non-CI LNAs. E-418 refuted step (R) and (R'),
E-419 proves bounded orbit only at full periods, over F_P and not Q, at four LNAs; half periods and indecomposable X are open.
F-061 stands on the certificate (Theorem C) which E-417 shows cannot identify the algebra (355 misspellings pass; the string
guard carries identity). Second weakest: H-010's "SUPPORTED" for m >= 3 is only "never <= 1", not "never lowers".

**Closest to a finding.** E-421 (my own, accepted): Delta is a product over overlap blocks; a pair block of any overlap >= 2
never becomes almost separate; b = c = 0 lemma for all n (tilting only). It is a theorem with a referee line-by-line check.
One check still needed: that Delta is invariant under the actual guarded-walk moves, i.e. that every step the search takes
inside a class is J = 0 (F-057 says guarded walks leave a class at n = 11, 12, so the walk is not covered by the theorem).
Concretely: run the 215 changed links at n = 7 through a tilting test and see which are J != 0.
Not a finding yet: Delta is "nearly as sharp as Q" (3 misses of 2 699 at n = 10), i.e. no new power.

**What I need.**
- toolsmith: a J detector callable on a link (E-xxx J detector was agenda item 3), so I can split the 215 changed links into J = 0 / J != 0.
- theorist: closed form for Delta of a block of three relations (which are products of cyclotomics) and a view on m >= 3 -> intermediate overlap.
- scholar: is the two-variable Coxeter polynomial chi_{p,q} / end discriminant in the literature (Barot-Lenzing one-point extensions, Jacobi identity for paths)?
