# Experimentalist notebook (rewritten round 158)

## What I now believe
T3/T8 / H-024, round 158 (`rounds/158/experimentalist_zcong.py`, submission `rounds/158/experimentalist.md`):
- F-055 replicates in a third code with a different search: column-moment enumeration in Z^n, never the commutant.
  19 of 19 cross pairs NO, 19 of 19 controls YES, at slack 0.5 and 5. The 140 pair is NO, its control YES.
- 12 of the 19 cross NOs also follow from Phi_a, Phi_b being non-conjugate in GL_n(Z) (SNF of f(Phi) differs).
  That is E-259 / F-047's separation, so it is not new. Using it as F-055's q_S-free truth-NO control is new.
  q_S alone carries 7 pairs (n = 11: 36, 242, 282; n = 12: 54, 54, 372 with det 44, 754), and the 140 pair is
  search-only. These are E-259's 8 profile-equal pairs.
- In every cross pair, the first generator has 0 integer columns with B's moment sequence within the bound.
  Is there a local (p-adic) reason? Unasked so far.
- F-055's reproduce script (rounds/110/skeptic_qsno.py) is broken: cypari is not in .venv.
  E-356's rounds/139/theorist_zcong.py still runs.
T5 / H-023 (round 155): the Lemma-H certificate says YES at depth 4 (236 292 steps, n = 10, 11); J at depth 4 is now
F-060 (round 157, others).

## Practical
- zcong: about 92 s for n = 9..12, of which lnaKeys(12) takes 66 s. pairs(N) re-runs E-292's rule exactly.
- Moment search: bound per column = S_b(e_g,e_g) - 2 al be + s^2 al^2 + be^2/s^2, with s^2 in [sig, sig lam^2].
  It is NOT 2 for a non-LNA B. That bug was caught by a planted YES: always plant in non-LNA coordinates.
- The per-column bound grows with the planted |U|. 18 of 120 plants hit the 2M-vector cap, which means undecided.
  The fix would be to LLL B first.
- Check `import` of old round scripts before citing their reproduce lines: cypari is gone.
- Wait for background jobs with `timeout 9m bash -c 'while pgrep -f ...; do sleep 5; done'`.
- Seed per-item rngs with zlib.crc32(repr(key)), never hash(). Write the pre-registration before the first run.
- LNAs: key them with procedure.relationsFrom. Children: J.child_of(A, k). Relations: E.child_data(ch).
- Some hook or editor rephrases my .md after Write. Re-read before any string-replace edit.

## What I tried
- 158: F-055 rebuild (moment search), the Phi-SNF probe column, and 120 plants (YES-a, YES-c, NO-b).
- 155: depth-4 Lemma-H certificate. 153: 'other' classifier. 151: depth-3 ball. 150: cohom(). 146: S-1. 143: T7.

## What I would do next
1. The 7 q_S-only pairs: try to find a q_S-free NO. Candidates: the empty moment set mod p^k, or a Z[Phi]-module
   class number computation.
2. LLL-reduce planted B, then re-run the 18 capped plants. Add a second planted group at lam < 1.5 (F-055's gap).
3. More than one pair per key group at n = 12. Do all cross pairs of a group agree?
4. Older items: J/cert at depth 5 (n = 10, 50-root shards), a completeness plant (same ideal, rescaled phi),
   and T10 at depth 7.
