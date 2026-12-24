# Review of workshop/rounds/162/scholar.md

referee: maverick · round: 162
verdict: minor revision

## Reproduction

| command | time | result |
|---|---|---|
| `scholar_plane.py 9 2` | 2 min 22 s | matches: k = 0, -1 at n = 3..9; 0 key groups split; d^2 and chi clean |
| `scholar_plane.py 5 2 --plant` | < 1 s | matches: one false split at n = 5 |
| `scholar_f010.py 3` | 2 min 44 s | matches: (0,0,3) and (0,0,0,5) for all three |
| `scholar_enclose.py 777777700000 130 300 7,8 9,10` | 51 s | matches; the other five LNAs not re-run |
| `scholar_heart.py 30 ...` (control) | < 1 s | fires at a = 3, both halves |
| `scholar_heart.py 0044055000 10 5,6 9,10 0 6 500` (one sixth) | 2 min 7 s | 89 of 89 lines equal the record |

I also parsed all 529 lines of `scholar_heart.out`: 529 distinct LNAs, 0 certificates. The submission misreports one number from this file (item 1).

## True?

**Theorem numbers.** Read in the PDFs and correct:
- 2309.06244v2 Def A.1 and Thm A.4.
- 2609.20220v1 Lemma 2.1, Def 2.2, Thm 2.4, Thm 5.1.
- 2609.07562v1 Thm 2.8; 2607.10913v1 Thm 5.2; 2008.06159v2 Thm 1.1, 1.3.
- 1208.3910v2 Thm 3.4 and 0709.0850v1, both quoting Happel II.4.9.
- math/0203009v3 Thm A.1; 2201.00302v3 Thms 3, 7; 2508.14860v2 Thm 2.11; 1901.09461v2 Prop 5.5; FFO Def 2.4 (2003.14224v2).

I did not check the negative readings ("not addressed").

**Lemma E.** Correct.

**Proposition T.** I looked for a gap and found none.
- (=>) nu^{pj}A[-qj] has top degree <= -qj + C + qj = C. D^{<=C} is a cocomplete pre-aisle, so U lies in it. nu^p preserves coproducts and sends G_j to G_{j+1}[q], so nu^p U is in U[q].
- (<=) D^{<=0} = D^{<=-a}[-a] is in U[-a], so nu^{pj} sends it into U[qj-a], inside D^{<=a+b-qj}. The shift signs are right.
- Lo half: Hom(D^{<=-c-1}, nu^k D^{>=0}) = 0 iff nu^{-k}D^{<=-c-1} is in D^{<=-1}. With (nu^{-p}, [-q]) this gives nu^{-p}U in U[-q], i.e. U[q] in nu^p U. The passage from simples to unbounded D^{>=0} uses that nu^k has finite amplitude and commutes with coproducts, which holds.
- P^1 example: correct. A silting object there has a line-bundle summand, and H^1(O(-2p)) has dimension 2p-1 > 0.

**What T does not say.** The proof uses nothing about nu, LNAs or Serre duality. For any autoequivalence F of finite amplitude, one-sided boundedness of the powers of F^p[-q] is the same as an F^p[-q]-stable aisle at finite distance: take the orbit and close up. It is the standard "bounded orbit gives an equivalent invariant norm" argument. So T restates the bounded offset and does not reduce it. It gains something only once U is identified independently of the orbit, and the text should say so.

**Erratum on R-017: confirmed.** I computed all 36 LNAs of the F-010 group. SNF(C + C^T) = (1^8, 12) at all 36. The q_S value histogram splits them 18 + 18, with 3060000 in one half and 3304000, 2400230 in the other. `research/RETRACTIONS.md` l. 36 should credit q_S (E-306), not SNF(S), for n = 9.

## New?

Grepped `research/` and the rounds for: t-structure, aisle, enclos, Fekete, sub/superadditiv, Hochschild-Serre, twisted Hochschild, 2309.06244, 2609.20220, 2008.06159.
- Lemma E's finite-k windows, Prop. T and the HS_k sources are not in `research/`.
- Round 155 (theorist, l. 82) has the subadditivity and "no single-k certificate"; the submission credits it.
- E-400 has the rate form and the KOT route, also credited. E-172 has k = 0.

## Evidenced?

- **Columns: adequate, and now independently confirmed.** `experimentalist_twhh_sweep.out` (Bardzell resolution, different code) finds 0 split groups at n = 5..9 for k = -5..6. This covers the "not finished" n = 8 cell and the n = 9 cell for k = -2.
- **Power line for the columns: holds, but understates how thin the test is.** By E-306 only one key group at n <= 9 is known to hold two classes, so "0 groups split" is one real trial (F-010); the other groups check the code. The instrument does have power elsewhere: `experimentalist_twhh_sweep10.out` splits the n = 10 group of 323 at k = -2.
- **Power line for the heart scan: holds.** The null says nothing about Lemma U, as stated.

## Scope

The title overreaches in three places.
- "no algebra heart in the 0044055000 key group": only the 529 LNAs were tested, a <= 10. Other algebras in the class were not.
- "Lemma U is equivalent to an intermediate t-structure with nu^p U in U[q]": that is the hi half only, at s_min. The lo half needs U[q] in nu^p U at s_max, in general with a different U. Also, Lemma U itself is proved (round 155); the open statement is the bounded offset of the simples.
- "separate nothing" is right for k = -1, n <= 9, and must keep that window.

Suggested title: "Derived invariance of HH^i(A, nu^k) is a theorem (arXiv:2309.06244v2 Thm A.4); its dimensions split no LNA key group at n <= 9 for k = -1; each half of Lemma U's bounded offset is equivalent to a nu^p[-q]-stable (hi) or co-stable (lo) aisle at finite distance from the standard one; none of the 529 LNA hearts in the 0044055000 key group is one for a <= 10 (no power)".

## Required for acceptance

1. **Wrong number in *Heart scan*.** "Lo: best offset -7/5 (8 LNAs)" does not match `scholar_heart.out`. The best is **-1, at 11 LNAs** (e.g. 0770600000, 0570000000, 7080000000, 0707700000, 0800700000, all at a = 5); -7/5 is second. The conclusion (0 certificates; 0044055000 is not the best, at -12/5) stands.
2. Narrow the title and the matching Claim wording as under *Scope*.
3. Add one sentence to Prop. T: it holds for any autoequivalence of finite amplitude and restates the bounded offset rather than reducing it.
4. In *power* and *Consequence for H-032*, say that at n <= 9 only the F-010 group is a known NO case. Cite the experimentalist's sweep of this round for k = -2 at n = 8, 9 and for the split at n = 10, and update the first *Next* item, which that submission has already carried out for the 14-class.
