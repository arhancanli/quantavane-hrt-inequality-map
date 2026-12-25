# Which static entropy inequalities fail for holographic entropies near a null plane?

**Arhan Canli** (Quantavane). Preprint, version 1.4, 26 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

In a static holographic spacetime the entropy of a boundary region is the area of a minimal surface (Ryu and Takayanagi). These entropies obey strong subadditivity, monogamy of mutual information and infinitely many further linear inequalities. For time-dependent configurations the entropy is the area of an extremal surface (Hubeny, Rangamani and Takayanagi, HRT). A [first paper](https://github.com/arhancanli/quantavane-hrt-entropy-cone-violation) showed that one of the further inequalities fails for HRT entropies in the vacuum of AdS4. This paper asks which ones fail by the same mechanism, and in which dimensions.

## The regions
E is one side of an almost flat edge, O the other side. The other parties are thin lenses along the edge, displaced by a small distance delta along one of the two null directions; eta measures how far they are from light-like. A *lens family* fixes the shapes and lets delta and eta vary.

- A family **violates** an inequality if it fails for all small delta and 0 < eta < c delta^2.
- A family **obeys it at small displacement** if there is a bound delta_1, which depends on the shapes, such that it holds for delta < delta_1 and all 0 < eta <= 1.

## Results (pure AdS_D, every D >= 4, leading order in Newton's constant)

| Inequality (numbers of arXiv:1903.09148, Table 1) | Lens families |
|---|---|
| 5, the toric (3,3) inequality | **violated** by some family |
| 8, the one of the first paper with six more terms | **violated** by some family |
| all toric inequalities with both indices at least 3 | **violated** by some family |
| 4, 6, 7 | every family obeys them at small displacement |
| all cyclic and all projective-plane inequalities | every family obeys them at small displacement |

- **Criterion (Theorem 2).** A simple algebraic condition on an inequality is sufficient for a violation in every D >= 4.
- **Why the second group is obeyed.** Every null reduction of these inequalities is a sum of conditional mutual informations. The paper proves strong subadditivity directly for the lens regions, and it proves that the entropies of separate thin lenses are exactly additive at leading order.
- **One more family (Theorem 5).** With l1, l2, l3 and l0 as coefficients, l1 I(A:D|BE) + l2 I(A:D|CE) + l3 I(A:D|BCE) + l0 I(B:C|E) >= I(A:D|E) is obeyed by every lens family at small displacement if 1/l1 + 1/l2 + 1/l3 <= 1, and violated by some family if the sum is larger than 1. It does not follow from strong subadditivity and monogamy; for l0, l1, l2 >= 1 it holds in static states.
- So it is not true that every static inequality beyond strong subadditivity and monogamy is violated near a null plane.
- **Six parties, a count on a partial list.** The public list in [SergioHC95/Holographic-Entropy-Cone](https://github.com/SergioHC95/Holographic-Entropy-Cone) (commit 695490ac), which is partial by its own description, has 88,160 superbalanced inequalities. For 32,533 of them the criterion gives a violation. For the others nothing is claimed.

## Slices of small slope (new in version 1.3, Section 14)
**What is due to others.** A. Mishra and A. Senthilkumar ([github.com/anshM123/MAJOR](https://github.com/anshM123/MAJOR), notes of 28 November 2026, Theorems A and L) proved, under regularity hypotheses, that near a time-symmetric configuration all static inequalities persist for HRT entropies under small perturbations, in every dimension. Version 1.2 cited their notes, but not this theorem. Section 14 adds, for the vacuum of AdS4 and for inequalities that are strict at one time, a bound in which only the slope of the displacement enters, also for regions that meet at points. In all other respects it is narrower than their theorem.

- **Theorem 21.** Take a static inequality and an arrangement of regions at one time. Suppose that (a) each region that occurs, or its complement, is star-shaped about every point of some open set, (b) the coefficients cancel at every edge and, germ by germ, at every point where edges meet, (c) the inequality is strict there. Then there is a bound s_0 > 0 such that the inequality stays strict for every displacement of the edges in time with slope s <= s_0; its margin drops by at most C s^2. The displacement may oscillate at any scale and may have kinks where edges meet.
- **Corollary 22.** (a), (b) and (c) hold for the cyclic inequalities and an odd number of wedges of a disc with any angles. No symmetry is needed. That the extremal surfaces exist and behave at the edges as usual is proved; "entropy" is the least area among surfaces with this behaviour.
- **What is not shown.** There is no number for s_0. For all slopes below 1 the question is open for five and more wedges, also for equal ones, and nothing is said about nearly light-like edges. For wedges of a disc whose circle stays at t = 0, of which no (m-1)/2 neighbours have more than 180 degrees together, a [later paper](https://github.com/arhancanli/quantavane-hrt-five-wedges) (version 3.0) shows that one bound on the slope serves all angles, and gives a conditional proof for all slopes below 1; the hypotheses of that proof are not proved for general times. The proof does not see which inequality is used, so the theorem is no evidence for the cyclic inequalities in general.

## Equal wedges of a disc (Section 13, since version 1.2)
The arrangement is due to G. Grimaldi ([arXiv:2611.41674](https://arxiv.org/abs/2611.41674), Section 3) and to N. Bao and C. Ferko ([arXiv:2608.25287](https://arxiv.org/abs/2608.25287), Section 4.2): a disc is cut into an odd number of equal wedges, and the outside of the disc is the purifier. Both papers assume the cyclic inequality for it. Version 1.1 of this paper described the case of five wedges without naming them; this was an omission.

- **Theorem 20.** In the vacuum of AdS4, for m equal wedges with radial edges on one rotation invariant boundary slice t = T(r), the cyclic inequality holds with strict sign for every odd m, five included, with an explicit positive lower bound.
- **What is assumed.** The HRT surfaces of the wedges are smooth spacelike discs with the usual expansions at edges and corners. If T(0) = T(1) = 0 (the centre at the time of the circle) and |T'| <= kappa < cos(pi/2m) (0.951 for m = 5), nothing more is assumed; uniqueness, nesting and smooth dependence on the angle are proved. For steeper slices these three are assumed too.
- **Where it is not new.** On a slice of constant time it is the known static law. The slices used by Bao and Ferko are, in the vacuum, conformal images of such a slice, so there it is the static law as well. For theories with a renormalization group flow nothing is proved.
- **What it does not say.** Nothing about the cyclic five-party inequality for general regions. The rotation and reflection symmetry put all the surfaces that matter on one slice; this removes the difficulty of the general case. Edges that turn with the radius, and unequal wedges without a condition on the angles, are open for larger slopes.
- **With mirrors.** A [later paper](https://github.com/arhancanli/quantavane-hrt-polygon-symmetry) proves the cyclic inequalities for all regions with the rotations and mirrors of a regular polygon, also in time-dependent states, under the assumptions of Wall's maximin theorem.

## Larger regions (Section 12, since version 1.1)
The lens families decide nothing about large regions. Section 12 says where a violation of a cyclic inequality can *not* be. It uses only strong subadditivity, monogamy and purity.

- If one of the six parties of the cyclic five-party inequality, purifier included, consists of pieces that are uncorrelated with each other, and each piece is correlated only with the parties in one of a few triples (listed in the paper), the inequality holds. Thin lenses are the example. The only lenses left are those of a region between its two neighbours in the cyclic order.
- A violation needs a purifier that is correlated with every pair of neighbouring regions, and every region must be correlated with the next but one, given the one between them.
- Concentric spherical shells at different times obey every static inequality, if their extremal surfaces are unique and lie on slices that are balls. The proof uses the order of the shells; in D = 3, where the end points of the regions are ordered on a circle, this is the theorem of Czech and Dong.
- For five regions with five-fold symmetry around O the inequality is the condition I(O:A1A2) <= (4/5) S(O). For equal wedges of a disc see Section 13, for small slopes Section 14; for other arrangements with this symmetry and without mirrors it is open.

## What is open
**Whether the inequalities 4, 6, 7, the cyclic and the projective-plane ones hold for all HRT entropies in D >= 4 is not known.** "Obeys" is a statement about thin lenses only. Section 12 restricts where a violation of the cyclic ones can be, Section 13 treats one symmetric arrangement, and Section 14 slices of small slope; they do not decide whether there is one.

## What was known
- The toric and projective-plane inequalities: B. Czech, S. Shuai, Y. Wang, D. Zhang ([arXiv:2309.15145](https://arxiv.org/abs/2309.15145)); that they are facets: B. Czech, Y. Liu, B. Yu ([arXiv:2401.13029](https://arxiv.org/abs/2401.13029)). The cyclic ones: N. Bao et al. ([arXiv:1505.07839](https://arxiv.org/abs/1505.07839)). That maximin surfaces give no proof of the five-party inequalities beyond monogamy: M. Rota, S. Weinberg ([arXiv:1712.10004](https://arxiv.org/abs/1712.10004)). The five-party list: S. Hernández-Cuenca ([arXiv:1903.09148](https://arxiv.org/abs/1903.09148)).
- Null reductions: G. Grimaldi, M. Headrick, V. Hubeny ([arXiv:2508.21823](https://arxiv.org/abs/2508.21823)). Tripartite forms: V. Hubeny, Y. Liu ([arXiv:2609.22504](https://arxiv.org/abs/2609.22504)); together these give a part of the statement on projective-plane inequalities.
- That the family of Theorem 5 does not follow from strong subadditivity and monogamy can be read off a function in N. Bao, C. Ferko ([arXiv:2608.25287](https://arxiv.org/abs/2608.25287)).
- The arrangement of Section 13 and the cyclic inequality for it, as an assumption: G. Grimaldi ([arXiv:2611.41674](https://arxiv.org/abs/2611.41674)); N. Bao, C. Ferko ([arXiv:2608.25287](https://arxiv.org/abs/2608.25287)). All static inequalities for large regions at late times in spacetimes with collapsing black branes, at leading order: N. Bao, M. Mezei ([arXiv:1811.00019](https://arxiv.org/abs/1811.00019)).
- Small perturbations of a time-symmetric configuration: A. Mishra and A. Senthilkumar, see above. For AdS3: B. Czech and X. Dong ([arXiv:1905.03787](https://arxiv.org/abs/1905.03787)) for simply connected bulks; B. Grado-White, G. Grimaldi, M. Headrick, V. Hubeny ([arXiv:2407.07165](https://arxiv.org/abs/2407.07165)); T. Chen ([Physics Commons, issue 6776](https://github.com/OpenRSI-Foundation/physics-commons/issues/6776), 24 December 2026), a Lean proof of the cyclic five-party inequality for five intervals that fill one boundary of a rotating wormhole with three boundaries. We did not check that proof.
- The question itself is posed as problems PC-38 and PC-986 of Physics Commons, and by A. Mishra and A. Senthilkumar ([github.com/anshM123/MAJOR](https://github.com/anshM123/MAJOR)).
- We have not found an earlier result of the kind above. The paper says where we searched and where not.

## What is not claimed
- No known law of quantum mechanics is violated.
- Nothing is proved uniformly in the shapes of the lenses, and no explicit bound on delta is given for D >= 5.
- "Entropy" means least area in a class of extremal surfaces that the paper defines. For D >= 5 nothing is said about the maximin form.
- Nothing is claimed about the polyhedrality of the set of HRT entropies.

## Programs
Python 3.9 or newer with `numpy` and `scipy`. Each program prints one line `RESULT` at the end. See `programs/README.txt`.

| Program | What it does |
|---|---|
| `five_parties_certificate.py`, `five_parties_lp.py` | the table of the five-party null reductions, two separate programs |
| `families_explicit.py`, `families_lp.py` | toric, cyclic and projective-plane inequalities: the explicit sums of the paper against the definitions, and again by linear programming |
| `entropy_vector.py` | the finite checks for Theorem 5 |
| `cyclic_larger_regions.py` | Section 12: the identities term by term, two explicit functions, the expansion for nested surfaces; with controls |
| `equal_wedges.py` | Section 13: the Killing field of the proof on random slices, and the extremal surfaces of the wedges in floating point; with controls; not part of a proof |
| `balanced_nets.py` | Section 14: the cancellation at edges and at points where edges meet, in integers, with controls |
| `six_parties_criterion.py`, `six_parties_vectors.py` | the count on the six-party list, two separate programs; the list is downloaded from its repository |
| `analysis_checks.py`, `nonlinear_d5.py` | numerical checks of the analysis, not part of a proof |

    cd programs && ./run_and_check.sh python3 five_parties_certificate.py

The theorems on the infinite families, on the wedges, on slices of small slope and the analysis have written proofs that use no program. Theorem 5 uses one finite check, that a vector obeys strong subadditivity and monogamy. The five-party table is a finite exact check, and its entries are also printed in the appendix of the paper.

## Correction in version 1.4 (26 December 2026)
In Section 13, versions 1.2 and 1.3 printed two numerical values of 4G Q that were too small:

| case | printed | corrected (floating point, no error bounds) |
|---|---|---|
| slice t = 0, nine wedges, from differences of areas | 1.659 | 1.660 |
| slice with slope 0.9, five wedges, from differences of areas | 1.75, with an uncertainty of about 0.03 | 1.771 |

The reason was a cutoff at the corners of the regions that was too large in a second program. The table in Section 13 has other values, from another method; it is right and unchanged. No theorem and no proof uses these numbers. The other changes are references to a later paper, a hypothesis that the summary of the polygon paper in Section 13 had left out, and a remark on a last digit. The numbers of sections, theorems, equations and tables are unchanged, and so are the programs.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
