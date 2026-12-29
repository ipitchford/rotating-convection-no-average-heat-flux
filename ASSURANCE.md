# Assurance

Status: unrefereed research candidate. AI-assisted. Computer-assisted proof: written mathematics together with inequalities proved in interval arithmetic. Not peer reviewed. Not formally verified.

## What rests on what

| Step (paper location) | Kind of argument |
|---|---|
| Neutral waves, reduction to ordinary differential equations in the vertical variable (Section 2) | written proof |
| Strict inequalities for the neutral value, its slope and the cubic coefficients, for all rotation coefficients and Prandtl numbers in the stated ranges (Propositions 2.4 and 2.5; Section 3) | **computer-assisted:** interval arithmetic, by two separately written sets of programs with different methods |
| Admissible cells and the additional modes of a rectangle (Section 4) | written proof, using Proposition 2.5 |
| Evolution, uniform decay, the six-dimensional invariant graph (Sections 5 and 6) | written proof |
| The cycle, its attraction, long visits (Sections 7 and 8) | written proof, using the inequalities |
| Limit points of the averages; the heat current; the two plates (Section 9) | written proof, using the inequalities |
| The two examples (Table 2) | computer-assisted, interval arithmetic |
| Further cases and the instability beyond the restriction (Section 10) | written proof; the inequalities at one rotation coefficient are computer-assisted |
| The explicit range of μ (Appendix A) | written proof; elementary comparisons also tested by a program |
| Figure 1 | ordinary floating-point computation; **illustration only, not part of the proof** |

The two sets of programs share no code. **Both use the ball arithmetic of Arb/FLINT, so a fault in that library could affect both.** They are also applied to 27 control cases, in which a statement is false, data have been changed on purpose or an enclosure is deliberately too coarse. Every one has to be refused. A refusal means that the program did not prove the statement. No program checks the analysis.

## Review record

The reviews were AI-assisted and adversarial. They are internal checks, not peer review. No human specialist has read the paper.

1. **Proof, before the paper was written.** One reviewer read the complete proof for nearly hexagonal cells and found no outstanding gap in the main result. It asked for minor clarifications, which were made. The part on rectangles was written after this review.
2. **Numerical inequalities.** A second check derived the vertical problems again and wrote new programs with a different method. Every strict inequality was confirmed, those for rectangles included. This check did not cover the analysis for rectangles. These programs are the second set in `package/`.
3. **Paper.** A reader with no part in the work read the complete paper, the part on rectangles included, and recommended minor revision. It found every theorem supported. Two statements outside the main theorem were too general and were repaired: one said that the heat currents of the rolls are ordered in every rectangle, which holds only for the rectangles of Theorem A;
   the other lacked a condition near the rotation coefficient at which stress-free rectangles lose the cycle. The reader also asked for precision about stability with stress-free plates and for changes of wording. It ran the fifteen short programs and 17 of the 10,000 pieces of the long one, and recomputed the main example by a method of its own.
4. **Changed paper.** The author made all requested changes. They include longer arguments for Proposition 1.1, Lemma 10.1 and Appendix A.4 to A.6. **The changed text was not read by a further reader.** Version 0.1.1-candidate changes nothing in the mathematics and was not reviewed again.

## Prior art

Searches on 29 December 2026 covered arXiv listings, OpenAlex, DataCite, GitHub, the web, and the papers that cite Gaunersdorfer (1992) and Takens (1994) in Semantic Scholar. The paper knows of no earlier proof, for the Boussinesq equations or any other convection problem, that the long-time mean heat transport can fail to exist for an open set of initial states.

The parts were known. Rolls that replace one another in a rotating layer go back to Küppers and Lortz (1969), Busse and Heikes (1980) and Goldstein, Knobloch and Silber (1992). That averages along such cycles do not converge in ordinary differential equations is due to Gaunersdorfer (1992) and was studied by Takens (1994). Section 1.5 of the paper gives the credit in full.

Limits of the comparison: zbMATH and MathSciNet were not searched, and most hits were judged by title or abstract. **Clune's thesis (Berkeley, 1993) has not been read. It is credited, through Krupa's survey of 1997, with the coefficients that give a stable cycle for rigid plates. Of the article by Clune and Knobloch (1993) only the abstract was read.** `RESEARCH_GATES.json` lists the queries that bear on each claim, as they were sent, with time, service and result, and says how far the main sources were read. The search record of version 0.1.0-candidate was incorrect; `PROVENANCE.md` says how. A search of limited scope is not proof of absence.

## Runs

See `REPLAY_RECEIPT.md`. The research CI checks the digests and repeats fifteen of the sixteen programs on Linux at every push. It does not run the long one, `second/certify.py strip`.
