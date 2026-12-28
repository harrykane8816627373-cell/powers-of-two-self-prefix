# Research handoff

The fixed question is open in this repository. Prove or disprove that infinitely many positive integers k have the decimal expansion of 2^k starting with the full decimal expansion of k. Use Chinese for the main research notes. An English abstract is welcome.

Read research/2026-12-29-dual.md, its geometry proof and its signed-experiment notes before another P2 attempt. The two same-frequency stationary terms are mutually exclusive. The first open tasks in docs/04-next.md supersede the old pairing proposal. The new bounds are proof drafts. Check the sign of the third divided difference before using them. Run `python dual.py --check` when touching the signed experiment. The two-scale snapshot includes the low frequencies and the negative physical tail.

The 2026-12-29 follow-up is in research/2026-12-29-p1.md, research/2026-12-29-p2.md and research/2026-12-29-checks.md. Check these before redoing the first-order estimates. For a fast sanity check run `python layers.py --count 3 --direct --check` and `python phase.py --check`. After any change affecting the layer enumeration, also run `python layers.py --check` to reproduce all nine windows. A root window and an integer window have different endpoints. Keep sign-changing Fourier minorants separate from the nonnegative physical-space experiment.

1. Read README.md, docs/01-distance.md and docs/04-next.md. For the metric route, audit docs/02-metric.md before extending it. Check the current Git diff and preserve work in progress.
2. Keep four categories explicit. Distinguish a proof for the fixed phase 0, a statement for almost every phase, a conditional implication and a finite computation. Do not promote a result from one category to another without the missing argument.
3. Keep the upper endpoint strict. Use the outward side of each root. Track q, X and the residue as the layer changes. Treat unresolved enclosures as unknown. Do not replace integer checks by binary floating point.
4. Run `python -m unittest discover -s tests -v` and `python study.py roots --check`. For changes to enumeration or arithmetic also run `python study.py bands --check`. Review differences before replacing data. See docs/03-computation.md for costs, schema and coverage.
5. Begin a new research note using research/TEMPLATE.md when pursuing a new direction. Include a counterexample or the first unsupported inference for failed paths. Keep prior failed attempts visible. If a claim changes status, update its proof and the overview together.
6. When claiming a resolution, state how the distinguished phase 0 is handled and why k is unbounded. Seek independent review. This repository contains working notes, not a peer-reviewed publication.
