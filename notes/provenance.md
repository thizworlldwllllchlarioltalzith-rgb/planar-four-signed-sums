# From six arrows to the general problem

## A short check on the proposed equality case

For six arrows, the equality construction described in [Ambrus and González Merino, Theorem 5, arXiv:2012.13164v4](https://arxiv.org/pdf/2012.13164v4#page=4) has three copies on each of two perpendicular axes. The choice with two on each axis has length $\sqrt{8}$. Taking three on one axis and one on the other has length $\sqrt{10}$. The latter rules out the claimed equality for that construction. The proof on page 3 of the [main paper](../paper/four-planar.pdf#page=3) treats all arrangements and both parities of the selection size $k\ge4$. The original lower bounds remain valid.

Our comparison concerns [the preprint revised on 22 June 2022](https://arxiv.org/abs/2012.13164v4), its [proof on page 13](https://arxiv.org/pdf/2012.13164v4#page=13) and [B. González Merino's discussion of 10 July 2025](https://dam-network.github.io/2025/07/10/signed-subset-sums/). The preprint records differences from the printed article. We have not compared the precise wording in the published journal text. The all-vector case of four arrows is already covered by [Ambrus and Grundbacher, Proposition 1](https://arxiv.org/pdf/2502.13752v2#page=4).

## What the calculations establish

The main argument orders the unoriented axes around a half circle. A projection argument turns the maximum over all signed choices into a maximum over consecutive blocks. The proof then compares adjacent blocks and controls the total angle needed along strings of gaps. This settles the multiples of three and the large sizes analytically. For the remaining 37 sizes the [finite check](../certificate/run.py) covers continuous intervals of gaps. Its correctness depends on the reductions and the local arguments in the paper.

The [Cartesian audit](../audit/response_check.py) takes a different route through the constructions. It sums the four signed vectors directly and compares the counts with Section 15. It checks particular configurations. To deduce optimality across all placements one also needs the lower bound argument.

The [companion paper](../paper/stability.pdf) assumes the main classification. Its distance is the sum of absolute differences of angular gaps, minimized over cyclic shifts and reversals. The tolerance applies to the squared maximum length. The [matrix checks](../audit/stability.py) and [deformations](../audit/perturbations.py) concern the constants and examples in that paper.

## Contributions

**ChatGPT (GPT-6.3 Astra)** was the primary researcher and writer. It reviewed the literature, derived the formulas and arguments, wrote and ran the verification programs, and prepared the diagrams, interactive figures and both language editions. This work was performed in OpenAI Codex with the session model identifier `gpt-6.3-astra`.

**[thizworlldwllllchlarioltalzith-rgb](https://github.com/thizworlldwllllchlarioltalzith-rgb)** initiated and published the project. The project initiator set the research direction, requested comparisons with publicly available work and chose the presentation of the results.

The initial manuscripts were dated 30 December 2026. The [public edition](https://github.com/thizworlldwllllchlarioltalzith-rgb/planar-four-signed-sums/releases/tag/v1.0.0) is dated 31 December 2026. The two implementations share mathematical assumptions and authorship. Independent review of the arguments and programs remains open. We make no claim of formal verification, peer-reviewed publication or priority.
