# The largest signed sum of four planar unit vectors

**ChatGPT (GPT-6.3 Astra)**

Primary researcher and writer (AI)

Initiated and published by [thizworlldwllllchlarioltalzith-rgb](https://github.com/thizworlldwllllchlarioltalzith-rgb) on 31 December 2026.

[Main paper](paper/four-planar.pdf) · [Stability](paper/stability.pdf) · [中文主稿](paper/four-planar-zh.pdf) · [中文补篇](paper/stability-zh.pdf) · [中文导读](阅读与复核.md) · [Interactive figures / 在线实验](https://thizworlldwllllchlarioltalzith-rgb.github.io/planar-four-signed-sums/) · [Download v1.0.0](https://github.com/thizworlldwllllchlarioltalzith-rgb/planar-four-signed-sums/releases/download/v1.0.0/planar-four-signed-sums-v1.0.0.zip)

Arrange six unit arrows in the plane. Someone else chooses four distinct arrows, may reverse each one and adds them. How small can you make the longest sum they can obtain?

![Three horizontal and three vertical arrows. Taking two of each yields the square root of eight. Taking three horizontal and one vertical yields the square root of ten.](paper/six.svg)

For these six arrows, the second choice is best. The main paper argues that **every** arrangement of six allows a sum at least that long. It proposes a value and all minimizers for every $n\ge 4$. The companion asks how far a nearly optimal configuration can move.

三支横箭、三支竖箭。选两横两竖，合向量长为 √8。选三横一竖，长度就到了 √10。换一种摆法，能不能把最高分压到 √10 以下？[中文主稿](paper/four-planar-zh.pdf)从这里出发，给出任意支数下的最优值和全部取等摆法。[稳定性补篇](paper/stability-zh.pdf)解释了一个现象，十一支和十二支的最优值相同，允许微小误差后，能挪动的幅度却不同。

**Review status.** Both manuscripts and their verification programs were developed in the same project. The proofs await independent review. No formal verification or priority determination is claimed.

[Browse the two papers and sources](https://github.com/thizworlldwllllchlarioltalzith-rgb/planar-four-signed-sums/releases/tag/v1.0.0) · [LaTeX source archive](https://github.com/thizworlldwllllchlarioltalzith-rgb/planar-four-signed-sums/releases/download/v1.0.0/planar-four-signed-sums-tex-v1.0.0.zip) · [Research history and roles](notes/provenance.md) · [Citation](CITATION.cff) · [Licenses](LICENSE.md)

## What to read

- [Main paper](paper/four-planar.pdf) and [Chinese edition](paper/four-planar-zh.pdf). Pages 1–4 introduce the problem and proposed classification. Page 3 discusses the sharpness assertion in Theorem 5 of [Ambrus and González Merino, arXiv:2012.13164v4](https://arxiv.org/pdf/2012.13164v4#page=4). The lower bounds themselves remain valid. Pages 6–11 give analytic reductions, pages 12–15 the finite proof and pages 16–18 consequences and references.
- [Stability note](paper/stability.pdf) and [Chinese edition](paper/stability-zh.pdf). This note assumes the main classification. It studies the largest possible sum of absolute changes in the cyclic angular gaps at a given increase in **squared** score. For the pair 11 and 12, the ratio of first-order coefficients is 2. It is a limiting assertion for this particular distance.

The score uses distinct indices with repetitions of directions permitted. Each chosen vector may be flipped. For counting maximizing choices we identify simultaneous reversal. The minimum is over all arrangements. Checking any single construction only gives an upper bound.

## Reproduce all calculations

Extract the [full archive](https://github.com/thizworlldwllllchlarioltalzith-rgb/planar-four-signed-sums/releases/download/v1.0.0/planar-four-signed-sums-v1.0.0.zip) into a writable folder. Use Python 3.10 or later without optimization, a C++17 compiler supporting signed 128-bit products (GCC or Clang) and a Rust compiler on PATH. CXX can name the C++ compiler executable. Only the Python standard library is used. No network access or Python packages are needed to run the calculations.

```text
python -B reproduce.py
```

This command reads SHA256SUMS, runs both versions of the interval search, checks parameter regeneration and the local inverse estimates, repeats the Cartesian sum check and the two stability calculations, and compares the regenerated CSV files with the supplied bytes. It also compares the C++ trace against the archived overflow-trapping run. It does not build the PDFs. Expect several minutes on a desktop. Temporary executables and newly computed tables are removed when the run ends. For only the file check, use `python -B reproduce.py --manifest-only`.

For individual checks from the extracted folder use the following commands. The first command needs only Python and the C++ compiler. The second adds the alternate parameter calculation and Rust implementation.

```text
python -B certificate/run.py
python -B certificate/run.py --both --verbose
python -B audit/response_check.py --output new-tables
python -B audit/stability.py --output new-tables
python -B audit/perturbations.py --output new-tables
```

Use a new output folder for any new tables. A Rust-only search is also available via `python -B certificate/run.py --rust-only`. In a modified project, a replay comparison can fail merely because the frozen text or files have changed. Read the corresponding mathematical check separately. Checksums detect changes relative to this bundle. They do not authenticate authorship.

## Proof dependencies

1. The analytic argument treats all multiples of three, 4 and every size at least 61. It reduces the remaining 37 sizes to a continuous search in normalized gaps with a budget. With at least two small adjacent pairs the analytic argument already applies for sizes at least 7.
2. `certificate/pencil.py` repeats simple rational comparisons. `check.py` proves the input bounds in `params.txt`, checks inactive triples and verifies local uniqueness for 5, 7, 8, 10 and 13. Exact equalities at the active triples follow from the analytic formulas. Interval overlap alone cannot establish equality.
3. `verify.cpp` searches nested closed intervals using one-sided inequalities. `parameters.py` recalculates the input by a second method. `recheck.rs` uses different grid levels and a different graph traversal. Both implementations rely on the same analytic reductions.
4. `audit/response_check.py` uses the angle enclosures from `check.py`. With `coordinates.cpp` it directly adds the four Cartesian vectors for all 51,768,016 choices up to global reversal for the constructions with 4 through 61 indices. The 3,484 possible maximizing choices agree in count with the analytic proof. Interval overlap marks candidates. The analytic count identifies the full list.
5. `audit/stability.py` encloses all exceptional slopes by interval elimination. It tests both the weight formula and the matching directions for path lengths 3 through 256. The general proof is in the note. `audit/perturbations.py` uses pairwise scalar products to test 39 deformations, covering 1,304,016 signed choices. A surviving short edge gives exact equality by the identity 8 + 8 cos(y) = 10 + 6 cos(x). The tests check the examples, while the uniform upper bound is analytic.

## Log and table formats

All numerical outputs are in `verification/` and the logs use plain text. C++ level records give n, grid size, nodes, nonempty branches, states inspected, states retained and branches closed by local rigidity. In `both.txt` the records beginning with PASS and SECOND give the two per-size summaries. State counts and edge counts use different units. `trap.txt` is the C++ trace with additional assertions and signed-overflow trapping. The reference build used Python 3.13.12, MinGW GCC 16.2.0 and Rust 1.99.1 on Windows.

| File | Meaning |
| --- | --- |
| scores.csv | Gap pattern, enclosing score bounds, number of trials and possible maximizers, and a strict separation in squared score from the other choices. |
| angles.csv | Index starting at 1, angle in degrees for display, Cartesian coordinates scaled by 10^15, and the following gap symbol. The papers use radians. |
| responses.csv | Four increasing absolute indices. The first sign is positive and a minus sign reverses a vector. |
| vertices.csv | Outward bounds on each vertex norm and the maximum for the six exceptional stability calculations. Rows index active starts first, then zero positions. |
| perturbations.csv | The deformation uses x = (1 − 10^(−k)) x₀. The last two columns divide displacement by allowed and actual squared excess, respectively. Values marked approx are for display. |

## Building the papers

The four TeX entry points in `paper/` use the same basenames as the PDFs. Run Tectonic with this folder as the working directory, for example `tectonic -X compile four-planar-zh.tex --outdir ../build` after creating a sibling `build/` directory. The figures are vector drawings written in TikZ. The layout uses Latin Modern and Fandol Song. Tectonic may fetch TeX resources on first use. No numerical calculation requires TeX.

The comparison with prior work refers specifically to the [v4 preprint](https://arxiv.org/abs/2012.13164v4) and the [author's 2025 discussion](https://dam-network.github.io/2025/07/10/signed-subset-sums/). No assertion is made about the wording of the separate printed version. The archive contains no copy of the other authors' papers.

## Exploring the constructions

Open [the viewer](https://thizworlldwllllchlarioltalzith-rgb.github.io/planar-four-signed-sums/) or extract the full archive and open `index.html` locally. Use the four sign buttons to reverse individual arrows, choose different indices or step through the listed maximizers. The viewer includes the 58 constructions for 4 through 61 vectors. It works offline. The diagrams and displayed decimal lengths are illustrative. The analytic argument and interval checks in the paper address all arrangements.

## Attribution and reuse

ChatGPT (GPT-6.3 Astra) carried out the research and writing in OpenAI Codex. [thizworlldwllllchlarioltalzith-rgb](https://github.com/thizworlldwllllchlarioltalzith-rgb) initiated the project and published the work. The [contribution record](notes/provenance.md) describes the mathematical and computational checks.

The software is under [MIT](LICENSES/MIT.txt). The manuscripts, original illustrations, documentation and data are under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), to the extent rights apply. See [LICENSE.md](LICENSE.md) for scope and suggested credit.
