# Research record · 19 December 2026 UTC

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers. OpenAI Codex (gpt-6.3-astra xhigh) assisted the search, derivations, code, checking and writing. [28 selected research tool events](trace.jsonl), redacted, UTC. Extraction may truncate excerpts or merge columns. See [Section 19](proof.md) for references.

## Scope and literature

- Verified the pinned modes and frequencies in [Gràcia and Sanz-Perela](https://arxiv.org/abs/1603.05516v2), (14)–(15). Use the dimensionless inharmonicity coefficient in the squared frequency. The eigenfunctions are orthonormal in the unloaded mass inner product.
- Read the [Dalmont and Maugeais manuscript](https://hal.science/hal-02166229v2), especially Sections 2 and 4.1 on nonuniform density and finite tuning tolerances. Checked [Kemp](https://doi.org/10.1007/s42452-020-2391-2) for bass guitar strings and [Szalai and Antali](https://doi.org/10.1088/1742-6596/3190/1/012002), Sections 5–6 on small mass sensitivities and a three-point design. The latter discusses [Dalmont 2021](https://doi.org/10.1051/aacus/2021002); checked that abstract, but direct full-text retrieval returned 403.
- Searched arXiv, Crossref and OpenAlex records by inharmonicity, string stiffness, mass loading, tuning, partials, winding and eigenvalue ratios. Some Crossref searches and OpenAlex citation requests were rate-limited. Compared citing titles returned by Semantic Scholar for the three piano mass design papers. No previous statement or solution of this particular joint asymptotic problem located; coverage is not exhaustive.
- Screened overlapping Commons tables with 5543, 411 and 85 records plus contributions, and 3277 GitHub issues through #3478 with updates through #3522. Other mass questions involved unrelated settings.

## Checks and limitations

- The end mass is close to a pin, not exactly on it. Checked that the second resolvent term has the opposite effect from the fourth-order sine correction and that cross terms between opposite ends are lower order. The linearized optimum is not a lower bound for the continuum model.
- Checked the even and odd blocks of the moment matrices separately. For the lower bound the mixed centered-square entry recovers the second moment without assuming pointwise control of each low harmonic. For the upper bound a continuous density selection is needed because an arbitrary atomic realization need not be close in variation to uniform.
- Reconstructed linear moment witnesses for five sizes, checked the flexible Green expression against sine sums, and compared the single-atom response with and without feedback at seven sizes. These tests do not address arbitrary singular bulk loads.
- Initial finite designs with poorly placed nodes produced negative masses. Shifted the interior locations, then verified one positive mass box and the continuum mode indices by real balls. Refined the minimizing scalar separately at higher precision before enclosing it. Tested three altered boxes. Checked the rounded center independently with fourth-order shooting. See the [guide](README.md).

Original text and data CC BY 4.0; original code Apache-2.0.
