# Bounded prime gaps: a finite audit and a methods note

This repository contains two standalone manuscripts and the finite evidence needed to rerun their checks. It makes **no priority claim for 158**.

| Read | What the note establishes |
| --- | --- |
| [An appendix implication and independent checks for bounded prime gaps](papers/research-note.pdf) · [TeX](papers/research-note.tex) | Keep all 36 shifts in the sieve weight, but count primes only at the first 35. Under the specified comparisons in Song–Yue v1, positivity then gives a gap at most 158 without an endpoint-pair penalty. The note also gives two local alternatives to zero-free-region arguments and a counterexample to a uniform dense-divisor substitution. |
| [Local sieve geometry and reciprocal phases](papers/method-note.pdf) · [TeX](papers/method-note.tex) | A charged two-coordinate threshold and critical asymptotic, a two-channel bound for a specified pair, and a limitation on absolute Fourier recombination. These results do not supply a numerical prime-gap bound. |

## Reproduce the finite checks

Use Python 3.10 or newer with assertions enabled. From this directory:

```sh
python3 -I -B verify.py --strict
```

On Windows, use `py -3 -I -B verify.py --strict`. There is no package installation, network request, external data path or compiler step. The runner checks [SHA256SUMS](SHA256SUMS), then executes 11 tests in fresh Python processes without site packages. The manifest covers each released file except itself. Strict mode rejects extra files, including build products; omit `--strict` in a working copy containing your own files. A matching hash detects changes relative to this manifest, not the identity of its publisher.

**Expected output:** `PASS: 11/11 offline checks.` Key intermediate results:

- A.182: 36 admissible shifts; the first 35 have span 158. Both sets of A.80 pivot minima match.
- A.103: 1,485 pair–band records; A.116: 24 bands; A.179: 2,506 distinct selected modes.
- At the original prices, the lower endpoint in A.193 rounds down to **0.000086046800824544**. Subtracting the three separately displayed bounds gives 0.000086046800820 instead. The inequalities printed in the source also suffice: 0.00007677.
- The ideal 36-coordinate Schur certificate gives a bound below 3.684015. The fixed 37-slot (width-168) example lowers one pair's certificate cost by more than 0.00130653, conditional on the stated profile error budget.

## What is and is not checked

**Research note.** All numbering refers to Zhao Song and Song Yue, [*Bounded Gaps Between Primes: An Upper Bound of 162*, Hexagon 2612.02215v1](https://hexagonmath.org/2612.02215v1). The argument uses the pointwise comparison A.188, the identity in the proof of A.193, continuity as shown in the proof of A.194, and A.196–A.197. The analytic inputs to these statements, including the high-modulus prime-distribution estimates, are not independently proved by the code. The two local replacements do not remove all such inputs. A separate [Glazer-directed project](https://github.com/elliotglazer/astra-6-3-math/tree/prime-gaps-v2.0.0/prime-gaps) also treats 158.

The verifier reassembles the **finite certificate from archived numerical inputs**. It recomputes sums, rational inequalities, allowed indices and guards. It does not regenerate the upstream integrations or every projected mode, verify all analytic error estimates, or infer a distribution theorem from numerical agreement. See the [data guide](evidence/audit/README.md) for units, omitted inputs and provenance.

**Methods note.** The [derivations](evidence/methods/DERIVATIONS.md) distinguish theorem statements from sample brackets, Schur rows, a finite CRT test, and a frozen-profile calculation. The asymptotic and reciprocal-phase arguments are on paper, not inferred from finite examples.

**Separate appendix.** The [six-shift matrix example](evidence/appendix/matrix-example/README.md) compares matrix prices and scalar windows on one fixed two-profile subspace. It is not used in either paper. It does not certify an arithmetic gain or an improvement in prime gaps.

## Build the papers

Both TeX files are self-contained pdfLaTeX documents with built-in bibliographies. A normal TeX Live installation with Latin Modern, AMS packages, geometry, booktabs, microtype and hyperref is sufficient. Compile **twice** in a separate build directory. For example, copy both TeX files there and run:

```sh
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error research-note.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error research-note.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error method-note.tex
pdflatex -no-shell-escape -interaction=nonstopmode -halt-on-error method-note.tex
```

The PDFs in the release have five pages each. A different TeX version, font installation or build timestamp may change the PDF bytes. The provided PDF hashes identify this release.

## Provenance, AI assistance and licensing

**Coordinator / publisher:** Jinhang Qiu (裘金杭). Human involvement was limited to orchestrating AI agents, providing source papers, and suggesting reference and exploration directions; the detailed mathematical derivations, proofs, and verification scripts were produced by AI systems.

GPT-6.3 Astra and other AI tools took part in mathematical research, proof development, implementation, drafting and internal review. Gemini helped revise the manuscripts. Internal AI and computational checks are not independent human peer review or formal proof verification.

**License for original material:** Original code and verification scripts are released under the [MIT License](https://opensource.org/licenses/MIT); original manuscripts, notes, and documentation are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Third-party materials retain their own terms. In particular, the integer data in `evidence/audit/tables.json` were transcribed and reformatted from Tables 6–15 of the Song–Yue preprint linked above, distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The source manuscript itself is not included.
