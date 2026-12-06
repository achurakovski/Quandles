# Quandles

Source of Andrei Churakov's *On the Augmentation Conjecture for Quandle Rings* and supplementary calculations on integral idempotents of augmentation zero.

- [English PDF](paper.pdf).
- [LaTeX source](main.tex), with the figure in [pictures](pictures/).
- [Source archive for arXiv](quandlerings_augmentation.tar.gz).

The source and PDF are the English manuscript from the final local arXiv project. The bibliography and TikZ diagrams are included in `main.tex`. To compile, run `pdflatex main.tex` twice from the repository root with the packages listed in the preamble, including `tikz-cd`.

## Supplementary calculations

The notes and exact verification programs in [research](research/) concern the property that every nonzero idempotent of the integral quandle ring has augmentation one.

| Construction | Notes | Verification |
|---|---|---|
| Four-letter presentation on 24 elements | [Proof](research/Q24-four-letters.md) | [Presentation and idempotent](research/Q24-positive-presentation-certificate.py), [multiplication identities](research/Q24-presented-nonscalar-certificate.py) |
| Two-generator examples on 32 elements | | [First formula](research/presented-quandle-32.py), [one-product formula](research/quandle32-one-product.py) |
| The 34-element quandle | [Proof](research/presented-quandle-34.md), [short factorization](research/quandle34-four-letter-factorization.md), [Eisenstein integers and squaring](research/quandle34-eisenstein-ru.md) | [Original certificate](research/presented-quandle-34.py), [factorization](research/quandle34-four-letter-factorization.py), [Eisenstein identities](research/quandle34-eisenstein.py) |
| Involutory examples | | [49-element example](research/presented-kei-49.py), [harmonic involutions over the field of order 13](research/PSL2F13-harmonic-involution-certificate.py) |
| Two commuting copies of the 27-element example | [Four-letter presentation and proof](research/quandle54-orthogonal-four-letters.md) | [54-element example](research/quandle54-orthogonal-four-letters.py) |
| Wreath-product construction on 114 elements | [Presentation](research/quandle114-presentation.md), [orthogonal decomposition](research/quandle114-orthogonal-decomposition.md) | [114-element example](research/quandle114-wreath-strict.py) |
| Joint fixed spaces and orthogonal decompositions | | [Comparison](research/quandle-idempotent-orthogonal-summands.py) |

These are supplementary research notes. The examples on 54 and 114 elements use copies of the earlier 27-element example. The certificates on 32 elements also exhibit affine lines of idempotents. The indicated certificates for 24, 34, 54 and 114 elements exclude rational affine lines through their specified witnesses.

The programs use exact arithmetic and require Python 3.10 or later with its standard library. For example, from the repository root run

```sh
python -B research/quandle54-orthogonal-four-letters.py
python -B research/quandle-idempotent-orthogonal-summands.py
```

Keep the files in `research/` together, since the comparison program runs three neighboring certificates.
