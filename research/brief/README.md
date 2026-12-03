# One-page research brief

**[A sharper theoretical bound for elliptic-curve discrete logarithms](elliptic-curve-research-brief.pdf)** · 3 December 2026

A public-facing summary of the conditional v4 coefficient comparison and the fixed-shift theorem. This is an explanatory brief, not an independent proof or a practical cryptographic benchmark. For the mathematics and scope, see the [v4 guide](../../derivations/v4-guide.md), [main result](../../MAIN_RESULT.md), and [comparative audit](../../COMPARATIVE_AUDIT.md).

## Rebuild

From the repository root:

```sh
python -m pip install reportlab==4.4.9
python research/brief/build_brief.py
```

The optional X-ready PNG can be generated with Poppler:

```sh
pdftoppm -r 180 -png -singlefile research/brief/elliptic-curve-research-brief.pdf elliptic-curve-research-brief
```
