# Predecessor holes for the prescribed affine seed

These notes study the concentration parameter of the rationally selected basis after reduction modulo the prime group order. The seed follows the conditional-expectation bit rule, and rows are selected in the native left-first order. The infinite growing-arity question for the completed basis is open.

- [One missing dimension](ONE_PIVOT.md) gives a last-pivot criterion, a sufficient height bound and an exact 57-hole census.
- [Profiles at a single hole](single_hole_profiles.txt) gives cross-block rank estimates and a seven-block example where every pair of deep blocks has full projected rank.
- [Joint rank](joint_rank.txt), [shortest covering suffixes](shortest_suffix_rank.txt) and [basis completion](completed_basis.txt) contain the supporting rank and selector arguments.
- [Seed sizes and growing arity](growing_arity.txt) and the [two genuine seed certificates](certificate.txt) give the size estimates and recorded finite inputs.

The two directories named by group order contain the genuine two-block masks, bit decisions and rank data. The five- and seven-block controls use supplied arities and a rescaled width.

To reproduce the single-hole and one-pivot results, run these commands from this directory with Python, NumPy and python-flint.

```sh
python -B fixed_boundary_profiles.py
python -B one_pivot.py
```
