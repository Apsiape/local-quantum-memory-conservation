# A local quantum memory invisible to continuous conservation laws

Seth Douglas and Nidhal Mghirbi. Version 1.1.0 (2026-12-13). [All versions on Zenodo (DOI 10.5281/zenodo.25166306)](https://doi.org/10.5281/zenodo.25166306).

**This is a preprint. It has not been peer reviewed.**

## Abstract

Can conserved quantities predict how much entanglement survives local relaxation? A common approach to thermalization in isolated systems uses a generalized Gibbs ensemble that maximizes entropy at the initial values of conserved quantities. We construct a uniform finite-depth circuit on the infinite square lattice for which this prescription predicts a completely mixed pair of qubits, although the pair stays arbitrarily close to a Bell state. The input is a computable full-rank product over cells. Every finite region converges without time averaging. Every exactly conserved function on translation-invariant states that is continuous in their local data takes the same value on the input, the limiting state and the infinite-temperature state. Computing the limiting Pauli Z correlation to arbitrary accuracy is equivalent to solving the halting problem. Its binary expansion is Martin-Löf random. Bounded tracial fixed operators retain the signal. Approximating any informative conserved vector with certified mean-square error requires solving the halting problem, even for extensive charge densities with the tracial covariance norm. These are existence results for engineered circuits. They leave room for generalized ensembles with other notions of conserved data. On a classical line of fair bits, one reversible circuit retains nearly a bit per site that all computable invariant records together miss.

## Contents

- `CHANGES-1.1.0.md`: the changes in this version.
- `local-quantum-memory-conservation.pdf`: the paper.
- `paper/`: the LaTeX source and, in `paper/anc/`, the programs it describes.
- `README.txt`: the archive's own description, with build and run instructions.

## Licensing

Text and figures: CC BY 4.0. Programs in paper/anc/: MIT License. Licence texts: `LICENSE-CC-BY-4.0.txt`, `LICENSE-MIT.txt`.

## Citation

Please cite the paper through its Zenodo record, [doi:10.5281/zenodo.25166306](https://doi.org/10.5281/zenodo.25166306). `CITATION.cff` gives the same in machine-readable form.
