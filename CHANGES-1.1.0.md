# Changes in version 1.1.0

*A local quantum memory invisible to continuous conservation laws*  
Seth Douglas and Nidhal Mghirbi  
Concept DOI [10.5281/zenodo.25166306](https://doi.org/10.5281/zenodo.25166306)

The four theorem conclusions and the uniform retention bound are unchanged.

## Added in version 1.1.0

- Section 5 specifies one universal interpreter, its online and two finite entry formats, its clock and the cleanup that applies the terminal frame. The example program `#11100` shows how the step count selects the left reference.
- The accompanying programs include the 88-instruction interpreter, 49,906 literal logical exchanges, four on-site families, a deterministic generator and a parameterized microscopic expansion. The alphabet includes all 5,448 combinations of a head state and a tape symbol.
- Lemma 5.1 proves the local protection and determinism claims. Two independent algorithms exhaust the guard cases, including malformed surroundings. Lemma 5.2 applies these facts to return paths. Lemma 5.3 constructs a realizing path and restores the vacancy layout and ordered second list.
- Appendix A and the program guide give reproduction commands and counts. Fourteen literal executions cover all three formats and every opcode.

## Clarifications

The concrete implementation uses six interleaved stacks on a single tape. A unary clock replaces the previously unspecified machine's binary counter, and each stack command returns to the flag. The choice fixes one member of the construction family. The limiting real need not be identical for different universal machines or clocks.

The control-register proof counts the intervening layers and bounds both remote supports. The address proof relates the physical and logical cuts at a scheduled read. The text now defines a tag before use and gives the one-cell preparation probability for the chosen padding.

The abstract identifies bounded tracial fixed operators. Table 1 scopes agreement with trace to the specified evaluations of fixed data. Theorem A(3) explicitly quantifies over every s in [0, 1]. The archive line and the disclosure are unchanged.

