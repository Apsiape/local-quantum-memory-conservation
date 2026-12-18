# Finite checks for A local quantum memory invisible to continuous conservation laws

## Full local rule system added in version 1.1.0

Run these commands here with Python 3.13 and Node.js 24. They use only the standard libraries. Run one at a time. Assertions must be enabled.

```text
python -I -B generate.py --check
python -I -B guards.py
node --max-old-space-size=320 windows.js
python -I -B lift.py
python -I -B paths.py
```

Omit `--check` to regenerate the three ASCII tables with LF line endings, no header and tab-separated fields. With the option, generation compares every byte without writing. All table indices and code addresses start at zero.

| Table | Rows | Fields |
| --- | ---: | --- |
| machine.tsv | 88 | State, command, operands and destinations |
| rules.tsv | 49,906 | Kind, source, target and two frame bits |
| onsite.tsv | 4 | Operation, guard and local target |

### Literal rules

Each space-separated block in `rules.tsv` is literal. For each row use a bidirectional exchange of that pair of blocks at every translate, acting as identity off the pair. Distinct rows are separate selectable gates. The work direction is from source to target. No rule is enabled by a missing neighbour. Only the terminal has a potentially nonzero frame. Apply Z to the power of the first bit times X to the power of the second bit on the anchor, with X acting first. Use the adjoint in reverse.

| Tokens | Meaning |
| --- | --- |
| Z, A, W | Packed home, open home, working anchor |
| . and E | Ordinary and reserve vacancies |
| R00, R01, R10, R11 | Ordered two-bit references |
| C+, C-, P+, P-, D | Incidental credits, programmed credits, delimiter |
| [ | Outer bracket |
| _, 0, 1, # | Unflagged blank, binary letters, program marker |
| Fo, Fh, Fx, Fz | Online, finite halt and the two output axes |
| q@a | A head in state q on unheaded cell a, with its flag if present |

All 681 states occur with all eight possible cell symbols, including combinations with no instruction. The 5,471 symbols include 5,468 non-anchors. The table has 32,787 slides and reference swaps, 16 incidental pushes, one packing exchange and 17,102 work moves. A kind such as `read-` gives the movement of the cut. The source and target already contain both the reference value and the required stack suffix.

`lift.py` supplies the parameter-dependent microscopic expansion. Fix ell at least four, a equal to 2^(2 ell + 3), q equal to 2a and 2a^3 q^2 labels per site. Index the labels in sorted symbol order, then lexicographic order of colour if present, B letters and copy number. Pad only the ordinary vacancy to 2,725 entries among 8,192. For a row of width n the 2n free colour digits are the ordered anchor colours followed by the ordered B letters. Repartition B on both sides. For every pair of copy tuples exchange those individual microscopic blocks. Match anchor slots in order and match the remaining data slots in order. The four on-site families are all same-label copy transpositions, X and Z on unused data, and Z on each classical matter bit.

The iterators `Lift(ell).expand(row)` for each exchange and `Lift(ell).tests()` for the on-site table specify the full list lazily. The number of microscopic choices grows with ell. None occurs in a logical guard. The standalone test checks multiplicities for ell from 4 through 11 and the data permutation of every row. The divisibility argument in the paper covers every allowed ell.

### Interpreter and inputs

An instruction begins on the flag. The columns P, Q, J, X, Y, T run outwards at stride six starting at distances 1 through 6. In each column the bottom is nearest the flag. Unused cells are blank. In head names, `.oK` and `.iK` count remaining outward or inward steps. The prefix `ret.` returns to the flag. The final sweep turns at the bracket and cleanup erases one cell at a time. The `dead` state has no forward command.

| Command | Operands in order |
| --- | --- |
| push | Column, symbol, next state |
| pop | Column, destinations for empty, 0, 1, # |
| read | Direction, destinations for 00, 01, 10, 11 |
| test | Destinations for D, P+, P- |
| mode | Destinations for Fo, Fh, Fx, Fz |
| finish | Frame for the sweep, shrink and terminal |
| stop | No operands |

Use `[ load@Fo W D` for the online entry. For finite inputs use `[ ... seek@Fh W D`, with Fx or Fz in place of Fh for a bit output. The dots here denote tape cells. Put the program on P top first, leaving all other columns empty. Encode a record by #, three binary opcode bits most significant first, then two targets a and b as a ones followed by zero, then b ones followed by zero. Online input supplies program characters 0, 1, # in pairs 00, 01, 10, ends the load with 11 and continues with the program input. Use the first bit of each successive right reference. The count is the number of load bits including the terminator plus the number of fetched records including halt.

| Opcode | Action |
| --- | --- |
| 0, 1 | Push the bit on X and go to a |
| 2, 3 | Push 0, 1 respectively on Y and go to a |
| 4, 5 | Pop X or Y respectively, taking empty as zero. Go to a on zero and b on one |
| 6 | Read one online bit with the same branch convention. Block in a finite mode |
| 7 | Halt with the bits of X top first. The finite bit modes use just the top with empty treated as zero |

For example, the single record `#11100` halts immediately. In Fh the frame is the nearest left pair. In Fo this record and its terminator cost fourteen input bits, so the frame is the fifteenth left pair.

### What is exhausted

* `guards.py` follows all factor cuts in both directions on the exact table, compares signed counts and ordinals, checks the complete exchange relation and each positive command domain, and intersects all 45,876 pairs of guards sharing a headed symbol. The counts of runs including exterior placements are 299,622 for the joint factor, 201,264 for the address alone and 299,460 for work or home alone.
* `windows.js` separately interprets the 88 instructions on 5,448 headed symbols, including blocked combinations. It reconstructs all exchanges and uses whole-word regular expressions on 6,585 clipped-window completions of 65 oriented shapes, with 270 nonempty intersections. Reference values and head states are identified only for this structural calculation. They are literal in the instruction and exchange comparison.
* The maximum width is five. Unmentioned sites in a guard can carry any symbol. For two possible forward firings the intersection test covers every assignment to the union of their windows. Erasing layout enlarges this comparison to arbitrary intervening gaps. For one firing, a clipped protected factor can be continued only according to its cut states. The exterior loops have no restrictions. This includes arbitrary malformed garbage. Lemma 5.1 explains the passage from local windows to protected words of all lengths.
* `paths.py` compares a direct record interpreter with 14 concrete terminating paths through the full table, with 686 scheduled crossings and 1,758,232 block applications. Slides from an ordinary vacancy bank are abbreviated after testing their complete domain. The calculation checks each ordered cut, the output at halt, the clock, the final frame and the return of the layout. These are examples. Lemma 5.3 supplies the induction for arbitrary finite computations.

## Other finite comparisons

Use a writable copy of this directory with Python 3.13 and assertions enabled. All Python code uses the standard library. The compiled graph comparison also needs g++ with C++17, unsigned 128-bit integer support and a little-endian target. It builds a temporary executable in this directory and removes it. On Windows use a compiler with static linking support.

Run each command from this directory. The following sequence compares the crossed circuit, the open reference chain and the two control geometries. It also exercises bounded examples of the ordered lists, address rules and signed readers.

```text
python -I -B qubits.py
python -I -B coherent.py
python -I -B crossings.py
python -I -B periodic.py
python -I -B line_sums.py
python -I -B resolvent.py
python -I -B pair_check.py
python -I -B check_compiler.py
python -I -B check_graph.py
python -I -B audit_results.py
python -I -B compiler_check.py
python -I -B audit.py
```

The outputs of the first nine commands are needed for `audit_results.py`. It checks six calculations against reference data and tests the graph, controls and pair entries, ending in `OK`. The last two commands print the depth comparisons and `PASS`, respectively. Keep all programs together. The graph program uses the reference excursion results in `expected`. It does its own enumeration and reflected-path calculation.

## Additional enumerations

Run these sequentially. Some complete sweeps take hours.

```text
python -I -B collisions.py
python -I -B rings.py
python -I -B alignment.py
python -I -B routing.py
python -I -B symbols.py
python -I -B replay.py
python -I -B transverse.py
python -I -B excursions.py
```

The replay command is equivalent to these four individual commands in order.

```text
python -I -B addresses.py
python -I -B signs.py
python -I -B joint.py
python -I -B overlap.py
```

## Interpreting the results

For the twenty programs that save results, compare the file ending in `.run.json` with its counterpart in `expected`, ignoring elapsed times. Run through successful completion before comparing. Some programs save partial results after each size.

| Programs | Finite comparison |
| --- | --- |
| qubits, coherent | Matrix conjugation, Walsh characters, partial trace, commutation equations and transported blocks. The zero exchange setting has twice the fixed dimension of the six nonzero settings. |
| crossings, pair_check | An eight-qubit twirl and a separate 5 by 5 model for dates 0 through 3. The latter checks all sixteen pair entries for each of three inputs. |
| periodic, rings | Short marginals, winding by vacancy slides and a binomial check of the difference between actual and periodic returns. The ring calculation concerns occupancy and ordinals only. |
| resolvent | Dense elimination and a rank-one resolvent formula through dimension 16. Omitting the term for bad spectral support fails. |
| transverse, check_compiler | Exhaustion of sixteen selected bits at depths 2, 5 and 11 on fixed backgrounds, and separate samples including the supports of the two inner commutators. |
| symbols, collisions, compiler_check | Formal unitary words and signed tests for longitudinal controls. The one-commutator calculation includes a counterexample. |
| alignment, routing | Open-chain slides and rank counts, then restoration for 9,765,625 choices of the ten surrounding symbols. |
| addresses, signs | Capped components for guarded stacks and a finite signed program with a looping branch. |
| joint, overlap | Two readers using one ordered list. Factoring out vacancy placements permits simultaneous starts in all 48 tested components at each of lengths 14 through 16. |
| excursions, check_graph | Open words, initial height zero, unrestricted end height. At length 17 the 129,140,163 words have 262,143 components and 918,330,048 directed moves. The nineteen histograms per component concern single positions and the two mark sets (0,8,16) and (7,8), numbered from zero. |
| line_sums | Joint projection versus contraction over relative shifts in two finite ordered-slot models, through 33,480,783 marked orbits at period seven. |

Times and decimal displays are approximate. The comparisons use integers, fractions, or exactly representable small Gaussian integers. These other comparisons use reduced rules and finite graphs. Their scope is separate from the complete local guard calculation above.
