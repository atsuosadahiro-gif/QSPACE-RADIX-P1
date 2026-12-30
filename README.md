# Reconfiguring sparse threshold covers of partial observations

Atsuo Sadahiro • QSPACE-RADIX P1 • v1.0.0 • 2026-12-30

## Reproduce the paper

Extract the complete archive, change to its directory and run the following command. Use Python 3.10 or newer with assertions enabled, a C++17 compiler available as g++, and an executable temporary directory. No third-party Python modules, network downloads or optimization solvers are needed.

    python audit.py

The last line should be ALL CHECKS PASSED. The program compiles check114.cpp in a temporary directory. It compares computed results with the archived certificates. The script reads the printed masks and the sample cover from main.tex. Run pdflatex twice on main.tex to rebuild the manuscript. The checksums cover every archived file except the manifest itself. To check the original files before rebuilding, run sha256sum -c SHA256SUMS.

## Inputs

The mathematical problem is defined by boundary.csv and Section 3 of main.tex. Bit zero is the first feature. Within each class the indices are zero-based. The numeric prefixes below identify the data used by the programs.

- S102-robust.csv gives 57 targets in columns 1 to 8. S112-cover.csv gives 93 records in the rival column. Only those fields define the raw comparison. Other columns are retained for provenance.
- S111-detail.csv is the full table over all position subsets. The empty string means no positions observed. The audit checks every label from the raw comparison. S111-rules.csv and S112-maximal.csv list the two boundaries before projection.
- S113 checks the five-row obstruction. The 17-positive proof uses the positive IDs of S113-atoms.csv. Negative IDs in conflicts refer to S112-maximal before projection. S113 also checks ancillary restricted rule families.
- S114-groups.csv case T19 and S115-groups.csv case V19 are sufficient for the two main lower bounds. Each row names a subset of positive indices that cannot be assigned together. The additional cases test smaller coefficient caps. V15 rows in S115-weights.csv give the two witnesses used for enumeration.
- S116-vectors.csv lists locally extendible candidates. Candidate IDs are one-based within a layout and row. S116 also checks the support ranges and threshold counts.
- S117 verifies the component counts. In its fourth factor, 43 denotes the sole B candidate. The edges file gives sufficient edges for component computation, not all simultaneous moves.

These are finite data and computational checks. They do not test realizability by infinite records or establish an asymptotic result.

## Second computation

Run the following command from the same directory to recompute the principal integer and graph results from the two lists of masks in the paper.

    python extra/direct.py

This C++17 search fixes the threshold first and visits feasible six-colour assignments without reading the supplied forbidden subsets, candidate lists or computed graph components. The two searches use an integer ceiling of 19 without a support restriction and a ceiling of 20 with a support budget of 63. The five anchors come from the real lower-bound argument. For each surviving assignment, the program enumerates four-bit rows and removes duplicate matrices. Python computes components using disjoint sets over the resulting row catalogues, including the joint first and fourth rows. The modes 0 to 4 are fixed-threshold unit edits and K1 to K4. See extra/expected.txt for the output. Search node counts depend on the implementation. All solution counts refer to normalized row order.

## Citation and licensing

See [CITATION.cff](CITATION.cff) for the software citation. The Python and C++ source files are available under the MIT License. The article, documentation and data are licensed under CC BY 4.0. See [LICENSE.md](LICENSE.md) for details.
