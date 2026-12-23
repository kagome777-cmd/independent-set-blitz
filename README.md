# Independent Set Blitz — fast exact solver

Pure-Python (standard library only) exact maximum independent set solver
for the make.fun bounty "Independent Set Blitz: Fastest Exact Graph Solver".

## Method

- Reads the batch file from the input directory and writes one answer per
  line to the matching output file (file I/O, as the graders use it).
- Per graph: split into connected components and solve each separately.
- Bipartite components: exact via maximum matching (Konig's theorem).
- Other components: Tomita-style bitset branch and bound for maximum
  clique on the complement graph, with a greedy colouring bound.
- Deterministic output; no network, no third-party code.

## Run

    python3 -P -s main.py

The grader sets MAKEFUN_INPUT_DIR and MAKEFUN_OUTPUT_DIR; without them
the program falls back to stdin/stdout for local testing.
