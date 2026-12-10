# Counting colored graphs

This standalone C++17 program reproduces the table on slide 13 of the Ciechocinek talk for one through six vertices. It counts simple undirected graphs with a partition of the vertices and a separate partition of the present edges. Two colorings are isomorphic if a vertex permutation preserves adjacency and carries each partition onto the corresponding partition. The names of the colors and the number of valid elimination orders do not affect the count.

## Reproduce the table

Run these commands from the root of the `gipsCER` source checkout with a C++17 compiler.

```sh
cd tools/graph-counts
build_dir=$(mktemp -d)
c++ -std=c++17 -O2 count-colored-graphs.cpp -o "$build_dir/count-colored-graphs"
"$build_dir/count-colored-graphs" > "$build_dir/counts.csv"
diff -u expected.csv "$build_dir/counts.csv"
```

The program writes one CSV row per vertex count. Pass a maximum vertex count from 1 to 6 as its only argument to produce a shorter table. The columns `all`, `cpeo`, `cer`, and `symcer` give the four rows of the slide up to isomorphism. The `labeled_` columns give the same four counts on a fixed vertex set. For six vertices, the difference between CER and symmetric CER is one isomorphism class with 20 distinct labelings.

## How the count works

- Start with one representative of each underlying graph and each vertex partition up to graph automorphisms. For each representative, the remaining vertex permutations form the subgroup that preserves both the graph and its vertex partition.
- For the first two counts, Burnside's lemma gives the number of edge partitions up to this subgroup. The subgroup acts on edge **partitions**, so a permutation may exchange whole color classes. CPEO eligibility depends only on the graph and the vertex partition.
- For the CER counts, (M1) restricts the possible edge color classes. An internal color belongs to a single vertex class and has constant degree there. For a color between vertex classes, all edges must have their earlier endpoint in a common class. Within each later class the vertices must have equal degree in that color. These restrictions prune the search. The program checks (M1) along candidate elimination orders and (M2) on the diagonal blocks. It retains one representative per isomorphism class.
- A representative with `a` vertex permutations preserving the colored graph contributes `p! / a` to the corresponding labeled CER count.

The definitions of CPEO, (M1), and (M2) and the edge color restrictions are in Sections 3 and 8 of [Chojecki, Graczyk, Ishi and Kołodziejek (2026)](https://arxiv.org/abs/2601.16945).
