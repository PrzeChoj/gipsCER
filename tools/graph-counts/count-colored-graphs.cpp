// Enumerate colored simple graphs up to vertex permutation for p <= 6.
// A coloring is a partition of vertices and a separate partition of present
// edges. Both sets of color names are immaterial. See the accompanying README.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {
constexpr int max_vertices = 6;
constexpr int max_edges = max_vertices * (max_vertices - 1) / 2;
constexpr int max_colors = max_vertices + max_edges;
using Mask = unsigned int;
using Count = std::int64_t;

Mask bit(int i) { return 1u << i; }
int first_index(Mask set) { // Called only for nonempty sets.
    int i = 0;
    while ((set & 1u) == 0) { set >>= 1; ++i; }
    return i;
}
int size_of(Mask set) {
    int count = 0;
    for (; set; set &= set - 1) ++count;
    return count;
}
// Iterate over set bits in increasing index order.
struct Indices {
    Mask set;
    Indices begin() const { return *this; }
    Indices end() const { return {0}; }
    bool operator!=(Indices other) const { return set != other.set; }
    int operator*() const { return first_index(set); }
    void operator++() { set &= set - 1; }
};

struct Pair { int u, v; };
struct Permutation { std::array<int, max_edges> edge_image{}; };
struct VertexPartition {
    std::vector<Mask> blocks;
    std::array<int, max_vertices> color{};
    Mask same_color_pairs = 0; // Canonical key for an unordered partition.
    std::vector<bool> possible_edge_class;
};
struct FamilyCount { Count classes = 0, labeled = 0; };
struct Counts { FamilyCount all, cpeo, cer, symcer; };

Mask image(Mask edges, const Permutation& permutation) {
    Mask result = 0;
    for (int e : Indices{edges}) result |= bit(permutation.edge_image[e]);
    return result;
}

class GraphCounter {
public:
    explicit GraphCounter(int p) : vertices(bit(p) - 1) {
        std::array<std::array<int, max_vertices>, max_vertices> index{};
        for (int u : Indices{vertices}) for (int v = u + 1; v < p; ++v) {
            int e = static_cast<int>(edges.size());
            index[u][v] = index[v][u] = e;
            edges.push_back({u, v});
            incident[u] |= bit(e);
            incident[v] |= bit(e);
        }
        all_edges = bit(static_cast<int>(edges.size())) - 1;
        for (Mask block = 0; block <= vertices; ++block) {
            for (int e : Indices{all_edges}) {
                auto [u, v] = edges[e];
                Mask ends = (bit(u) | bit(v)) & block;
                if (ends == (bit(u) | bit(v))) internal[block] |= bit(e);
                else if (ends) crossing[block] |= bit(e);
            }
        }
        std::vector<int> order(p);
        std::iota(order.begin(), order.end(), 0);
        do {
            Permutation permutation;
            for (int e : Indices{all_edges}) {
                auto [u, v] = edges[e];
                permutation.edge_image[e] = index[order[u]][order[v]];
            }
            permutations.push_back(permutation); // The identity is first.
        } while (std::next_permutation(order.begin(), order.end()));
        make_vertex_partitions({}, 0, p);
    }

    Counts run() {
        // First quotient the skeleton, then its vertex partitions. The remaining
        // group H fixes both objects, but may permute entire color classes.
        std::vector<bool> seen_graph(all_edges + 1);
        for (Mask graph = 0; graph <= all_edges; ++graph) {
            if (seen_graph[graph]) continue;
            std::vector<int> automorphisms;
            for (int i = 0; i < static_cast<int>(permutations.size()); ++i) {
                Mask other = image(graph, permutations[i]);
                seen_graph[other] = true;
                if (other == graph) automorphisms.push_back(i);
            }
            set_skeleton(graph);
            std::vector<bool> seen_partition(all_edges + 1);
            for (const auto& partition : partitions) {
                if (seen_partition[partition.same_color_pairs]) continue;
                stabilizer.clear();
                for (int i : automorphisms) {
                    Mask other = image(partition.same_color_pairs, permutations[i]);
                    seen_partition[other] = true;
                    if (other == partition.same_color_pairs) stabilizer.push_back(i);
                }
                current = &partition;
                FamilyCount weight = count_edge_partition_orbits();
                counts.all.classes += weight.classes;
                counts.all.labeled += weight.labeled;
                if (!admits_cpeo()) continue;
                counts.cpeo.classes += weight.classes;
                counts.cpeo.labeled += weight.labeled;
                for (auto& list : edge_choices) list.clear();
                for (Mask s = graph; s; s = (s - 1) & graph) {
                    if (partition.possible_edge_class[s]) edge_choices[first_index(s)].push_back(s);
                }
                enumerate_edge_partitions(graph, 0);
            }
        }
        return counts;
    }

private:
    const Mask vertices;
    Mask all_edges = 0, skeleton = 0;
    std::vector<Pair> edges;
    std::array<Mask, max_vertices> incident{};
    std::array<Mask, 1 << max_vertices> internal{}, crossing{}, simplicial{};
    std::vector<Permutation> permutations;
    std::vector<VertexPartition> partitions;
    std::map<std::vector<int>, Count> fixed_cache;
    const VertexPartition* current = nullptr;
    std::vector<int> stabilizer;
    std::array<std::vector<Mask>, max_edges> edge_choices;
    std::array<int, max_edges> edge_color{};
    std::array<std::array<int, max_vertices>, max_vertices> matrix{};
    std::array<std::vector<Pair>, max_colors> relations;
    std::array<int, 1 << max_vertices> order_cache{};
    Counts counts;

    bool constant_degree(Mask edge_class, Mask block) const {
        int degree = size_of(edge_class & incident[first_index(block)]);
        for (int v : Indices{block}) if (size_of(edge_class & incident[v]) != degree) return false;
        return true;
    }
    bool possible_edge_class(const VertexPartition& part, Mask s) const {
        auto [u, v] = edges[first_index(s)];
        Mask a = part.blocks[part.color[u]], b = part.blocks[part.color[v]];
        // Under (M1), an internal color is confined to one diagonal block.
        // Every vertex there must have the same degree in that edge color.
        if (a == b) return !(s & ~internal[a]) && constant_degree(s, a);
        // Every edge of an external color has its earlier endpoint in the
        // same class. The loop part of (M1) forces equal color degrees on
        // each later class. Try both possible earlier classes as a filter.
        for (Mask earlier : {a, b}) {
            if (s & ~crossing[earlier]) continue;
            bool regular = std::all_of(part.blocks.begin(), part.blocks.end(), [&](Mask block) {
                return block == earlier || constant_degree(s, block);
            });
            if (regular) return true;
        }
        return false;
    }
    void make_vertex_partitions(VertexPartition part, int v, int p) {
        if (v == p) {
            for (Mask block : part.blocks) part.same_color_pairs |= internal[block];
            part.possible_edge_class.resize(all_edges + 1);
            for (Mask s = 1; s <= all_edges; ++s) part.possible_edge_class[s] = possible_edge_class(part, s);
            partitions.push_back(std::move(part));
            return;
        }
        // Put v in an existing block, or start one new block. Thus each
        // partition is generated once, ordered by first occurrence of colors.
        for (int j = 0; j <= static_cast<int>(part.blocks.size()); ++j) {
            VertexPartition next = part;
            if (j == static_cast<int>(next.blocks.size())) next.blocks.push_back(0);
            next.blocks[j] |= bit(v);
            next.color[v] = j;
            make_vertex_partitions(std::move(next), v + 1, p);
        }
    }
    void set_skeleton(Mask graph) {
        skeleton = graph;
        matrix = {};
        std::array<Mask, max_vertices> neighbors{};
        for (int e : Indices{graph}) {
            auto [u, v] = edges[e];
            neighbors[u] |= bit(v);
            neighbors[v] |= bit(u);
        }
        for (Mask rem = 0; rem <= vertices; ++rem) {
            simplicial[rem] = 0;
            for (int v : Indices{rem}) {
                if (!(internal[neighbors[v] & rem] & ~graph)) simplicial[rem] |= bit(v);
            }
        }
    }
    bool admits_cpeo() const {
        // Removing a simplicial class preserves simpliciality of all other
        // eligible classes. Greedy elimination decides existence of a CPEO.
        Mask rem = vertices;
        while (rem) {
            Mask eligible = 0;
            for (Mask block : current->blocks)
                if ((block & simplicial[rem]) == block) eligible |= block;
            if (!eligible) return false;
            rem ^= eligible;
        }
        return true;
    }

    Count fixed_partitions(std::vector<int> lengths) {
        // Count set partitions invariant under a permutation of this cycle
        // type. The distinguished first cycle meets an orbit of d blocks,
        // where d divides its length. Each other cycle joining that orbit
        // must have length divisible by d and has d possible relative phases.
        if (lengths.empty()) return 1;
        std::sort(lengths.begin(), lengths.end());
        auto found = fixed_cache.find(lengths);
        if (found != fixed_cache.end()) return found->second;
        Count total = 0;
        for (int d = 1; d <= lengths[0]; ++d) {
            if (lengths[0] % d) continue;
            Mask eligible = 0;
            for (int i = 1; i < static_cast<int>(lengths.size()); ++i)
                if (lengths[i] % d == 0) eligible |= bit(i);
            for (Mask join = eligible;; join = (join - 1) & eligible) {
                Count phases = 1;
                std::vector<int> rest;
                for (int i = 1; i < static_cast<int>(lengths.size()); ++i) {
                    if (join & bit(i)) phases *= d;
                    else rest.push_back(lengths[i]);
                }
                total += phases * fixed_partitions(std::move(rest));
                if (!join) break;
            }
        }
        fixed_cache[lengths] = total;
        return total;
    }
    FamilyCount count_edge_partition_orbits() {
        Count sum = 0, identity_count = 0;
        for (int i : stabilizer) {
            Mask rem = skeleton;
            std::vector<int> lengths;
            while (rem) {
                int e = first_index(rem), length = 0;
                do {
                    rem ^= bit(e);
                    ++length;
                    e = permutations[i].edge_image[e];
                } while (rem & bit(e));
                lengths.push_back(length);
            }
            Count fixed = fixed_partitions(std::move(lengths));
            sum += fixed;
            if (i == 0) identity_count = fixed;
        }
        Count group_size = static_cast<Count>(stabilizer.size());
        if (sum % group_size) throw std::logic_error("nonintegral Burnside count");
        // Burnside's lemma on edge partitions, and orbit-stabilizer on the
        // pair (skeleton, vertex partition) for the labeled count.
        return {sum / group_size, identity_count * (static_cast<Count>(permutations.size()) / group_size)};
    }
    void enumerate_edge_partitions(Mask rem, int next_color) {
        if (!rem) { classify_coloring(); return; }
        // The block containing the least remaining edge is always chosen
        // next; this generates a unique normalized edge-color sequence.
        int first = first_index(rem);
        for (Mask block : edge_choices[first]) {
            if (block & ~rem) continue;
            for (int e : Indices{block}) edge_color[e] = next_color;
            enumerate_edge_partitions(rem ^ block, next_color + 1);
        }
    }
    int canonical_stabilizer_size() const {
        // Reject nonminimal representatives. Colors of the permuted edge
        // sequence must be renamed in first-occurrence order before comparison.
        int size = 0;
        for (int i : stabilizer) {
            std::array<int, max_edges> renamed{};
            int next = 0, comparison = 0;
            for (int e : Indices{skeleton}) {
                int old = edge_color[permutations[i].edge_image[e]];
                if (!renamed[old]) renamed[old] = ++next;
                comparison = renamed[old] - (1 + edge_color[e]);
                if (comparison < 0) return 0;
                if (comparison > 0) break;
            }
            if (!comparison) ++size;
        }
        return size;
    }

    using Signature = std::array<int, max_vertices>;
    Signature paths(Pair ends, Mask middle, bool directed) const {
        Signature signature{};
        int used = 0;
        for (int k : Indices{middle}) {
            int a = matrix[ends.u][k], b = matrix[k][ends.v];
            if (!a || !b) continue;
            if (!directed && a > b) std::swap(a, b);
            signature[used++] = a * (max_colors + 1) + b;
        }
        std::sort(signature.begin(), signature.begin() + used);
        return signature;
    }
    bool regular_step(Mask rem, Mask block) const {
        Mask prefix = vertices ^ (rem ^ block); // Previously removed classes plus this one.
        for (const auto& positions : relations) {
            if (positions.size() < 2) continue;
            // All positions in a color class have the same earlier endpoint
            // class under (M1); they must therefore be decided at one step.
            std::size_t due = 0;
            for (auto [u, v] : positions) {
                Mask ends = bit(u) | bit(v);
                if ((ends & rem) == ends && (ends & block)) ++due;
            }
            if (!due) continue;
            if (due != positions.size()) return false;
            Signature first = paths(positions.front(), prefix, false);
            for (std::size_t i = 1; i < positions.size(); ++i)
                if (paths(positions[i], prefix, false) != first) return false;
        }
        return true;
    }
    bool admits_cer_order(Mask rem) {
        if (!rem) return true;
        if (order_cache[rem] >= 0) return order_cache[rem] == 1;
        for (Mask block : current->blocks) {
            if ((simplicial[rem] & block) != block) continue;
            if (regular_step(rem, block) && admits_cer_order(rem ^ block)) {
                order_cache[rem] = 1;
                return true;
            }
        }
        order_cache[rem] = 0;
        return false;
    }
    bool satisfies_m2() const {
        // Under (M1), colors appearing inside a diagonal block never leave
        // it. Thus the two directed counts in (M2) need only this block and
        // do not depend on which successful elimination order was selected.
        for (Mask block : current->blocks) for (int u : Indices{block}) {
            for (int v : Indices{block & (bit(u) - 1)}) {
                if (paths({u, v}, block, true) != paths({v, u}, block, true)) return false;
            }
        }
        return true;
    }
    void classify_coloring() {
        int stabilizer_size = canonical_stabilizer_size();
        if (!stabilizer_size) return;
        int vertex_colors = static_cast<int>(current->blocks.size());
        for (auto& positions : relations) positions.clear();
        auto add_position = [&](Pair ends, int color) {
            relations[color].push_back(ends);
            matrix[ends.u][ends.v] = matrix[ends.v][ends.u] = color + 1; // Zero denotes a nonedge.
        };
        for (int u : Indices{vertices}) add_position({u, u}, current->color[u]);
        for (int e : Indices{skeleton}) add_position(edges[e], vertex_colors + edge_color[e]);
        order_cache.fill(-1);
        if (!admits_cer_order(vertices)) return;
        Count orbit = static_cast<Count>(permutations.size()) / stabilizer_size;
        ++counts.cer.classes;
        counts.cer.labeled += orbit;
        if (satisfies_m2()) {
            ++counts.symcer.classes;
            counts.symcer.labeled += orbit;
        }
    }
};
} // namespace

int main(int argc, char** argv) {
    int maximum = max_vertices;
    if (argc > 1) {
        if (argc != 2 || argv[1][0] < '1' || argv[1][0] > '6' || argv[1][1] != '\0') {
            std::cerr << "Usage: count-colored-graphs [1..6]\n";
            return 1;
        }
        maximum = argv[1][0] - '0';
    }
    std::cout << "p,all,cpeo,cer,symcer,labeled_all,labeled_cpeo,labeled_cer,labeled_symcer\n";
    for (int p = 1; p <= maximum; ++p) {
        Counts n = GraphCounter(p).run();
        std::cout << p << ',' << n.all.classes << ',' << n.cpeo.classes << ','
                  << n.cer.classes << ',' << n.symcer.classes << ',' << n.all.labeled << ','
                  << n.cpeo.labeled << ',' << n.cer.labeled << ',' << n.symcer.labeled << '\n';
    }
}
