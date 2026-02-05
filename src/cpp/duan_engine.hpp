#ifndef DUAN_ENGINE_HPP
#define DUAN_ENGINE_HPP

#include <vector>
#include <limits>
#include <chrono>
#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <queue>
#include <string>
#include <stdexcept>

// ============================================================================
// RADIX HEAP IMPLEMENTATION (for integer weights)
// ============================================================================
template<typename WeightType>
class RadixHeap {
private:
    static constexpr int NUM_BUCKETS = 64;
    std::vector<std::vector<std::pair<WeightType, int>>> buckets;
    WeightType min_value;
    size_t heap_size;

public:
    RadixHeap() : buckets(NUM_BUCKETS), min_value(0), heap_size(0) {}

    void push(WeightType key, int value) {
        if (heap_size == 0) {
            min_value = key;
        }
        
        int bucket_idx = 0;
        if (key > min_value) {
            WeightType diff = key - min_value;
            bucket_idx = std::min(NUM_BUCKETS - 1, 
                                 64 - __builtin_clzll(static_cast<unsigned long long>(diff)));
        }
        
        buckets[bucket_idx].push_back({key, value});
        heap_size++;
    }

    std::pair<WeightType, int> pop() {
        if (empty()) {
            throw std::runtime_error("Heap is empty");
        }

        // Find first non-empty bucket
        int bucket_idx = 0;
        while (bucket_idx < NUM_BUCKETS && buckets[bucket_idx].empty()) {
            bucket_idx++;
        }

        // If bucket 0, just pop
        if (bucket_idx == 0) {
            auto result = buckets[0].back();
            buckets[0].pop_back();
            heap_size--;
            return result;
        }

        // Redistribute bucket
        WeightType new_min = std::numeric_limits<WeightType>::max();
        for (auto& p : buckets[bucket_idx]) {
            new_min = std::min(new_min, p.first);
        }

        std::vector<std::pair<WeightType, int>> temp = std::move(buckets[bucket_idx]);
        min_value = new_min;

        for (auto& p : temp) {
            push(p.first, p.second);
        }

        return pop();
    }

    bool empty() const {
        return heap_size == 0;
    }

    size_t size() const {
        return heap_size;
    }
};

// ============================================================================
// GRAPH STRUCTURE
// ============================================================================
template<typename WeightType = long long>
struct Edge {
    int to;
    WeightType weight;
    
    Edge(int t, WeightType w) : to(t), weight(w) {}
};

template<typename WeightType = long long>
struct Graph {
    int n_vertices;
    std::vector<std::vector<Edge<WeightType>>> adj;
    std::unordered_map<std::string, int> name_to_id;
    std::vector<std::string> id_to_name;

    explicit Graph(int n = 0) : n_vertices(n), adj(n) {}

    void add_edge(int from, int to, WeightType weight) {
        adj[from].push_back(Edge<WeightType>(to, weight));
    }

    void reserve_nodes(int n) {
        n_vertices = n;
        adj.resize(n);
        id_to_name.resize(n);
    }
};

// ============================================================================
// SEARCH METRICS
// ============================================================================
struct SearchMetrics {
    std::string algorithm_name;
    double runtime_ms;
    double path_cost;
    size_t nodes_expanded;
    size_t relaxations;
    std::vector<int> path_ids;

    SearchMetrics() : runtime_ms(0), path_cost(-1), 
                     nodes_expanded(0), relaxations(0) {}
};

// ============================================================================
// SHORTEST PATH ENGINE (Duan 2025)
// ============================================================================
template<typename WeightType = long long>
class ShortestPathEngine {
private:
    const Graph<WeightType>& graph;
    const WeightType INF = std::numeric_limits<WeightType>::max();

    // Token-based sets (O(1), no clears)
    std::vector<int> visited_token;
    std::vector<int> source_token;
    std::vector<int> source_root;
    int current_token = 1;
    int current_source_token = 1;

public:
    explicit ShortestPathEngine(const Graph<WeightType>& g)
        : graph(g),
          visited_token(g.n_vertices, 0),
          source_token(g.n_vertices, 0),
          source_root(g.n_vertices, -1) {}

    // ========================================================================
    // SINGLE SOURCE SHORTEST PATH (Main Entry Point)
    // ========================================================================
    std::vector<WeightType> compute_sssp(int source) {
        static_assert(std::is_integral_v<WeightType>,
            "Duan 2025 requires integer weights");

        int n = graph.n_vertices;
        int k = std::max(2, (int)std::cbrt(n));
        int t = std::max(2, (int)std::pow(n, 2.0 / 3.0));
        int levels = std::ceil(std::log2(n) / std::log2(t));

        std::vector<WeightType> dist(n, INF);
        std::vector<int> parent(n, -1);
        std::vector<bool> complete(n, false);

        dist[source] = 0;

        SearchMetrics dummy_metrics;
        bmssp_recursive({source}, INF, dist, parent, complete,
                        dummy_metrics, k, t, levels);

        return dist;
    }

    // ========================================================================
    // SINGLE SOURCE-TARGET SHORTEST PATH
    // ========================================================================
    SearchMetrics duan2025(int source, int target) {
        static_assert(std::is_integral_v<WeightType>,
            "Duan 2025 requires integer weights");

        SearchMetrics metrics;
        metrics.algorithm_name = "Duan-2025-BMSSP";

        auto start = std::chrono::high_resolution_clock::now();

        int n = graph.n_vertices;
        int k = std::max(2, (int)std::cbrt(n));
        int t = std::max(2, (int)std::pow(n, 2.0 / 3.0));
        int levels = std::ceil(std::log2(n) / std::log2(t));

        std::vector<WeightType> dist(n, INF);
        std::vector<int> parent(n, -1);
        std::vector<bool> complete(n, false);

        dist[source] = 0;

        bmssp_recursive({source}, INF, dist, parent, complete,
                        metrics, k, t, levels);

        if (dist[target] != INF) {
            metrics.path_cost = (double)dist[target];
            for (int v = target; v != -1; v = parent[v])
                metrics.path_ids.push_back(v);
            std::reverse(metrics.path_ids.begin(),
                         metrics.path_ids.end());
        }

        auto end = std::chrono::high_resolution_clock::now();
        metrics.runtime_ms =
            std::chrono::duration<double, std::milli>(end - start).count();

        return metrics;
    }

private:
    // ========================================================================
    // BMSSP RECURSION (Core Algorithm)
    // ========================================================================
    void bmssp_recursive(const std::vector<int>& S,
                         WeightType B,
                         std::vector<WeightType>& dist,
                         std::vector<int>& parent,
                         std::vector<bool>& complete,
                         SearchMetrics& metrics,
                         int k, int t, int level) {
        if (S.empty()) return;

        if (level <= 0) {
            bmssp_base_case(S, B, dist, parent, complete, metrics, k);
            return;
        }

        auto [pivots, W] =
            find_pivots(S, B, dist, parent, complete, metrics, k);

        size_t limit = (size_t)k * (1ULL << level);
        if (W.size() > limit) {
            for (int v : W)
                if (dist[v] < B) complete[v] = true;
            return;
        }

        for (int p : pivots)
            bmssp_recursive({p}, B, dist, parent,
                            complete, metrics, k, t, level - 1);

        for (int v : W)
            if (dist[v] < B) complete[v] = true;
    }

    // ========================================================================
    // BASE CASE (Radix Heap Dijkstra)
    // ========================================================================
    void bmssp_base_case(const std::vector<int>& S,
                         WeightType B,
                         std::vector<WeightType>& dist,
                         std::vector<int>& parent,
                         std::vector<bool>& complete,
                         SearchMetrics& metrics,
                         int k) {
        RadixHeap<WeightType> pq;

        for (int s : S)
            if (dist[s] < B) pq.push(dist[s], s);

        int extracted = 0;

        while (!pq.empty() && extracted <= k) {
            auto [d, u] = pq.pop();
            if (d > dist[u] || complete[u] || d >= B) continue;

            complete[u] = true;
            extracted++;
            metrics.nodes_expanded++;

            for (auto& e : graph.adj[u]) {
                metrics.relaxations++;
                WeightType nd = d + e.weight;
                if (nd < dist[e.to] && nd < B) {
                    dist[e.to] = nd;
                    parent[e.to] = u;
                    pq.push(nd, e.to);
                }
            }
        }
    }

    // ========================================================================
    // FIND PIVOTS (O(|W|) pivot detection)
    // ========================================================================
    std::pair<std::vector<int>, std::vector<int>>
    find_pivots(const std::vector<int>& S,
                WeightType B,
                std::vector<WeightType>& dist,
                std::vector<int>& parent,
                std::vector<bool>&,
                SearchMetrics& metrics,
                int k) {

        std::vector<int> W;
        W.reserve(S.size() * k);

        current_token++;
        current_source_token++;

        std::vector<int> layer = S;

        for (int s : S) {
            visited_token[s] = current_token;
            source_token[s] = current_source_token;
            source_root[s] = s;
            W.push_back(s);
        }

        for (int iter = 0; iter < k && !layer.empty(); iter++) {
            std::vector<int> next;

            for (int u : layer) {
                for (auto& e : graph.adj[u]) {
                    metrics.relaxations++;
                    WeightType nd = dist[u] + e.weight;

                    if (nd < dist[e.to] && nd < B) {
                        dist[e.to] = nd;
                        parent[e.to] = u;

                        source_root[e.to] = source_root[u];
                        source_token[e.to] = current_source_token;

                        if (visited_token[e.to] != current_token) {
                            visited_token[e.to] = current_token;
                            W.push_back(e.to);
                            next.push_back(e.to);
                        } else {
                            next.push_back(e.to);
                        }
                    }
                }
            }

            layer = std::move(next);
            if (W.size() > (size_t)(k * S.size()))
                return {S, W};
        }

        // Pivot detection: O(|W|)
        std::unordered_map<int, int> count;
        for (int v : W) {
            if (source_token[v] == current_source_token)
                count[source_root[v]]++;
        }

        std::vector<int> pivots;
        for (auto& [r, c] : count)
            if (c >= k) pivots.push_back(r);

        return {pivots, W};
    }
};

// ============================================================================
// BETWEENNESS CENTRALITY CALCULATOR
// ============================================================================
template<typename WeightType = long long>
class CentralityCalculator {
private:
    const Graph<WeightType>& graph;
    ShortestPathEngine<WeightType> engine;

public:
    explicit CentralityCalculator(const Graph<WeightType>& g)
        : graph(g), engine(g) {}

    // Calculate betweenness centrality for all nodes
    std::vector<double> compute_betweenness() {
        int n = graph.n_vertices;
        std::vector<double> betweenness(n, 0.0);

        // For each source node
        for (int s = 0; s < n; s++) {
            std::vector<WeightType> dist = engine.compute_sssp(s);
            
            // FIXED: Use double for sigma to prevent integer overflow
            std::vector<double> sigma(n, 0.0);
            std::vector<std::vector<int>> pred(n);
            sigma[s] = 1.0;

            // Build predecessor lists
            for (int u = 0; u < n; u++) {
                if (dist[u] == std::numeric_limits<WeightType>::max()) continue;
                
                for (auto& e : graph.adj[u]) {
                    if (dist[e.to] == dist[u] + e.weight) {
                        pred[e.to].push_back(u);
                        sigma[e.to] += sigma[u];
                    }
                }
            }

            // Accumulate betweenness
            std::vector<double> delta(n, 0.0);
            std::vector<int> stack;
            for (int v = 0; v < n; v++) {
                if (dist[v] != std::numeric_limits<WeightType>::max() && v != s) {
                    stack.push_back(v);
                }
            }

            std::sort(stack.begin(), stack.end(), 
                     [&dist](int a, int b) { return dist[a] > dist[b]; });

            for (int w : stack) {
                // FIXED: Check for zero division
                if (sigma[w] == 0.0) continue; 
                
                for (int v : pred[w]) {
                    delta[v] += (sigma[v] / sigma[w]) * (1.0 + delta[w]);
                }
                if (w != s) {
                    betweenness[w] += delta[w];
                }
            }
        }

        // Normalize
        if (n > 2) {
            double norm = 2.0 / ((double)(n - 1) * (n - 2));
            for (int i = 0; i < n; i++) {
                betweenness[i] *= norm;
            }
        }

        return betweenness;
    }

    // Simple degree-based eigenvector centrality approximation
    std::vector<double> compute_eigenvector_simple() {
        int n = graph.n_vertices;
        std::vector<double> centrality(n, 1.0);
        
        // Power iteration (simplified)
        for (int iter = 0; iter < 100; iter++) {
            std::vector<double> new_cent(n, 0.0);
            double norm = 0.0;

            for (int u = 0; u < n; u++) {
                for (auto& e : graph.adj[u]) {
                    new_cent[e.to] += centrality[u];
                }
            }

            for (int i = 0; i < n; i++) {
                norm += new_cent[i] * new_cent[i];
            }
            norm = std::sqrt(norm);

            if (norm > 0) {
                for (int i = 0; i < n; i++) {
                    centrality[i] = new_cent[i] / norm;
                }
            }
        }

        return centrality;
    }
};

#endif // DUAN_ENGINE_HPP