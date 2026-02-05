#include "duan_engine.hpp"
#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>

// ============================================================================
// GRAPH LOADER
// ============================================================================
template<typename WeightType>
class GraphLoader {
public:
    static Graph<WeightType> load_from_file(const std::string& filename) {
        std::ifstream file(filename);
        if (!file.is_open()) {
            throw std::runtime_error("Cannot open file: " + filename);
        }

        std::unordered_map<std::string, int> name_map;
        std::vector<std::tuple<std::string, std::string, WeightType>> edges;
        
        std::string line;
        // Skip header if present
        std::getline(file, line);
        if (line.find("source") == std::string::npos && 
            line.find("Source") == std::string::npos) {
            // Process first line as data
            std::istringstream iss(line);
            std::string source, target;
            WeightType weight;
            if (iss >> source >> target >> weight) {
                edges.push_back({source, target, weight});
                name_map[source] = 0;
                name_map[target] = 0;
            }
        }

        while (std::getline(file, line)) {
            if (line.empty() || line[0] == '#') continue;
            
            std::istringstream iss(line);
            std::string source, target;
            WeightType weight;
            
            if (iss >> source >> target >> weight) {
                edges.push_back({source, target, weight});
                name_map[source] = 0;
                name_map[target] = 0;
            }
        }
        file.close();

        // Assign IDs
        int id = 0;
        for (auto& p : name_map) {
            p.second = id++;
        }

        Graph<WeightType> graph(name_map.size());
        graph.id_to_name.resize(name_map.size());
        
        for (auto& p : name_map) {
            graph.name_to_id[p.first] = p.second;
            graph.id_to_name[p.second] = p.first;
        }

        for (auto& [src, tgt, w] : edges) {
            int src_id = name_map[src];
            int tgt_id = name_map[tgt];
            graph.add_edge(src_id, tgt_id, w);
        }

        std::cout << "Loaded graph: " << graph.n_vertices << " nodes, " 
                  << edges.size() << " edges" << std::endl;

        return graph;
    }
};

// ============================================================================
// DICE ANALYZER
// ============================================================================
template<typename WeightType>
class DiCEAnalyzer {
private:
    Graph<WeightType> graph;
    std::string graph_name;

public:
    DiCEAnalyzer(const Graph<WeightType>& g, const std::string& name)
        : graph(g), graph_name(name) {}

    void compute_all_centralities(const std::string& output_file) {
        std::cout << "\n=== Computing Centralities for " << graph_name << " ===" << std::endl;
        
        CentralityCalculator<WeightType> calc(graph);
        
        std::cout << "Computing betweenness centrality..." << std::endl;
        auto betweenness = calc.compute_betweenness();
        
        std::cout << "Computing eigenvector centrality..." << std::endl;
        auto eigenvector = calc.compute_eigenvector_simple();

        // Write results
        std::ofstream out(output_file);
        out << "gene\tbetweenness\teigenvector\n";
        
        for (int i = 0; i < graph.n_vertices; i++) {
            out << graph.id_to_name[i] << "\t" 
                << std::fixed << std::setprecision(6)
                << betweenness[i] << "\t"
                << eigenvector[i] << "\n";
        }
        out.close();

        std::cout << "Results written to: " << output_file << std::endl;
    }

    void virtual_knockout_analysis(const std::string& gene_list_file,
                                   const std::string& output_file) {
        std::cout << "\n=== Virtual Knockout Analysis ===" << std::endl;

        // Read gene list
        std::vector<std::string> genes_to_test;
        std::ifstream gfile(gene_list_file);
        std::string gene;
        while (std::getline(gfile, gene)) {
            if (!gene.empty() && gene[0] != '#') {
                genes_to_test.push_back(gene);
            }
        }
        gfile.close();

        std::cout << "Testing " << genes_to_test.size() << " genes" << std::endl;

        // Compute baseline ASPL
        double baseline_aspl = compute_aspl(graph);
        std::cout << "Baseline ASPL: " << baseline_aspl << std::endl;

        // Test each knockout
        std::ofstream out(output_file);
        out << "gene\tvitality_score\taspl_knockout\taspl_change\n";

        for (const auto& gene_name : genes_to_test) {
            if (graph.name_to_id.find(gene_name) == graph.name_to_id.end()) {
                std::cout << "Gene not found: " << gene_name << std::endl;
                continue;
            }

            int gene_id = graph.name_to_id[gene_name];
            
            // Create knockout graph
            Graph<WeightType> ko_graph = create_knockout_graph(gene_id);
            
            // Compute new ASPL
            double ko_aspl = compute_aspl(ko_graph);
            double vitality = ko_aspl - baseline_aspl;

            out << gene_name << "\t"
                << std::fixed << std::setprecision(6)
                << vitality << "\t"
                << ko_aspl << "\t"
                << (ko_aspl - baseline_aspl) << "\n";

            std::cout << "  " << gene_name << ": vitality = " << vitality << std::endl;
        }

        out.close();
        std::cout << "Knockout results written to: " << output_file << std::endl;
    }

private:
    Graph<WeightType> create_knockout_graph(int knockout_id) {
        Graph<WeightType> ko_graph(graph.n_vertices);
        ko_graph.name_to_id = graph.name_to_id;
        ko_graph.id_to_name = graph.id_to_name;

        for (int u = 0; u < graph.n_vertices; u++) {
            if (u == knockout_id) continue;
            
            for (const auto& e : graph.adj[u]) {
                if (e.to != knockout_id) {
                    ko_graph.add_edge(u, e.to, e.weight);
                }
            }
        }

        return ko_graph;
    }

    double compute_aspl(const Graph<WeightType>& g) {
        ShortestPathEngine<WeightType> engine(g);
        
        double total_dist = 0.0;
        int count = 0;

        // Sample 100 random sources for efficiency
        int samples = std::min(100, g.n_vertices);
        
        for (int i = 0; i < samples; i++) {
            int source = (i * g.n_vertices) / samples;
            auto distances = engine.compute_sssp(source);
            
            for (int j = 0; j < g.n_vertices; j++) {
                if (j != source && distances[j] != std::numeric_limits<WeightType>::max()) {
                    total_dist += distances[j];
                    count++;
                }
            }
        }

        return count > 0 ? total_dist / count : 0.0;
    }
};

// ============================================================================
// MAIN
// ============================================================================
int main(int argc, char* argv[]) {
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] 
                  << " <normal_network> <tumor_network> <output_dir>" << std::endl;
        std::cerr << "Optional: <gene_list> for knockout analysis" << std::endl;
        return 1;
    }

    std::string normal_file = argv[1];
    std::string tumor_file = argv[2];
    std::string output_dir = argv[3];
    std::string gene_list = argc > 4 ? argv[4] : "";

    try {
        // Load graphs
        std::cout << "Loading normal network..." << std::endl;
        auto normal_graph = GraphLoader<long long>::load_from_file(normal_file);
        
        std::cout << "Loading tumor network..." << std::endl;
        auto tumor_graph = GraphLoader<long long>::load_from_file(tumor_file);

        // Analyze normal
        DiCEAnalyzer<long long> normal_analyzer(normal_graph, "Normal");
        normal_analyzer.compute_all_centralities(output_dir + "/centrality_normal.txt");

        // Analyze tumor
        DiCEAnalyzer<long long> tumor_analyzer(tumor_graph, "Tumor");
        tumor_analyzer.compute_all_centralities(output_dir + "/centrality_tumor.txt");

        // Knockout analysis if gene list provided
        if (!gene_list.empty() && !tumor_graph.id_to_name.empty()) {
            tumor_analyzer.virtual_knockout_analysis(
                gene_list,
                output_dir + "/knockout_analysis.txt"
            );
        }

        std::cout << "\n=== Analysis Complete ===" << std::endl;

    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << std::endl;
        return 1;
    }

    return 0;
}
