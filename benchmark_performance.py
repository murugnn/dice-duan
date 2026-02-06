#!/usr/bin/env python3
import time
import subprocess
import random
import os
import networkx as nx
import matplotlib.pyplot as plt
import pandas as pd
from tqdm import tqdm
import re
import sys

# CONFIG: Test larger sizes to see if recursion pays off
NODE_COUNTS = [1000, 5000, 10000, 20000] 
EDGE_PROBABILITY = 0.005
BUILD_PATH = "./build/dice_analyzer"
TEMP_DIR = "benchmark_temp"
os.makedirs(TEMP_DIR, exist_ok=True)

def generate_random_network(num_nodes, filename):
    G = nx.fast_gnp_random_graph(num_nodes, EDGE_PROBABILITY, directed=True)
    with open(filename, 'w') as f:
        f.write("source\ttarget\tweight\n")
        for u, v in G.edges():
            w = random.randint(1, 1000)
            f.write(f"Node_{u}\tNode_{v}\t{w}\n")

def run_cpp_benchmark(network_file):
    try:
        result = subprocess.run(
            [BUILD_PATH, network_file, network_file, "ignore", "bench"],
            check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True
        )
        output = result.stdout
        for line in output.split('\n'):
            if "[FAIL]" in line: print(f"\033[91m{line}\033[0m")
            elif "[PASS]" in line and random.random() < 0.1: print(f"\033[92m{line}\033[0m")

        # Capture DuanRecursive
        match = re.search(r"BENCHMARK_RESULT:DuanRecursive:([\d\.]+):Dijkstra:([\d\.]+)", output)
        if match: return float(match.group(1)), float(match.group(2))
        return None, None
    except Exception: return None, None

def main():
    results = []
    print("Running Benchmark: Duan 2025 (Recursive) vs Standard Dijkstra")
    if not os.path.exists("build"): return

    for n in tqdm(NODE_COUNTS):
        filename = os.path.join(TEMP_DIR, f"bench_{n}.txt")
        generate_random_network(n, filename)
        duan_time, dijk_time = run_cpp_benchmark(filename)
        if duan_time:
            results.append({"Nodes": n, "Duan Recursive": duan_time, "Dijkstra": dijk_time})

    df = pd.DataFrame(results)
    print("\n=== RESULTS ===")
    print(df)
    
    # Plotting
    plt.figure(figsize=(10, 6))
    plt.plot(df['Nodes'], df['Duan Recursive'], marker='o', label='Duan 2025 (Recursive)')
    plt.plot(df['Nodes'], df['Dijkstra'], marker='x', label='Standard Dijkstra')
    plt.legend()
    plt.title("Recursive Duan 2025 vs Dijkstra")
    plt.savefig('duan_recursive_benchmark.png')

if __name__ == "__main__":
    main()