#!/usr/bin/env python3
"""
Network Merger
Combines KEGG (directed) and BioGRID (undirected) into a unified directed network
"""

import pandas as pd
import logging
from pathlib import Path

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class NetworkMerger:
    """Merge KEGG and BioGRID networks according to DiCE-Duan rules"""
    
    def __init__(self, kegg_file: str, biogrid_file: str):
        self.kegg_file = Path(kegg_file)
        self.biogrid_file = Path(biogrid_file)
    
    def merge(self) -> pd.DataFrame:
        """
        Merge networks with the following rules:
        1. KEGG edges are kept as directed (A -> B)
        2. BioGRID-only edges are split into bidirectional (A -> B and B -> A)
        """
        logger.info("Loading KEGG interactions...")
        kegg_df = pd.read_csv(self.kegg_file, sep='\t')
        logger.info(f"Loaded {len(kegg_df)} KEGG interactions")
        
        logger.info("Loading BioGRID interactions...")
        biogrid_df = pd.read_csv(self.biogrid_file, sep='\t')
        logger.info(f"Loaded {len(biogrid_df)} BioGRID interactions")
        
        # Create sets for efficient lookup
        kegg_edges = set()
        for _, row in kegg_df.iterrows():
            kegg_edges.add((row['source'], row['target']))
        
        merged_edges = []
        
        # Add all KEGG edges (directed)
        for edge in kegg_edges:
            merged_edges.append({
                'source': edge[0],
                'target': edge[1],
                'source_db': 'KEGG',
                'directed': True
            })
        
        logger.info(f"Added {len(kegg_edges)} directed KEGG edges")
        
        # Process BioGRID edges
        biogrid_added = 0
        for _, row in biogrid_df.iterrows():
            gene_a = row['source']
            gene_b = row['target']
            
            # Check if this edge exists in KEGG (either direction)
            forward_in_kegg = (gene_a, gene_b) in kegg_edges
            reverse_in_kegg = (gene_b, gene_a) in kegg_edges
            
            # If not in KEGG, add bidirectional edges
            if not forward_in_kegg and not reverse_in_kegg:
                # Add A -> B
                merged_edges.append({
                    'source': gene_a,
                    'target': gene_b,
                    'source_db': 'BioGRID',
                    'directed': False
                })
                # Add B -> A
                merged_edges.append({
                    'source': gene_b,
                    'target': gene_a,
                    'source_db': 'BioGRID',
                    'directed': False
                })
                biogrid_added += 2
        
        logger.info(f"Added {biogrid_added} bidirectional BioGRID edges")
        
        # Create final DataFrame
        merged_df = pd.DataFrame(merged_edges)
        
        # Remove self-loops
        initial_count = len(merged_df)
        merged_df = merged_df[merged_df['source'] != merged_df['target']]
        logger.info(f"Removed {initial_count - len(merged_df)} self-loops")
        
        # Remove duplicates
        initial_count = len(merged_df)
        merged_df = merged_df.drop_duplicates(subset=['source', 'target'])
        logger.info(f"Removed {initial_count - len(merged_df)} duplicate edges")
        
        logger.info(f"Final merged network: {len(merged_df)} directed edges")
        
        return merged_df[['source', 'target', 'source_db', 'directed']]


def main():
    import argparse
    
    parser = argparse.ArgumentParser(description='Merge KEGG and BioGRID networks')
    parser.add_argument('--kegg', required=True, help='KEGG interactions file')
    parser.add_argument('--biogrid', required=True, help='BioGRID interactions file')
    parser.add_argument('--output', required=True, help='Output merged network file')
    
    args = parser.parse_args()
    
    # Merge networks
    merger = NetworkMerger(args.kegg, args.biogrid)
    merged_df = merger.merge()
    
    # Save
    merged_df.to_csv(args.output, index=False, sep='\t')
    logger.info(f"Saved merged network to {args.output}")
    
    # Print summary statistics
    print("\n=== Network Summary ===")
    print(f"Total edges: {len(merged_df)}")
    print(f"Unique genes: {len(set(merged_df['source']) | set(merged_df['target']))}")
    print(f"KEGG edges: {len(merged_df[merged_df['source_db'] == 'KEGG'])}")
    print(f"BioGRID edges: {len(merged_df[merged_df['source_db'] == 'BioGRID'])}")


if __name__ == '__main__':
    main()
