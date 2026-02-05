#!/usr/bin/env python3
"""
Differential Centrality Analysis (Log-Ratio / Fold-Change Method)
Prioritizes "Rewired" genes that become essential specifically in tumors.
"""

import pandas as pd
import numpy as np
import logging
from pathlib import Path
import argparse

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class DifferentialCentralityAnalyzer:
    """Compute differential centrality using Log-Ratio to find rewired genes"""
    
    def __init__(self, normal_centrality: str, tumor_centrality: str):
        self.normal_file = Path(normal_centrality)
        self.tumor_file = Path(tumor_centrality)
    
    def analyze(self) -> pd.DataFrame:
        """
        Identify DiCE genes based on Log2 Fold Change.
        
        Math: Score = log2( (Tumor + eps) / (Normal + eps) )
        High Positive Score = Essential in Tumor (Gain of Function)
        High Negative Score = Essential in Normal (Loss of Function)
        """
        
        # Load centrality data
        logger.info("Loading centrality data...")
        normal_df = pd.read_csv(self.normal_file, sep='\t')
        tumor_df = pd.read_csv(self.tumor_file, sep='\t')
        
        # Merge on gene name (Using '_norm' to match visualization script)
        merged = pd.merge(normal_df, tumor_df, on='gene', 
                         suffixes=('_norm', '_tumor'))
        
        logger.info(f"Analyzing {len(merged)} genes for rewiring...")
        
        # --- THE IMPROVED LOGIC ---
        epsilon = 1e-9 # Avoid division by zero
        
        # Calculate Log2 Fold Change for Betweenness
        # Positive values = Higher centrality in Tumor
        merged['logFC_betweenness'] = np.log2(
            (merged['betweenness_tumor'] + epsilon) / 
            (merged['betweenness_norm'] + epsilon)
        )
        
        # Calculate Log2 Fold Change for Eigenvector
        merged['logFC_eigenvector'] = np.log2(
            (merged['eigenvector_tumor'] + epsilon) / 
            (merged['eigenvector_norm'] + epsilon)
        )
        
        # --- SCORING STRATEGY ---
        # We want targets that GAIN importance in tumors.
        # So we rank strictly by the log-fold increase in Betweenness.
        
        # 1. Primary Score: Betweenness Log Fold Change
        merged['dice_score'] = merged['logFC_betweenness']
        
        # 2. Filter: Remove genes with very low raw centrality in Tumor
        # (We don't want a gene that went from 0.000001 to 0.00001 to be #1)
        min_threshold = merged['betweenness_tumor'].quantile(0.25) # Bottom 25% removal
        merged = merged[merged['betweenness_tumor'] > min_threshold]
        
        # 3. Rank: Descending order (Highest Gain first)
        merged['final_rank'] = merged['dice_score'].rank(ascending=False)
        merged = merged.sort_values('final_rank')
        
        # Normalized score for visualization (0 to 1)
        merged['ensemble_score'] = (
            merged['dice_score'] - merged['dice_score'].min()
        ) / (merged['dice_score'].max() - merged['dice_score'].min())
        
        # Add the 'delta' columns just so export_results.py doesn't crash
        # (Visualizer expects these names)
        merged['delta_betweenness'] = merged['logFC_betweenness']
        merged['delta_eigenvector'] = merged['logFC_eigenvector']
        
        logger.info(f"Identified {len(merged)} potential candidates")
        
        return merged
    
    def get_top_genes(self, df: pd.DataFrame, n: int = 100) -> pd.DataFrame:
        """Get top N DiCE genes"""
        return df.head(n)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--normal', required=True, help='Normal centrality file')
    parser.add_argument('--tumor', required=True, help='Tumor centrality file')
    parser.add_argument('--output', required=True, help='Output DiCE genes file')
    parser.add_argument('--top-n', type=int, default=500,
                       help='Number of top genes to save (default: 500)')
    
    args = parser.parse_args()
    
    # Analyze
    analyzer = DifferentialCentralityAnalyzer(args.normal, args.tumor)
    dice_df = analyzer.analyze()
    
    # Save full results
    dice_df.to_csv(args.output, index=False, sep='\t')
    logger.info(f"Saved all DiCE genes to {args.output}")
    
    # Save top N
    top_output = args.output.replace('.txt', f'_top{args.top_n}.txt')
    top_df = analyzer.get_top_genes(dice_df, args.top_n)
    top_df.to_csv(top_output, index=False, sep='\t')
    logger.info(f"Saved top {args.top_n} DiCE genes to {top_output}")
    
    # Print summary
    print(f"\n=== Top 20 Rewired Drug Targets (High Tumor Gain) ===")
    cols = ['gene', 'final_rank', 'dice_score', 'betweenness_norm', 'betweenness_tumor']
    print(top_df[cols].head(20).to_string(index=False))

if __name__ == '__main__':
    main()