#!/usr/bin/env python3
"""
Generate dummy data for testing the DiCE-Duan pipeline
"""

import pandas as pd
import numpy as np
from pathlib import Path
import logging

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


def generate_dummy_network(n_genes: int = 100, n_edges: int = 500) -> pd.DataFrame:
    """Generate a dummy PPI network"""
    
    genes = [f"GENE{i}" for i in range(n_genes)]
    
    edges = []
    for _ in range(n_edges):
        source = np.random.choice(genes)
        target = np.random.choice(genes)
        if source != target:
            edges.append({'source': source, 'target': target})
    
    df = pd.DataFrame(edges).drop_duplicates()
    logger.info(f"Generated {len(df)} edges between {n_genes} genes")
    
    return df


def generate_dummy_expression(n_genes: int = 100, 
                              n_samples: int = 30,
                              condition_effect: float = 0.3) -> tuple:
    """
    Generate dummy expression data for normal and tumor conditions
    
    Args:
        n_genes: Number of genes
        n_samples: Number of samples per condition
        condition_effect: Magnitude of differential expression
    
    Returns:
        (normal_df, tumor_df)
    """
    
    genes = [f"GENE{i}" for i in range(n_genes)]
    
    # Normal expression (baseline)
    normal_expr = np.random.randn(n_genes, n_samples)
    normal_df = pd.DataFrame(normal_expr, index=genes, 
                            columns=[f"Normal_{i}" for i in range(n_samples)])
    
    # Tumor expression (with some genes changed)
    tumor_expr = normal_expr.copy()
    
    # Make 20% of genes upregulated
    up_genes = np.random.choice(n_genes, size=n_genes//5, replace=False)
    tumor_expr[up_genes, :] += condition_effect
    
    # Make 20% of genes downregulated
    down_genes = np.random.choice(
        [i for i in range(n_genes) if i not in up_genes], 
        size=n_genes//5, replace=False
    )
    tumor_expr[down_genes, :] -= condition_effect
    
    tumor_df = pd.DataFrame(tumor_expr, index=genes,
                           columns=[f"Tumor_{i}" for i in range(n_samples)])
    
    logger.info(f"Generated expression data: {n_genes} genes x {n_samples} samples")
    logger.info(f"  {len(up_genes)} upregulated genes")
    logger.info(f"  {len(down_genes)} downregulated genes")
    
    return normal_df, tumor_df


def generate_dummy_kegg_xml(output_dir: Path, n_files: int = 5):
    """Generate dummy KEGG XML files"""
    
    output_dir.mkdir(parents=True, exist_ok=True)
    
    for i in range(n_files):
        # Simple KGML structure
        content = f'''<?xml version="1.0"?>
<pathway name="hsa0{i}" org="hsa" number="0{i}">
    <entry id="1" name="hsa:GENE{i*10}" type="gene"/>
    <entry id="2" name="hsa:GENE{i*10+1}" type="gene"/>
    <entry id="3" name="hsa:GENE{i*10+2}" type="gene"/>
    <relation entry1="1" entry2="2" type="PPrel">
        <subtype name="activation" value="--&gt;"/>
    </relation>
    <relation entry1="2" entry2="3" type="PPrel">
        <subtype name="inhibition" value="--|"/>
    </relation>
</pathway>
'''
        
        xml_file = output_dir / f"hsa0{i}.xml"
        with open(xml_file, 'w') as f:
            f.write(content)
    
    logger.info(f"Generated {n_files} dummy KEGG XML files in {output_dir}")


def generate_dummy_biogrid(output_file: Path, n_interactions: int = 200):
    """Generate dummy BioGRID TAB2 file"""
    
    genes = [f"GENE{i}" for i in range(100)]
    
    interactions = []
    for _ in range(n_interactions):
        gene_a = np.random.choice(genes)
        gene_b = np.random.choice(genes)
        if gene_a != gene_b:
            interactions.append({
                'BioGRID Interaction ID': np.random.randint(100000, 999999),
                'Entrez Gene Interactor A': np.random.randint(1000, 9999),
                'Entrez Gene Interactor B': np.random.randint(1000, 9999),
                'Official Symbol Interactor A': gene_a,
                'Official Symbol Interactor B': gene_b,
                'Organism ID Interactor A': 9606,
                'Organism ID Interactor B': 9606,
                'Experimental System': 'Two-hybrid',
                'Experimental System Type': 'physical',
                'Score': '',
                'Modification': '-'
            })
    
    df = pd.DataFrame(interactions)
    df.to_csv(output_file, sep='\t', index=False)
    logger.info(f"Generated {len(df)} dummy BioGRID interactions in {output_file}")


def main():
    import argparse
    
    parser = argparse.ArgumentParser(description='Generate dummy data for testing')
    parser.add_argument('--output-dir', default='data/dummy',
                       help='Output directory for dummy data')
    parser.add_argument('--n-genes', type=int, default=100,
                       help='Number of genes')
    parser.add_argument('--n-samples', type=int, default=30,
                       help='Number of samples per condition')
    
    args = parser.parse_args()
    
    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    
    logger.info("Generating dummy data...")
    
    # Generate KEGG XML files
    kegg_dir = output_dir / 'kegg'
    generate_dummy_kegg_xml(kegg_dir, n_files=5)
    
    # Generate BioGRID file
    biogrid_file = output_dir / 'biogrid' / 'BIOGRID-dummy.tab2.txt'
    biogrid_file.parent.mkdir(parents=True, exist_ok=True)
    generate_dummy_biogrid(biogrid_file, n_interactions=200)
    
    # Generate expression data
    expr_dir = output_dir / 'expression'
    expr_dir.mkdir(parents=True, exist_ok=True)
    
    normal_df, tumor_df = generate_dummy_expression(
        n_genes=args.n_genes,
        n_samples=args.n_samples
    )
    
    normal_df.to_csv(expr_dir / 'expression_normal.txt', sep='\t')
    tumor_df.to_csv(expr_dir / 'expression_tumor.txt', sep='\t')
    
    logger.info(f"\nDummy data generated in {output_dir}/")
    logger.info("Directory structure:")
    logger.info("  kegg/                   - KEGG XML files")
    logger.info("  biogrid/                - BioGRID TAB2 file")
    logger.info("  expression/             - Expression matrices")


if __name__ == '__main__':
    main()
