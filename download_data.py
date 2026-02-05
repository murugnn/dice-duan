#!/usr/bin/env python3
"""
Data Download Helper
Automates downloading of BioGRID, GTEx, and TCGA data
"""

import os
import sys
import gzip
import csv
import logging
import requests
from pathlib import Path
from tqdm import tqdm

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)


class DataDownloader:
    """Helper to download required datasets"""
    
    def __init__(self, data_dir: str = "data/raw"):
        self.data_dir = Path(data_dir)
        self.data_dir.mkdir(parents=True, exist_ok=True)
        self.expr_dir = self.data_dir / "expression"
        self.expr_dir.mkdir(parents=True, exist_ok=True)
    
    def download_file(self, url: str, output_path: Path, 
                     chunk_size: int = 8192) -> bool:
        """Download file with progress bar"""
        try:
            logger.info(f"Downloading: {url}")
            
            # Streaming GET request
            with requests.get(url, stream=True) as response:
                response.raise_for_status()
                total_size = int(response.headers.get('content-length', 0))
                
                with open(output_path, 'wb') as f:
                    with tqdm(total=total_size, unit='B', 
                             unit_scale=True, desc=output_path.name) as pbar:
                        for chunk in response.iter_content(chunk_size=chunk_size):
                            if chunk:
                                f.write(chunk)
                                pbar.update(len(chunk))
            
            logger.info(f"✓ Downloaded: {output_path}")
            return True
            
        except Exception as e:
            logger.warning(f"Download failed from {url}: {e}")
            return False

    def download_and_process_tcga(self, cancer_type="PRAD"):
        """
        Downloads TCGA expression data from UCSC Xena and splits into Tumor/Normal.
        Tries multiple mirrors if one fails.
        """
        archive_path = self.expr_dir / f"TCGA-{cancer_type}.gz"
        
        # List of candidate URLs (Primary: GDC, Fallback: TCGA Hub, Fallback: PanCan)
        urls = [
            # GDC Hub (Newer, FPKM)
            f"https://gdc.xenahubs.net/download/TCGA-{cancer_type}.htseq_fpkm.tsv.gz",
            # GDC Hub (Alternative path structure often used)
            f"https://gdc.xenahubs.net/download/TCGA-{cancer_type}/Xena_Matrices/TCGA-{cancer_type}.htseq_fpkm.tsv.gz",
            # TCGA Hub (Legacy, RSEM normalized - very stable)
            f"https://tcga.xenahubs.net/download/TCGA.{cancer_type}.sampleMap/HiSeqV2.gz",
            # PanCan Atlas (Batch corrected, PANCAN normalized)
            "https://pancanatlas.xenahubs.net/download/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz"
        ]
        
        success = False
        if not archive_path.exists():
            for url in urls:
                logger.info(f"Attempting download from: {url}")
                if self.download_file(url, archive_path):
                    success = True
                    break
            
            if not success:
                logger.error("All download attempts failed. Please download manually.")
                logger.error(f"Try visiting: https://xenabrowser.net/datapages/?cohort=TCGA%20{cancer_type}")
                return False
        else:
            logger.info(f"Archive found: {archive_path}, skipping download.")
            success = True

        # 2. Process and Split
        if success:
            return self._process_tcga_file(archive_path)
        return False

    def _process_tcga_file(self, archive_path):
        logger.info("Processing TCGA data (splitting Tumor vs Normal)...")
        
        tumor_file = self.expr_dir / "expression_tumor.txt"
        normal_file = self.expr_dir / "expression_normal.txt"
        
        try:
            with gzip.open(archive_path, 'rt') as f_in, \
                 open(tumor_file, 'w') as f_tumor, \
                 open(normal_file, 'w') as f_normal:
                
                reader = csv.reader(f_in, delimiter='\t')
                writer_tumor = csv.writer(f_tumor, delimiter='\t')
                writer_normal = csv.writer(f_normal, delimiter='\t')
                
                header = next(reader)
                gene_col = header[0]
                samples = header[1:]
                
                # TCGA Barcode logic: TCGA-XX-XXXX-01... is Tumor (01-09)
                # TCGA-XX-XXXX-11... is Normal (10-19)
                tumor_indices = []
                normal_indices = []
                
                for idx, sample in enumerate(samples):
                    try:
                        # Check if it looks like a TCGA barcode
                        if sample.startswith("TCGA-"):
                            parts = sample.split('-')
                            if len(parts) >= 4:
                                code = int(parts[3][:2]) # Get '01' from '01A'
                                if 1 <= code <= 9:
                                    tumor_indices.append(idx)
                                elif 10 <= code <= 19:
                                    normal_indices.append(idx)
                    except ValueError:
                        continue

                logger.info(f"Found {len(tumor_indices)} Tumor samples and {len(normal_indices)} Normal samples.")
                
                if len(tumor_indices) == 0:
                    logger.warning("No tumor samples found! Check the input file format.")
                    return False

                # Write Headers
                tumor_header = [gene_col] + [samples[i] for i in tumor_indices]
                normal_header = [gene_col] + [samples[i] for i in normal_indices]
                
                writer_tumor.writerow(tumor_header)
                writer_normal.writerow(normal_header)
                
                # Process rows
                count = 0
                for row in reader:
                    # Some files might have ragged ends, handle safely
                    if not row: continue
                    
                    gene = row[0]
                    vals = row[1:]
                    
                    # Ensure row is long enough
                    if len(vals) < len(samples):
                        continue

                    tumor_row = [gene] + [vals[i] for i in tumor_indices]
                    normal_row = [gene] + [vals[i] for i in normal_indices]
                    
                    writer_tumor.writerow(tumor_row)
                    writer_normal.writerow(normal_row)
                    count += 1
                    
                logger.info(f"✓ Processed {count} genes.")
                logger.info(f"✓ Created: {tumor_file}")
                logger.info(f"✓ Created: {normal_file}")
                return True

        except Exception as e:
            logger.error(f"Failed to process TCGA data: {e}")
            # Clean up partial files
            if tumor_file.exists(): tumor_file.unlink()
            if normal_file.exists(): normal_file.unlink()
            return False
    
    def check_data_status(self) -> dict:
        """Check which data files are present"""
        
        status = {
            'biogrid': False,
            'kegg': False,
            'expression_normal': False,
            'expression_tumor': False
        }
        
        # Check BioGRID
        biogrid_files = list((self.data_dir / "biogrid").glob("BIOGRID-ALL-*.tab2.txt"))
        status['biogrid'] = len(biogrid_files) > 0
        
        # Check KEGG
        kegg_files = list((self.data_dir / "kegg").glob("*.xml"))
        status['kegg'] = len(kegg_files) > 0
        
        # Check expression
        expr_dir = self.data_dir / "expression"
        status['expression_normal'] = (expr_dir / "expression_normal.txt").exists()
        status['expression_tumor'] = (expr_dir / "expression_tumor.txt").exists()
        
        return status
    
    def print_status(self):
        """Print data availability status"""
        
        status = self.check_data_status()
        
        print("\n=== Data Status ===")
        print(f"✓ BioGRID: {'Present' if status['biogrid'] else '✗ Missing'}")
        print(f"✓ KEGG:    {'Present' if status['kegg'] else '✗ Missing'}")
        print(f"✓ Normal Expression: {'Present' if status['expression_normal'] else '✗ Missing'}")
        print(f"✓ Tumor Expression:  {'Present' if status['expression_tumor'] else '✗ Missing'}")
        
        all_ready = all(status.values())
        
        if all_ready:
            print("\n✓ All data present - ready to run pipeline!")
        else:
            print("\n✗ Some data missing.")
        
        return all_ready


def main():
    import argparse
    
    parser = argparse.ArgumentParser(
        description='Download helper for DiCE-Duan pipeline data'
    )
    parser.add_argument('--data-dir', default='data/raw', help='Data directory')
    parser.add_argument('--tcga', action='store_true', help='Download and process TCGA PRAD data')
    parser.add_argument('--status', action='store_true', help='Check data availability status')
    
    args = parser.parse_args()
    
    downloader = DataDownloader(args.data_dir)
    
    if args.tcga:
        downloader.download_and_process_tcga()
        
    if args.status or not args.tcga:
        downloader.print_status()

if __name__ == '__main__':
    main()