#!/usr/bin/env python3
"""
RFMix Global Ancestry Visualization Script
Processes RFMix .rfmix.Q files to create global ancestry admixture plots.

Usage:
    python rfmix_global_ancestry_viz.py --rfmix_dir /path/to/rfmix/output [options]
"""

import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import os
import re
from pathlib import Path
from typing import Dict, List, Tuple, Optional
import warnings
warnings.filterwarnings('ignore')

class RFMixGlobalAncestryVisualizer:
    """
    A class to visualize global ancestry from RFMix .rfmix.Q output files.
    """
    
    def __init__(self, rfmix_dir: str, output_dir: str = "ancestry_plots"):
        """
        Initialize the visualizer.
        
        Args:
            rfmix_dir: Directory containing RFMix output files
            output_dir: Directory to save output plots
        """
        self.rfmix_dir = Path(rfmix_dir)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(exist_ok=True)
    
    def discover_rfmix_q_files(self) -> Dict[str, str]:
        """
        Discover RFMix .rfmix.Q files in the directory.
        
        Returns:
            Dictionary mapping chromosome names to file paths
        """
        q_files = list(self.rfmix_dir.glob("*.rfmix.Q"))
        
        if not q_files:
            raise FileNotFoundError(f"No .rfmix.Q files found in {self.rfmix_dir}")
        
        chr_files = {}
        
        for file_path in q_files:
            filename = file_path.name
            # Extract chromosome from filename: rfmix_chrSL2.50ch01.rfmix.Q -> SL2.50ch01
            chr_match = re.search(r'chr([^.]+)', filename)
            if chr_match:
                chromosome = chr_match.group(1)
                chr_files[chromosome] = str(file_path)
        
        print(f"Discovered {len(chr_files)} chromosome files:")
        for chr_name, file_path in sorted(chr_files.items()):
            print(f"  {chr_name}: {Path(file_path).name}")
        
        return chr_files
    
    def parse_rfmix_q_file(self, rfmix_file: str) -> Tuple[List[str], List[str], np.ndarray]:
        """
        Parse a single RFMix .rfmix.Q file.
        
        Args:
            rfmix_file: Path to .rfmix.Q file
            
        Returns:
            Tuple of (sample_names, ancestry_names, data_matrix)
        """
        try:
            with open(rfmix_file, 'r') as f:
                lines = f.readlines()
            
            # Find header line
            header_line = None
            data_start = 0
            
            for i, line in enumerate(lines):
                line = line.strip()
                if line.startswith('#sample'):
                    header_line = line
                    data_start = i + 1
                    break
                elif line.startswith('#') or not line:
                    continue
                else:
                    # No header found, assume first non-comment line is data
                    data_start = i
                    break
            
            # Parse header to get ancestry names
            ancestry_names = ['reference']  # Default
            if header_line:
                header_parts = header_line.replace('#', '').split('\t')
                if len(header_parts) > 1:
                    ancestry_names = header_parts[1:]
            
            # Read sample data
            sample_names = []
            data_rows = []
            
            for line in lines[data_start:]:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                
                parts = line.split('\t')
                if len(parts) < 2:
                    continue
                
                # Extract sample name from path
                sample_path = parts[0]
                sample_name = os.path.basename(sample_path)
                # Clean up sample name
                sample_name = sample_name.replace('.bam', '').replace('.sam', '').replace('.vcf', '')
                sample_names.append(sample_name)
                
                # Extract ancestry proportions
                try:
                    proportions = [float(x) for x in parts[1:]]
                    
                    # If only reference ancestry, calculate non-reference
                    if len(proportions) == 1:
                        ref_prop = proportions[0]
                        proportions = [ref_prop, 1.0 - ref_prop]
                        ancestry_names = ['reference', 'non_reference']
                    
                    data_rows.append(proportions)
                    
                except ValueError:
                    print(f"Warning: Could not parse line: {line}")
                    continue
            
            if not data_rows:
                return [], [], np.array([])
            
            data_matrix = np.array(data_rows)
            
            return sample_names, ancestry_names, data_matrix
            
        except Exception as e:
            print(f"Error parsing {rfmix_file}: {e}")
            return [], [], np.array([])
    
    def combine_chromosome_data(self, chr_files: Dict[str, str]) -> pd.DataFrame:
        """
        Combine data from all chromosome files.
        
        Args:
            chr_files: Dictionary mapping chromosome names to file paths
            
        Returns:
            DataFrame with samples as rows and ancestries as columns
        """
        print("Processing chromosome files...")
        
        all_sample_data = {}
        ancestry_names = None
        
        for chromosome, file_path in sorted(chr_files.items()):
            print(f"  Processing {chromosome}...")
            
            sample_names, anc_names, data_matrix = self.parse_rfmix_q_file(file_path)
            
            if len(sample_names) == 0:
                print(f"    Warning: No data found in {chromosome}")
                continue
            
            if ancestry_names is None:
                ancestry_names = anc_names
            
            # Store data for each sample
            for i, sample_name in enumerate(sample_names):
                if sample_name not in all_sample_data:
                    all_sample_data[sample_name] = {}
                
                if i < len(data_matrix):
                    proportions = data_matrix[i]
                    for j, ancestry in enumerate(ancestry_names):
                        if ancestry not in all_sample_data[sample_name]:
                            all_sample_data[sample_name][ancestry] = []
                        
                        if j < len(proportions):
                            all_sample_data[sample_name][ancestry].append(proportions[j])
        
        if not all_sample_data:
            raise ValueError("No valid data found in any files!")
        
        # Calculate mean ancestry proportions across chromosomes
        result_data = []
        sample_names = sorted(all_sample_data.keys())
        
        for sample_name in sample_names:
            sample_row = {}
            for ancestry in ancestry_names:
                if ancestry in all_sample_data[sample_name]:
                    # Calculate mean across chromosomes
                    sample_row[ancestry] = np.mean(all_sample_data[sample_name][ancestry])
                else:
                    sample_row[ancestry] = 0.0
            result_data.append(sample_row)
        
        result_df = pd.DataFrame(result_data, index=sample_names)
        
        print(f"Combined data for {len(sample_names)} samples:")
        for sample in sample_names:
            print(f"  {sample}")
        
        return result_df
    
    def create_global_ancestry_plot(self, data_df: pd.DataFrame, 
                                  custom_colors: Optional[Dict[str, str]] = None,
                                  sort_by_ancestry: Optional[str] = None) -> str:
        """
        Create the global ancestry admixture plot.
        
        Args:
            data_df: DataFrame with samples as rows and ancestries as columns
            custom_colors: Optional custom color mapping
            sort_by_ancestry: Ancestry to sort samples by
            
        Returns:
            Path to generated plot
        """
        print("Creating Global Ancestry Admixture plot...")
        
        # Sort samples if requested
        if sort_by_ancestry and sort_by_ancestry in data_df.columns:
            data_df = data_df.sort_values(by=sort_by_ancestry, ascending=False)
        
        # Define colors
        ancestry_names = list(data_df.columns)
        default_colors = ['#E74C3C', '#3498DB', '#2ECC71', '#F39C12', '#9B59B6']
        
        colors = {}
        if custom_colors:
            colors.update(custom_colors)
        
        for i, ancestry in enumerate(ancestry_names):
            if ancestry not in colors:
                colors[ancestry] = default_colors[i % len(default_colors)]
        
        # Calculate figure size based on number of samples
        n_samples = len(data_df)
        fig_width = max(10, n_samples * 2)
        
        # Create plot
        fig, ax = plt.subplots(1, 1, figsize=(fig_width, 8))
        
        # Create stacked bars
        bottom = np.zeros(len(data_df))
        bar_width = 0.8
        
        for ancestry in ancestry_names:
            color = colors[ancestry]
            ax.bar(range(len(data_df)), data_df[ancestry], bottom=bottom,
                  width=bar_width, color=color, label=ancestry,
                  edgecolor='white', linewidth=0.5)
            bottom += data_df[ancestry]
        
        # Styling
        ax.set_ylabel('Global Ancestry Proportion', fontsize=14, fontweight='bold')
        ax.set_title('Global Ancestry Admixture', fontsize=16, fontweight='bold', pad=20)
        ax.set_ylim(0, 1)
        
        # Y-axis ticks
        ax.set_yticks(np.arange(0, 1.1, 0.2))
        ax.set_yticklabels([f'{x:.1f}' for x in np.arange(0, 1.1, 0.2)])
        
        # X-axis labels (sample names rotated 90 degrees)
        ax.set_xticks(range(len(data_df)))
        ax.set_xticklabels(data_df.index, rotation=90, ha='center', fontsize=12)
        
        # Legend
        ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.05),
                 ncol=len(ancestry_names), fontsize=12, frameon=False)
        
        # Grid
        ax.grid(axis='y', alpha=0.3, linestyle='-', linewidth=0.5)
        ax.set_axisbelow(True)
        
        # Clean up spines
        ax.spines['top'].set_visible(False)
        ax.spines['right'].set_visible(False)
        
        # Adjust layout
        plt.tight_layout()
        plt.subplots_adjust(bottom=0.2)
        
        # Save plot
        plot_file = self.output_dir / "global_ancestry_admixture.png"
        plt.savefig(plot_file, dpi=300, bbox_inches='tight', facecolor='white')
        plt.close()
        
        print(f"Plot saved: {plot_file}")
        return str(plot_file)
    
    def run_analysis(self, 
                    custom_colors: Optional[Dict[str, str]] = None,
                    sort_by_ancestry: Optional[str] = None):
        """
        Run the complete analysis.
        
        Args:
            custom_colors: Custom color mapping for ancestries
            sort_by_ancestry: Ancestry to sort samples by
        """
        print("Starting RFMix Global Ancestry Analysis")
        print("=" * 50)
        
        # Discover files
        chr_files = self.discover_rfmix_q_files()
        
        # Combine data from all chromosomes
        combined_data = self.combine_chromosome_data(chr_files)
        
        # Create plot
        plot_file = self.create_global_ancestry_plot(combined_data, custom_colors, sort_by_ancestry)
        
        # Save data
        data_file = self.output_dir / "global_ancestry_proportions.csv"
        combined_data.to_csv(data_file)
        
        # Generate summary
        summary_stats = pd.DataFrame({
            'Mean': combined_data.mean(),
            'Std': combined_data.std(),
            'Min': combined_data.min(),
            'Max': combined_data.max()
        })
        
        stats_file = self.output_dir / "ancestry_summary_statistics.csv"
        summary_stats.to_csv(stats_file)
        
        print(f"\nAnalysis complete!")
        print(f"  Data saved: {data_file}")
        print(f"  Statistics saved: {stats_file}")
        print(f"  Plot saved: {plot_file}")
        
        print(f"\nSample ancestry proportions:")
        print(combined_data.round(4))
        
        print(f"\nSummary statistics:")
        print(summary_stats.round(4))
        
        return combined_data, summary_stats, plot_file


def main():
    """Main function."""
    parser = argparse.ArgumentParser(
        description="Visualize global ancestry from RFMix .rfmix.Q files"
    )
    
    parser.add_argument('--rfmix_dir', required=True,
                       help='Directory containing RFMix output files')
    
    parser.add_argument('--output_dir', default='ancestry_plots',
                       help='Output directory (default: ancestry_plots)')
    
    parser.add_argument('--sort_by',
                       help='Sort samples by this ancestry')
    
    parser.add_argument('--colors', nargs='+',
                       help='Custom colors as ancestry:color pairs')
    
    args = parser.parse_args()
    
    # Parse custom colors
    custom_colors = {}
    if args.colors:
        for color_spec in args.colors:
            if ':' in color_spec:
                ancestry, color = color_spec.split(':', 1)
                custom_colors[ancestry] = color
    
    try:
        visualizer = RFMixGlobalAncestryVisualizer(args.rfmix_dir, args.output_dir)
        visualizer.run_analysis(
            custom_colors=custom_colors if custom_colors else None,
            sort_by_ancestry=args.sort_by
        )
        
    except Exception as e:
        print(f"Error: {e}")
        return 1
    
    return 0


if __name__ == "__main__":
    exit(main())