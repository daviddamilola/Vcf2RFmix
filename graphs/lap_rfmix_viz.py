#!/usr/bin/env python3
"""
Dataset-agnostic RFMix Local Ancestry Visualization Script
Following the rfmix → bed → lap → plot pipeline approach

This script processes RFMix output files (.msp.tsv) to create local ancestry karyoplots
using the same methodology as alisi1989/RFMIX2-Pipeline-to-plot.

Usage:
    python rfmix_local_ancestry_viz.py --rfmix_dir /path/to/rfmix/output [options]

Author: Based on alisi1989/RFMIX2-Pipeline-to-plot methodology
"""

import argparse
import glob
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import Rectangle
import seaborn as sns
import os
import re
from pathlib import Path
from typing import Dict, List, Tuple, Optional
import warnings
warnings.filterwarnings('ignore')

class RFMixLocalAncestryVisualizer:
    """
    A class to visualize local ancestry from RFMix output files.
    Following the rfmix → bed → lap → plot pipeline.
    """
    
    def __init__(self, rfmix_dir: str, output_dir: str = "local_ancestry_plots"):
        """
        Initialize the visualizer.
        
        Args:
            rfmix_dir: Directory containing RFMix output files
            output_dir: Directory to save output plots
        """
        self.rfmix_dir = Path(rfmix_dir)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(exist_ok=True)
        
        # Create subdirectories for pipeline stages
        self.bed_dir = self.output_dir / "bed_files"
        self.lap_dir = self.output_dir / "lap_files"
        self.plots_dir = self.output_dir / "plots"
        
        for dir_path in [self.bed_dir, self.lap_dir, self.plots_dir]:
            dir_path.mkdir(exist_ok=True)
        
        # Default high-contrast colors for ancestries
        self.default_colors = {
            0: "#E74C3C",  # Red - Reference
            1: "#3498DB",  # Blue - Non-reference
            2: "#2ECC71",  # Green
            3: "#F39C12",  # Orange
            4: "#9B59B6",  # Purple
            5: "#1ABC9C",  # Teal
            6: "#E67E22",  # Dark Orange
            7: "#34495E",  # Dark Blue-Gray
            8: "#F1C40F",  # Yellow
            9: "#E91E63",  # Pink
            "UNK": "#808080"  # Unknown/Gray
        }
    
    def discover_rfmix_files(self) -> Dict[str, str]:
        """
        Discover RFMix .msp.tsv files in the directory.
        
        Returns:
            Dictionary mapping chromosome names to file paths
        """
        msp_files = list(self.rfmix_dir.glob("*.msp.tsv"))
        
        if not msp_files:
            raise FileNotFoundError(f"No .msp.tsv files found in {self.rfmix_dir}")
        
        chr_files = {}
        
        for file_path in msp_files:
            filename = file_path.name
            
            # Extract chromosome from filename
            # Handle patterns like: rfmix_chrSL2.50ch01.msp.tsv
            base_name = filename.replace('.msp.tsv', '')
            chr_match = re.search(r'chr([^.]+)', base_name)
            
            if chr_match:
                chromosome = chr_match.group(1)
                chr_files[chromosome] = str(file_path)
        
        print(f"Discovered {len(chr_files)} chromosome files:")
        for chr_name, file_path in sorted(chr_files.items()):
            print(f"  {chr_name}: {Path(file_path).name}")
        
        return chr_files
    
    def parse_msp_file(self, file_path: str) -> Tuple[List[str], pd.DataFrame]:
        """
        Parse a single .msp.tsv file to extract sample names and data.
        
        Args:
            file_path: Path to .msp.tsv file
            
        Returns:
            Tuple of (sample_names, dataframe)
        """
        try:
            with open(file_path, 'r') as f:
                lines = f.readlines()
            
            # Find header line and extract sample information
            sample_names = []
            header_line = None
            data_start = 0
            
            for i, line in enumerate(lines):
                line = line.strip()
                if line.startswith('#Subpopulation order'):
                    continue
                elif line.startswith('#chm'):
                    header_line = line
                    data_start = i + 1
                    break
                elif line.startswith('#') or not line:
                    continue
                else:
                    # No header found, assume first non-comment line is data
                    data_start = i
                    break
            
            if header_line:
                # Parse header to extract sample names
                header_parts = header_line.replace('#', '').split('\t')
                
                # Skip the first 6 columns (chm, spos, epos, sgpos, egpos, n_snps)
                sample_columns = header_parts[6:] if len(header_parts) > 6 else []
                
                # Extract unique sample names (remove .0, .1 suffixes for haplotypes)
                seen_samples = set()
                for col in sample_columns:
                    # Extract sample name from full path and remove haplotype suffix
                    sample_path = col.strip()
                    sample_name = os.path.basename(sample_path)
                    
                    # Remove haplotype suffix (.0 or .1)
                    if sample_name.endswith('.0') or sample_name.endswith('.1'):
                        sample_name = sample_name[:-2]
                    
                    if sample_name not in seen_samples:
                        sample_names.append(sample_name)
                        seen_samples.add(sample_name)
            
            # Read data lines
            data_rows = []
            for line in lines[data_start:]:
                line = line.strip()
                if not line or line.startswith('#'):
                    continue
                
                parts = line.split('\t')
                if len(parts) >= 6:  # Ensure we have at least the basic columns
                    data_rows.append(parts)
            
            if not data_rows:
                return [], pd.DataFrame()
            
            # Create DataFrame with flexible column handling
            max_cols = max(len(row) for row in data_rows)
            
            # Create column names
            base_cols = ['chm', 'spos', 'epos', 'sgpos', 'egpos', 'n_snps']
            sample_cols = [f'sample_{i}' for i in range(max_cols - 6)]
            all_cols = base_cols + sample_cols
            
            # Pad rows to have consistent length
            padded_rows = []
            for row in data_rows:
                padded_row = row + ['0'] * (max_cols - len(row))
                padded_rows.append(padded_row)
            
            df = pd.DataFrame(padded_rows, columns=all_cols[:max_cols])
            
            # Convert numeric columns
            numeric_cols = ['spos', 'epos', 'sgpos', 'egpos', 'n_snps'] + sample_cols
            for col in numeric_cols:
                if col in df.columns:
                    df[col] = pd.to_numeric(df[col], errors='coerce')
            
            print(f"  Parsed {len(sample_names)} samples from {os.path.basename(file_path)}")
            print(f"  Sample names: {sample_names}")
            
            return sample_names, df
            
        except Exception as e:
            print(f"Error parsing {file_path}: {e}")
            return [], pd.DataFrame()
    
    def rfmix_to_bed(self, chr_files: Dict[str, str]) -> Dict[str, Tuple[str, str]]:
        """
        Convert RFMix .msp.tsv files to BED format for all samples.
        
        Args:
            chr_files: Dictionary mapping chromosomes to file paths
            
        Returns:
            Dictionary mapping sample names to (hap1_bed, hap2_bed) file paths
        """
        print("Converting RFMix to BED format...")
        
        all_sample_data = {}
        sample_names = []
        
        # Process each chromosome file
        for chromosome, file_path in sorted(chr_files.items()):
            print(f"  Processing chromosome {chromosome}...")
            
            samples, df = self.parse_msp_file(file_path)
            
            if df.empty:
                print(f"    Warning: No data found for chromosome {chromosome}")
                continue
            
            if not sample_names:
                sample_names = samples
            
            # Process each sample
            for i, sample_name in enumerate(sample_names):
                if sample_name not in all_sample_data:
                    all_sample_data[sample_name] = {'hap1': [], 'hap2': []}
                
                # Find the columns for this sample (haplotype 0 and 1)
                hap1_col = f'sample_{i*2}' if f'sample_{i*2}' in df.columns else None
                hap2_col = f'sample_{i*2+1}' if f'sample_{i*2+1}' in df.columns else None
                
                if hap1_col and hap2_col:
                    for _, row in df.iterrows():
                        # Create BED entries for each haplotype
                        hap1_entry = {
                            'chm': chromosome,
                            'start': int(row['spos']),
                            'end': int(row['epos']),
                            'ancestry': int(row[hap1_col]) if pd.notna(row[hap1_col]) else 0
                        }
                        
                        hap2_entry = {
                            'chm': chromosome,
                            'start': int(row['spos']),
                            'end': int(row['epos']),
                            'ancestry': int(row[hap2_col]) if pd.notna(row[hap2_col]) else 0
                        }
                        
                        all_sample_data[sample_name]['hap1'].append(hap1_entry)
                        all_sample_data[sample_name]['hap2'].append(hap2_entry)
        
        # Save BED files for each sample
        bed_files = {}
        
        for sample_name, data in all_sample_data.items():
            # Create DataFrames
            hap1_df = pd.DataFrame(data['hap1'])
            hap2_df = pd.DataFrame(data['hap2'])
            
            if hap1_df.empty or hap2_df.empty:
                continue
            
            # Sort by chromosome and position
            hap1_df = hap1_df.sort_values(['chm', 'start'])
            hap2_df = hap2_df.sort_values(['chm', 'start'])
            
            # Save BED files
            hap1_file = self.bed_dir / f"{sample_name}_hap1.bed"
            hap2_file = self.bed_dir / f"{sample_name}_hap2.bed"
            
            hap1_df.to_csv(hap1_file, sep='\t', header=True, index=False)
            hap2_df.to_csv(hap2_file, sep='\t', header=True, index=False)
            
            bed_files[sample_name] = (str(hap1_file), str(hap2_file))
            print(f"  BED files created for {sample_name}")
        
        return bed_files
    
    def bed_to_lap(self, sample_name: str, hap1_file: str, hap2_file: str,
                   custom_colors: Optional[Dict[int, str]] = None) -> str:
        """
        Process BED files for Local Ancestry Plot (Step 2: BED → LAP).
        
        Args:
            sample_name: Sample name
            hap1_file: Path to haplotype 1 BED file
            hap2_file: Path to haplotype 2 BED file
            custom_colors: Custom color mapping
            
        Returns:
            Path to LAP-ready file
        """
        print(f"  Processing BED to LAP for sample {sample_name}...")
        
        # Use custom colors or defaults
        colors = self.default_colors.copy()
        if custom_colors:
            colors.update(custom_colors)
        
        output_lines = []
        
        # Process haplotype 1
        try:
            hap1_df = pd.read_csv(hap1_file, sep='\t')
            
            for _, row in hap1_df.iterrows():
                chm = str(row['chm']).replace('chr', '')
                start = int(row['start'])
                end = int(row['end'])
                ancestry = int(row['ancestry'])
                color = colors.get(ancestry, colors['UNK'])
                
                bed_line = f"{chm}\t{start}\t{end}\tgeom_rect\t{color}\t1"
                output_lines.append(bed_line)
        
        except Exception as e:
            print(f"    Error processing {hap1_file}: {e}")
        
        # Process haplotype 2
        try:
            hap2_df = pd.read_csv(hap2_file, sep='\t')
            
            for _, row in hap2_df.iterrows():
                chm = str(row['chm']).replace('chr', '')
                start = int(row['start'])
                end = int(row['end'])
                ancestry = int(row['ancestry'])
                color = colors.get(ancestry, colors['UNK'])
                
                bed_line = f"{chm}\t{start}\t{end}\tgeom_rect\t{color}\t2"
                output_lines.append(bed_line)
        
        except Exception as e:
            print(f"    Error processing {hap2_file}: {e}")
        
        # Sort by chromosome and position
        def sort_key(line):
            parts = line.split('\t')
            try:
                chm = parts[0]
                pos = int(parts[1])
                # Handle chromosome sorting
                if chm.replace('SL2.50ch', '').isdigit():
                    return (int(chm.replace('SL2.50ch', '')), pos)
                else:
                    return (float('inf'), pos)
            except:
                return (float('inf'), 0)
        
        output_lines.sort(key=sort_key)
        
        # Save LAP file
        lap_file = self.lap_dir / f"{sample_name}.bed"
        with open(lap_file, 'w') as f:
            f.write('\n'.join(output_lines) + '\n')
        
        print(f"    LAP file saved: {lap_file}")
        return str(lap_file)
    
    def create_karyoplot(self, sample_name: str, lap_file: str,
                        custom_colors: Optional[Dict[int, str]] = None,
                        figsize: Tuple[int, int] = (16, 12)) -> str:
        """
        Generate karyoplot from LAP data (Step 3: LAP → Plot).
        
        Args:
            sample_name: Sample name
            lap_file: Path to LAP file
            custom_colors: Custom color mapping
            figsize: Figure size
            
        Returns:
            Path to generated plot
        """
        print(f"  Generating karyoplot for sample {sample_name}...")
        
        # Use custom colors or defaults
        colors = self.default_colors.copy()
        if custom_colors:
            colors.update(custom_colors)
        
        # Read LAP file
        try:
            with open(lap_file, 'r') as f:
                lines = f.readlines()
        except Exception as e:
            print(f"    Error reading {lap_file}: {e}")
            return ""
        
        # Parse data
        data = []
        for line in lines:
            if not line.strip():
                continue
            
            parts = line.strip().split('\t')
            if len(parts) >= 6:
                try:
                    chm = parts[0]
                    start = int(parts[1])
                    end = int(parts[2])
                    geom_type = parts[3]
                    color = parts[4]
                    haplotype = int(parts[5])
                    
                    data.append({
                        'chromosome': chm,
                        'start': start,
                        'end': end,
                        'geom_type': geom_type,
                        'color': color,
                        'haplotype': haplotype
                    })
                except ValueError:
                    continue
        
        if not data:
            print(f"    Warning: No valid data found in {lap_file}")
            return ""
        
        # Convert to DataFrame
        df = pd.DataFrame(data)
        
        # Get unique chromosomes and sort them
        chromosomes = sorted(df['chromosome'].unique(), 
                           key=lambda x: int(x.replace('SL2.50ch', '')) if 'SL2.50ch' in x else float('inf'))
        
        # Create the plot
        fig, ax = plt.subplots(figsize=figsize)
        
        # Define layout parameters
        chr_width = 0.6
        chr_spacing = 1.0
        hap_height = 0.4
        hap_spacing = 0.05
        
        # Calculate chromosome lengths for scaling
        chr_lengths = {}
        for chm in chromosomes:
            chr_data = df[df['chromosome'] == chm]
            if not chr_data.empty:
                chr_lengths[chm] = chr_data['end'].max()
        
        # Normalize chromosome lengths for display
        max_length = max(chr_lengths.values()) if chr_lengths else 1
        scale_factor = 8  # Fixed scale for better visualization
        
        # Plot each chromosome
        for i, chm in enumerate(chromosomes):
            chr_data = df[df['chromosome'] == chm]
            if chr_data.empty:
                continue
            
            x_pos = i * chr_spacing
            chr_length = chr_lengths.get(chm, 1)
            
            # Plot haplotype 1 (top)
            hap1_data = chr_data[chr_data['haplotype'] == 1]
            y_pos_hap1 = hap_height + hap_spacing
            
            for _, row in hap1_data.iterrows():
                start_scaled = (row['start'] / chr_length) * scale_factor
                height_scaled = ((row['end'] - row['start']) / chr_length) * scale_factor
                
                rect = Rectangle((x_pos, y_pos_hap1 + start_scaled), 
                               chr_width, height_scaled,
                               facecolor=row['color'], 
                               edgecolor='white', 
                               linewidth=0.1)
                ax.add_patch(rect)
            
            # Plot haplotype 2 (bottom)
            hap2_data = chr_data[chr_data['haplotype'] == 2]
            y_pos_hap2 = 0
            
            for _, row in hap2_data.iterrows():
                start_scaled = (row['start'] / chr_length) * scale_factor
                height_scaled = ((row['end'] - row['start']) / chr_length) * scale_factor
                
                rect = Rectangle((x_pos, y_pos_hap2 + start_scaled), 
                               chr_width, height_scaled,
                               facecolor=row['color'], 
                               edgecolor='white', 
                               linewidth=0.1)
                ax.add_patch(rect)
            
            # Add chromosome labels
            chr_label = chm.replace('SL2.50ch', 'Chr ')
            ax.text(x_pos + chr_width/2, -0.3, chr_label, 
                   ha='center', va='top', fontsize=9, rotation=45)
        
        # Customize plot
        ax.set_xlim(-0.3, len(chromosomes) * chr_spacing)
        ax.set_ylim(-0.5, scale_factor + 1)
        ax.set_title(f'Local Ancestry Karyoplot - {sample_name}', 
                    fontsize=16, fontweight='bold', pad=20)
        
        # Remove axes
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(False)
        
        # Add legend
        legend_elements = []
        ancestry_labels = {0: 'Reference', 1: 'Non-reference'}
        
        for ancestry, color in colors.items():
            if ancestry != 'UNK' and isinstance(ancestry, int):
                label = ancestry_labels.get(ancestry, f'Ancestry {ancestry}')
                legend_elements.append(plt.Rectangle((0, 0), 1, 1, 
                                                   facecolor=color, 
                                                   label=label))
        
        if legend_elements:
            ax.legend(handles=legend_elements, loc='upper right', 
                     bbox_to_anchor=(1.15, 1), fontsize=10)
        
        # Add haplotype labels
        ax.text(-0.2, hap_height + hap_spacing + scale_factor/2, 'Haplotype 1', 
               rotation=90, va='center', ha='center', fontsize=12, fontweight='bold')
        ax.text(-0.2, scale_factor/2, 'Haplotype 2', 
               rotation=90, va='center', ha='center', fontsize=12, fontweight='bold')
        
        plt.tight_layout()
        
        # Save plot
        plot_file = self.plots_dir / f"{sample_name}_karyoplot.png"
        plt.savefig(plot_file, dpi=300, bbox_inches='tight', facecolor='white')
        plt.close()
        
        print(f"    Karyoplot saved: {plot_file}")
        return str(plot_file)
    
    def run_pipeline(self, 
                    custom_colors: Optional[Dict[int, str]] = None,
                    figsize: Tuple[int, int] = (16, 12)):
        """
        Run the complete rfmix → bed → lap → plot pipeline.
        
        Args:
            custom_colors: Custom color mapping for ancestries
            figsize: Figure size for plots
        """
        print("Starting RFMix Local Ancestry Pipeline: rfmix → bed → lap → plot")
        print("=" * 70)
        
        # Step 1: Discover RFMix files
        chr_files = self.discover_rfmix_files()
        
        if not chr_files:
            raise ValueError("No RFMix files found!")
        
        # Step 2: RFMix to BED conversion
        print("\nStep 1: Converting RFMix files to BED format...")
        bed_files = self.rfmix_to_bed(chr_files)
        
        if not bed_files:
            raise ValueError("No BED files generated!")
        
        plot_files = []
        
        # Process each sample
        for sample_name, (hap1_file, hap2_file) in bed_files.items():
            print(f"\nProcessing sample: {sample_name}")
            
            # Step 3: BED to LAP conversion
            lap_file = self.bed_to_lap(sample_name, hap1_file, hap2_file, custom_colors)
            
            if not lap_file:
                print(f"  Warning: Failed to create LAP file for {sample_name}")
                continue
            
            # Step 4: Generate karyoplot
            plot_file = self.create_karyoplot(sample_name, lap_file, custom_colors, figsize)
            
            if plot_file:
                plot_files.append(plot_file)
        
        print(f"\nPipeline complete! Generated {len(plot_files)} karyoplots:")
        for plot_file in plot_files:
            print(f"  - {plot_file}")
        
        print(f"\nAll outputs saved to: {self.output_dir}")
        
        return plot_files


def main():
    """Main function to run the script from command line."""
    parser = argparse.ArgumentParser(
        description="Visualize local ancestry from RFMix output files using rfmix→bed→lap→plot pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic usage
  python rfmix_local_ancestry_viz.py --rfmix_dir ./rfmix_output
  
  # Custom colors
  python rfmix_local_ancestry_viz.py --rfmix_dir ./rfmix_output --colors 0:#ff0000 1:#0000ff
        """
    )
    
    parser.add_argument('--rfmix_dir', required=True,
                       help='Directory containing RFMix output files (.msp.tsv)')
    
    parser.add_argument('--output_dir', default='local_ancestry_plots',
                       help='Output directory for plots and data (default: local_ancestry_plots)')
    
    parser.add_argument('--figsize', nargs=2, type=int, default=[16, 12],
                       help='Figure size as width height (default: 16 12)')
    
    parser.add_argument('--colors', nargs='+', 
                       help='Custom colors as ancestry:color pairs (e.g., 0:#ff0000 1:#0000ff)')
    
    args = parser.parse_args()
    
    # Parse custom colors
    custom_colors = {}
    if args.colors:
        for color_spec in args.colors:
            if ':' in color_spec:
                ancestry_str, color = color_spec.split(':', 1)
                try:
                    ancestry = int(ancestry_str)
                    custom_colors[ancestry] = color
                except ValueError:
                    print(f"Warning: Invalid ancestry number '{ancestry_str}'. Must be integer.")
            else:
                print(f"Warning: Invalid color specification '{color_spec}'. Use format 'ancestry:color'")
    
    # Create visualizer and run pipeline
    try:
        visualizer = RFMixLocalAncestryVisualizer(args.rfmix_dir, args.output_dir)
        
        plot_files = visualizer.run_pipeline(
            custom_colors=custom_colors if custom_colors else None,
            figsize=tuple(args.figsize)
        )
        
        print(f"\n🎉 Successfully generated {len(plot_files)} karyoplots!")
        
    except Exception as e:
        print(f"Error: {e}")
        import traceback
        traceback.print_exc()
        return 1
    
    return 0


if __name__ == "__main__":
    exit(main())