import pandas as pd
import requests
from io import StringIO

# Step 1: Download SGN marker data (SNP ID + genetic position)
def fetch_sgn_markers():
    url = "https://solgenomics.net/search/markers/markersearch.pl"
    params = {
        'w822_submit': 'Search',
        'w822_mapped': 'on',
        'w822_nametype': 'starts with',
        'w822_chromos': 'Any',
        'w822_confs': '-1',
        'w822_colls': 'Any',
        'w822_species': 'Tomato',
        'w822_protos': 'Any',
        'w822_text': 'yes'
    }
    response = requests.get(url, params=params)
    response.raise_for_status()
    sgn_df = pd.read_csv(StringIO(response.text), sep="\t")
    sgn_df = sgn_df[["marker", "position"]].rename(columns={
        "marker": "SNP_ID",
        "position": "cM_Position"
    })
    return sgn_df

# Step 2: Load local SNP-to-base-pair file (TSV masquerading as .xls)
def load_physical_positions(filepath):
    colnames = ["chrom", "src", "type", "start", "end", "dot1", "strand", "dot2", "marker"]
    df = pd.read_csv(filepath, sep="\t", names=colnames)
    df = df[["marker", "start", "chrom"]].rename(columns={
        "marker": "SNP_ID",
        "start": "BP_Position",
        "chrom": "Chromosome"
    })
    return df

# Step 3: Generate PLINK format genetic map with proper sorting
def generate_plink_genetic_map(physical_file, output_file):
    print("Fetching SGN marker data...")
    sgn_df = fetch_sgn_markers()
    print("SGN DataFrame headers:", sgn_df.columns.tolist())
    
    print("Loading physical position data from:", physical_file)
    bp_df = load_physical_positions(physical_file)
    print("Physical DataFrame headers:", bp_df.columns.tolist())

    print("Merging datasets...")
    merged = pd.merge(sgn_df, bp_df, on="SNP_ID", how="inner")
    print("Merged DataFrame headers:", merged.columns.tolist())

    # Keep original chromosome names to match VCF files
    print("Original chromosome names:", merged["Chromosome"].unique())
    
    # Clean and validate data
    merged = merged.dropna(subset=['BP_Position', 'cM_Position'])
    merged["BP_Position"] = merged["BP_Position"].astype(int)
    merged["cM_Position"] = pd.to_numeric(merged["cM_Position"], errors='coerce')
    merged = merged.dropna(subset=['cM_Position'])
    
    # Remove duplicates - keep the first occurrence
    merged = merged.drop_duplicates(subset=['Chromosome', 'BP_Position'], keep='first')
    
    print("Generating PLINK format genetic maps...")
    
    # Generate overall genetic map in PLINK format
    all_chromosomes = []
    
    for chrom in sorted(merged["Chromosome"].unique()):
        print(f"Processing chromosome {chrom}...")
        chrom_df = merged[merged["Chromosome"] == chrom].copy()
        
        if len(chrom_df) < 2:
            print(f"Warning: Chromosome {chrom} has insufficient markers, skipping...")
            continue
        
        # CRITICAL: Sort by BP_Position first, then by cM_Position
        # This ensures ascending order for BEAGLE
        chrom_df = chrom_df.sort_values(['BP_Position', 'cM_Position']).reset_index(drop=True)
        
        # Check for and fix any cM position inconsistencies
        # Ensure cM positions are monotonically increasing with BP positions
        prev_cm = -1
        for i in range(len(chrom_df)):
            current_cm = chrom_df.loc[i, 'cM_Position']
            if current_cm < prev_cm:
                # If cM position decreases, set it to previous value
                chrom_df.loc[i, 'cM_Position'] = prev_cm
            prev_cm = chrom_df.loc[i, 'cM_Position']
        
        # Generate unique SNP IDs if missing
        chrom_df['SNP_ID_clean'] = chrom_df['SNP_ID'].fillna(
            chrom + '_' + chrom_df['BP_Position'].astype(str)
        )
        
        # Create PLINK format: chromosome, snp_id, cM_position, bp_position
        plink_df = pd.DataFrame({
            'CHROM': chrom,
            'SNP': chrom_df['SNP_ID_clean'],
            'CM': chrom_df['cM_Position'],
            'BP': chrom_df['BP_Position']
        })
        
        # Final validation - ensure positions are in ascending order
        if not plink_df['BP'].is_monotonic_increasing:
            print(f"Warning: BP positions not monotonic for {chrom}, re-sorting...")
            plink_df = plink_df.sort_values('BP').reset_index(drop=True)
        
        if not plink_df['CM'].is_monotonic_increasing:
            print(f"Warning: cM positions not monotonic for {chrom}, fixing...")
            # Make cM positions monotonic
            plink_df['CM'] = plink_df['CM'].cummax()
        
        print(f"Chromosome {chrom}: {len(plink_df)} markers")
        print(f"  BP range: {plink_df['BP'].min()} - {plink_df['BP'].max()}")
        print(f"  cM range: {plink_df['CM'].min()} - {plink_df['CM'].max()}")
        
        # Save individual chromosome file
        chrom_num = chrom.replace('SL2.50ch', '').lstrip('0') or '0'
        chrom_file = f"tomato_genetic_map_chrom{chrom_num}.txt"
        print(f"Saving {chrom_file}...")
        
        # PLINK format: no header, tab separated
        plink_df.to_csv(chrom_file, sep="\t", index=False, header=False)
        print(f"✅ {chrom_file} saved with {len(plink_df)} markers.")
        
        # Add to overall dataset
        all_chromosomes.append(plink_df)
    
    # Combine all chromosomes
    if all_chromosomes:
        final_df = pd.concat(all_chromosomes, ignore_index=True)
        
        print(f"Saving overall genetic map to {output_file}...")
        # Sort the final dataframe by chromosome and position
        final_df = final_df.sort_values(['CHROM', 'BP']).reset_index(drop=True)
        
        # PLINK format: no header
        final_df.to_csv(output_file, sep="\t", index=False, header=False)
        print(f"✅ {output_file} saved with {len(final_df)} total markers.")
        
        # Show sample of the output
        print("Sample of generated genetic map:")
        print(final_df.head(10))
        print("Unique chromosomes in genetic map:", sorted(final_df['CHROM'].unique()))
        
        # Validate final output
        print("\nValidation:")
        for chrom in final_df['CHROM'].unique():
            chrom_data = final_df[final_df['CHROM'] == chrom]
            bp_monotonic = chrom_data['BP'].is_monotonic_increasing
            cm_monotonic = chrom_data['CM'].is_monotonic_increasing
            print(f"  {chrom}: BP monotonic={bp_monotonic}, cM monotonic={cm_monotonic}")
    else:
        print("❌ No valid chromosomes found!")

# Step 4: Generate RFMix format (for your pipeline) - CORRECTED
def generate_rfmix_genetic_map(physical_file, rfmix_output_file):
    print("Generating RFMix format genetic map...")
    sgn_df = fetch_sgn_markers()
    bp_df = load_physical_positions(physical_file)
    merged = pd.merge(sgn_df, bp_df, on="SNP_ID", how="inner")
    
    # Clean and validate data
    merged = merged.dropna(subset=['BP_Position', 'cM_Position'])
    merged["BP_Position"] = merged["BP_Position"].astype(int)
    merged["cM_Position"] = pd.to_numeric(merged["cM_Position"], errors='coerce')
    merged = merged.dropna(subset=['cM_Position'])
    
    # Keep original chromosome names (SL2.50ch format)
    print("Original chromosome names in data:", sorted(merged["Chromosome"].unique()))
    
    # Remove duplicates and sort properly
    merged = merged.drop_duplicates(subset=['Chromosome', 'BP_Position'], keep='first')
    merged = merged.sort_values(['Chromosome', 'BP_Position']).reset_index(drop=True)
    
    # RFMix format: chromosome, bp_position, cM_position (no header)
    # Keep original chromosome format to match VCF
    rfmix_df = pd.DataFrame({
        'CHROM': merged['Chromosome'],  # Keep original format like SL2.50ch07
        'BP': merged['BP_Position'],
        'CM': merged['cM_Position']
    })
    
    print(f"Saving RFMix genetic map to {rfmix_output_file}...")
    rfmix_df.to_csv(rfmix_output_file, sep="\t", index=False, header=False)
    print(f"✅ {rfmix_output_file} saved with {len(rfmix_df)} markers.")
    print("Chromosomes in RFMix map:", sorted(rfmix_df['CHROM'].unique()))
    
    # Show sample data for each chromosome
    print("\nSample data per chromosome:")
    for chrom in sorted(rfmix_df['CHROM'].unique()):
        chrom_data = rfmix_df[rfmix_df['CHROM'] == chrom]
        print(f"  {chrom}: {len(chrom_data)} markers, BP range: {chrom_data['BP'].min()}-{chrom_data['BP'].max()}")
# Example usage
if __name__ == "__main__":
    # Generate PLINK format for BEAGLE
    generate_plink_genetic_map(
        physical_file="./SL2.50_solCAP.ITAG2.4.xls",
        output_file="../tomato_genetic_map_plink.txt"
    )
    
    # Generate RFMix format
    generate_rfmix_genetic_map(
        physical_file="./SL2.50_solCAP.ITAG2.4.xls",
        rfmix_output_file="../tomato_genetic_map_rfmix.txt"
    )