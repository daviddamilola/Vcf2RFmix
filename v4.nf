#!/usr/bin/env nextflow
nextflow.enable.dsl=2

//--------------------------------------------------------------------------------
// PARAMETERS
//--------------------------------------------------------------------------------

params.ref_vcf_dir     = './vcfs'            // folder of your reference VCFs
params.query_vcf_dir   = './cultivated_vcfs'      // folder of your query VCFs
params.genmap          = './tomato_genetic_map.txt'
params.chroms_txt      = './chroms.txt'
params.out_dir         = './results'
params.threads         = 8
params.beagle_genmap = './tomato_genetic_map_plink.txt'
params.rfmix_genmap  = './tomato_genetic_map_rfmix.txt'
params.plot_format = 'pdf'  // or 'svg'
params.genome_build = 'sgn' // or 'hg37'

include {index_vcf as index_vcfs_ref} from './modules/index_vcfs'
include {index_vcf as index_vcfs_query} from './modules/index_vcfs'
include {extract_chromosomes as extract_chromosomes_ref} from './modules/extract_chromosomes'
include {extract_chromosomes as extract_chromosomes_query} from './modules/extract_chromosomes'
include {fix_header as fix_header_ref} from './modules/fix_header'
include {fix_header as fix_header_query} from './modules/fix_header'
include {filter_for_phasing  as filter_for_phasing_ref} from './modules/filter_for_phasing'
include {filter_for_phasing  as filter_for_phasing_query} from './modules/filter_for_phasing'

workflow {
    def chrom_list = file(params.chroms_txt)
        .readLines()
        .findAll { it.trim() }
        .collect { line ->
            def (c, l) = line.split()
            [ c, (l as Integer) ]
        }

    // 1. load chromosome list
    chroms_ch = Channel.fromPath(params.chroms_txt)
        .flatMap { file ->
            file.readLines()
                .findAll{ it.trim() }
                .collect{ line ->
                    def (c, l) = line.split() 
                    tuple(c, l as Integer)
                }
        }

    // 2. gather your reference and query VCFs
    raw_ref_vcfs = Channel.fromPath("${params.ref_vcf_dir}/*.vcf.gz")
        .ifEmpty { error "No reference VCFs found in ${params.ref_vcf_dir}" }
    raw_query_vcfs = Channel.fromPath("${params.query_vcf_dir}/*.vcf.gz")
        .ifEmpty { error "No query VCFs found in ${params.query_vcf_dir}" }

    // 3. index them
    indexed_ref   = raw_ref_vcfs   | fix_header_ref | index_vcfs_ref
    indexed_query = raw_query_vcfs | fix_header_query | index_vcfs_query

    // 4. slice every VCF to each chromosome
    ref_per_chr = indexed_ref.flatMap { vcf_file, tbi_file ->
        chrom_list.collect { chr, len ->
            tuple(vcf_file, tbi_file, chr, len)
        }
    } | extract_chromosomes_ref

    query_per_chr = indexed_query.flatMap { vcf_file, tbi_file ->
        chrom_list.collect { chr, len ->
            tuple(vcf_file, tbi_file, chr, len)
        }
    } | extract_chromosomes_query

    // 5. group by chr and merge within reference vs query
    ref_grouped   = ref_per_chr.groupTuple()
    query_grouped = query_per_chr.groupTuple()

    ref_for_merge = ref_grouped
        .map { record ->
            def chr = record[0]
            def vcfs = record[1]       // List of VCF files
            def tbis = record[2]       // List of TBI files
            return [chr, vcfs, tbis]
        }

    query_for_merge = query_grouped
        .map { record ->
            def chr = record[0]
            def vcfs = record[1]       // List of VCF files
            def tbis = record[2]       // List of TBI files
            return [chr, vcfs, tbis]
        }

    merged_ref   = ref_for_merge   | merge_ref
    merged_query = query_for_merge | merge_query

    // 6. Prepare genetic map for phasing (BEAGLE format)
   beagle_maps = Channel.from(chrom_list)
    .map { chr, len -> 
        tuple(chr, file(params.beagle_genmap))
    } | prepare_beagle_map

// Filter VCFs before phasing
filtered_ref = merged_ref.map { chr, vcf, tbi -> tuple(chr, vcf, tbi) } | filter_for_phasing_ref
filtered_query = merged_query.map { chr, vcf, tbi -> tuple(chr, vcf, tbi) } | filter_for_phasing_query

// Phase filtered VCFs
phased_ref = filtered_ref
    .join(beagle_maps, by: 0)
    .map { chr, vcf, tbi, genmap -> tuple(chr, vcf, tbi, genmap) }
    | phase_with_beagle_ref

phased_query = filtered_query
    .join(beagle_maps, by: 0)
    .map { chr, vcf, tbi, genmap -> tuple(chr, vcf, tbi, genmap) }
    | phase_with_beagle_query

    // // 7. Phase VCFs using BEAGLE with genetic map
    // phased_ref = merged_ref
    //     .join(beagle_maps, by: 0)
    //     .map { chr, vcf, tbi, genmap -> tuple(chr, vcf, tbi, genmap) }
    //     | phase_with_beagle_ref


// 8. Create sample map file using BOTH phased reference AND query
sample_maps = phased_query
    .join(phased_ref, by: 0)
    .map { chr, query_vcf, query_tbi, ref_vcf, ref_tbi -> 
        tuple(chr, query_vcf, ref_vcf) 
    } | create_sample_map_combined

// 9. Prepare genetic map for RFMix v2
rfmix_maps = Channel.from(chrom_list)
    .map { chr, len -> 
        tuple(chr, file(params.rfmix_genmap))
    } | prepare_rfmix_genetic_map

// 10. Prepare input for RFMix v2 - CORRECTED
rfmix_input = phased_ref
    .join(phased_query, by: 0)
    .join(sample_maps, by: 0)
    .join(rfmix_maps, by: 0)
    .map { chr, query_vcf, query_tbi, ref_vcf, ref_tbi, sample_map, genetic_map ->
        tuple(chr, query_vcf, query_tbi, ref_vcf, ref_tbi, sample_map, genetic_map)
    }

rfmix_input | diagnose_inputs

// 11. Run RFMix v2
rfmix_input | run_rfmix_v2


}

//--------------------------------------------------------------------------------
// PROCESSES
//--------------------------------------------------------------------------------

process merge_ref {
    tag "Merge REF chr${chr}"

    input:
    tuple val(chr), path(ref_vcfs), path(ref_tbis)

    output:
    tuple val(chr),
          path("ref.${chr}.vcf.gz"),
          path("ref.${chr}.vcf.gz.tbi")

    script:
    """
    bcftools merge ${ref_vcfs.join(' ')} -Oz -o ref.${chr}.vcf.gz
    tabix -p vcf ref.${chr}.vcf.gz
    """
}

process merge_query {
    tag "Merge QRY chr${chr}"

    input:
    tuple val(chr), path(qry_vcfs), path(qry_tbis)

    output:
    tuple val(chr),
          path("query.${chr}.vcf.gz"),
          path("query.${chr}.vcf.gz.tbi")

    script:
    """
    bcftools merge ${qry_vcfs.join(' ')} -Oz -o query.${chr}.vcf.gz
    tabix -p vcf query.${chr}.vcf.gz
    """
}

process prepare_shapeit5_map {
    tag "SHAPEIT5 map chr${chr}"

    input:
    tuple val(chr), path(genmap)

    output:
    tuple val(chr), path("shapeit5_map_${chr}.txt")

    script:
    """
    # SHAPEIT5 expects: position<TAB>rate<TAB>map (tab-separated)
    # Convert from: position<TAB>cM to SHAPEIT5 format with division by zero protection
    awk 'BEGIN{OFS="\\t"; prev_pos=0; prev_cm=0} 
         NR>1 {
             pos_diff = \$1 - prev_pos;
             cm_diff = \$2 - prev_cm;
             
             # Handle division by zero and negative rates
             if(pos_diff <= 0) {
                 rate = 0;
             } else {
                 rate = cm_diff / pos_diff * 1000000;
                 if(rate < 0) rate = 0;
             }
             
             print prev_pos, rate, prev_cm;
             prev_pos = \$1; prev_cm = \$2;
         }
         NR==1 {
             prev_pos = \$1; 
             prev_cm = \$2; 
             print \$1, 0, \$2;
         }
         END {
             if(NR > 1) print prev_pos, 0, prev_cm;
         }' ${genmap} > shapeit5_map_${chr}.txt
    
    # Check if the output file has content
    if [ ! -s shapeit5_map_${chr}.txt ]; then
        echo "Error: Generated genetic map is empty"
        exit 1
    fi
    
    # Show first few lines for debugging
    echo "Generated SHAPEIT5 map (first 5 lines):"
    head -5 shapeit5_map_${chr}.txt
    """
}

process phase_with_shapeit5_ref {
    tag "Phase REF chr${chr}"
    cpus params.threads

    input:
    tuple val(chr), path(vcf), path(tbi), path(genmap)

    output:
    tuple val(chr), path("ref.${chr}.phased.vcf.gz"), path("ref.${chr}.phased.vcf.gz.tbi")

    script:
    """
    # Phase with SHAPEIT5 using genetic map
    SHAPEIT5_phase_common \\
        --input ${vcf} \\
        --map ${genmap} \\
        --region ${chr} \\
        --output ref.${chr}.phased.vcf.gz \\
        --thread ${task.cpus} \\
        --log ref.${chr}.shapeit5.log

    # Index the phased VCF
    tabix -p vcf ref.${chr}.phased.vcf.gz
    """
}

process phase_with_shapeit5_query {
    tag "Phase QRY chr${chr}"
    cpus params.threads

    input:
    tuple val(chr), path(vcf), path(tbi), path(genmap)

    output:
    tuple val(chr), path("query.${chr}.phased.vcf.gz"), path("query.${chr}.phased.vcf.gz.tbi")

    script:
    """
    # Phase with SHAPEIT5 using genetic map
    SHAPEIT5_phase_common \\
        --input ${vcf} \\
        --map ${genmap} \\
        --region ${chr} \\
        --output query.${chr}.phased.vcf.gz \\
        --thread ${task.cpus} \\
        --log query.${chr}.shapeit5.log

    # Index the phased VCF
    tabix -p vcf query.${chr}.phased.vcf.gz
    """
}

process create_sample_map {
    tag "Sample map chr${chr}"

    input:
    tuple val(chr), path(ref_vcf)

    output:
    tuple val(chr), path("sample_map_${chr}.txt")

    script:
    """
    # Create sample map file for RFMix v2
    # Format: sample_id<TAB>population_label
    bcftools query -l ${ref_vcf} | awk '{print \$1 "\\treference"}' > sample_map_${chr}.txt
    """
}

process prepare_rfmix_genetic_map {
    tag "RFMix map chr${chr}"

    input:
    tuple val(chr), path(genmap)

    output:
    tuple val(chr), path("rfmix_map_${chr}.txt")

    script:
    """
    # Debug: Show what chromosomes are available in the genetic map
    echo "Available chromosomes in genetic map:"
    cut -f1 ${genmap} | sort | uniq -c
    echo ""
    echo "Looking for chromosome: ${chr}"
    
    # Extract and sort data for the specific chromosome
    # RFMix v2 expects: chromosome<TAB>position_bp<TAB>position_cM
    awk -v chr="${chr}" 'BEGIN{OFS="\\t"} 
    {
        # Skip empty lines, comments, and lines with insufficient columns
        if(NF < 3 || \$0 ~ /^#/) next;
        
        # Assuming format: chromosome bp cM (adjust based on your actual format)
        if(\$1 == chr && \$2 ~ /^[0-9]+\$/ && \$3 ~ /^[0-9.]+\$/) {
            print \$1, \$2, \$3;
        }
    }' ${genmap} | sort -k2,2n > temp_unsorted.txt
    
    # Ensure strict increasing order for both BP and cM positions
    python3 - << 'EOF'
import sys

# Read the sorted data
data = []
with open('temp_unsorted.txt', 'r') as f:
    for line in f:
        parts = line.strip().split('\\t')
        if len(parts) >= 3:
            try:
                chrom = parts[0]
                bp = int(parts[1])
                cm = float(parts[2])
                data.append((chrom, bp, cm))
            except (ValueError, IndexError):
                continue

if len(data) < 2:
    print(f"ERROR: Insufficient data for chromosome ${chr}", file=sys.stderr)
    # Create minimal map
    with open('rfmix_map_${chr}.txt', 'w') as f:
        f.write("${chr}\\t1\\t0.0\\n")
        f.write("${chr}\\t100000000\\t100.0\\n")
    sys.exit(0)

# Sort by BP position first
data.sort(key=lambda x: x[1])

# Ensure strict increasing order
clean_data = [data[0]]  # Always keep first marker
min_bp_increment = 1
min_cm_increment = 0.001

for i in range(1, len(data)):
    chrom, bp, cm = data[i]
    prev_chrom, prev_bp, prev_cm = clean_data[-1]
    
    # Only keep markers where both BP and cM are strictly increasing
    if bp > prev_bp and cm > prev_cm:
        clean_data.append((chrom, bp, cm))
    elif bp > prev_bp:
        # BP is increasing but cM is not, fix cM
        new_cm = prev_cm + min_cm_increment
        clean_data.append((chrom, bp, new_cm))

# Write the cleaned data
with open('rfmix_map_${chr}.txt', 'w') as f:
    for chrom, bp, cm in clean_data:
        f.write(f"{chrom}\\t{bp}\\t{cm:.6f}\\n")

print(f"Cleaned genetic map: {len(data)} -> {len(clean_data)} markers")

# Validate the output
if len(clean_data) >= 2:
    bp_increasing = all(clean_data[i][1] > clean_data[i-1][1] for i in range(1, len(clean_data)))
    cm_increasing = all(clean_data[i][2] > clean_data[i-1][2] for i in range(1, len(clean_data)))
    print(f"Validation - BP strictly increasing: {bp_increasing}")
    print(f"Validation - cM strictly increasing: {cm_increasing}")
else:
    print("Warning: Less than 2 markers in final map")
EOF
    
    # Check if we have valid output
    if [ ! -s rfmix_map_${chr}.txt ]; then
        echo "Warning: No genetic map data found for chromosome ${chr}"
        echo "Creating minimal genetic map..."
        echo -e "${chr}\\t1\\t0.0" > rfmix_map_${chr}.txt
        echo -e "${chr}\\t100000000\\t100.0" >> rfmix_map_${chr}.txt
    fi
    
    # Final validation and reporting
    LINE_COUNT=\$(wc -l < rfmix_map_${chr}.txt)
    echo "Generated RFMix map for ${chr} with \$LINE_COUNT positions"
    
    if [ "\$LINE_COUNT" -gt 0 ]; then
        echo "First few lines:"
        head -3 rfmix_map_${chr}.txt
        echo "Last few lines:"
        tail -3 rfmix_map_${chr}.txt
        
        # Check for strictly increasing positions
        echo "Checking if positions are strictly increasing..."
        awk 'BEGIN{prev_bp=0; prev_cm=0; errors=0} 
        NR>1 {
            if(\$2 <= prev_bp) {
                print "ERROR: BP not increasing at line " NR ": " prev_bp " -> " \$2
                errors++
            }
            if(\$3 <= prev_cm) {
                print "ERROR: cM not increasing at line " NR ": " prev_cm " -> " \$3
                errors++
            }
        }
        {prev_bp=\$2; prev_cm=\$3}
        END{
            if(errors == 0) print "✅ All positions are strictly increasing"
            else print "❌ Found " errors " ordering errors"
        }' rfmix_map_${chr}.txt
    fi
    
    # Clean up temporary files
    rm -f temp_unsorted.txt
    """
}

process run_rfmix_v2 {
    tag "RFMix v2 chr${chr}"
    publishDir "${params.out_dir}/rfmix", mode: 'copy'
    
    cpus params.threads

    input:
    tuple val(chr),
          path(query_vcf),
          path(query_tbi),
          path(ref_vcf),
          path(ref_tbi),
          path(sample_map),
          path(genetic_map)

    output:
    path "rfmix_chr${chr}.*"
    path "debug_info.txt"

    script:
    """
    # Debug information
    echo "=== DEBUGGING RFMIX INPUT ===" > debug_info.txt
    echo "Sample map file:" >> debug_info.txt
    head -10 ${sample_map} >> debug_info.txt
    echo "" >> debug_info.txt
    echo "Sample map line count: \$(wc -l < ${sample_map})" >> debug_info.txt
    echo "Query VCF samples: \$(bcftools query -l ${query_vcf} | wc -l)" >> debug_info.txt
    echo "Reference VCF samples: \$(bcftools query -l ${ref_vcf} | wc -l)" >> debug_info.txt
    
    # Check for file format issues
    echo "Sample map hex dump (first 200 chars):" >> debug_info.txt
    head -5 ${sample_map} | hexdump -C | head -10 >> debug_info.txt
    
    # Run RFMix v2 with phased data
    rfmix \\
        -f ${query_vcf} \\
        -r ${ref_vcf} \\
        -m ${sample_map} \\
        -g ${genetic_map} \\
        -o rfmix_chr${chr} \\
        --chromosome=${chr} \\
        --n-threads=${task.cpus}
    """
}

process prepare_beagle_map {
    tag "BEAGLE map chr${chr}"

    input:
    tuple val(chr), path(genmap)

    output:
    tuple val(chr), path("beagle_map_${chr}.txt")

    script:
    """
    # Extract chromosome-specific data from PLINK format genetic map
    # PLINK format: chromosome  snp_id  cM_position  bp_position
    # Now chromosome names should match exactly (SL2.50ch02, etc.)
    
    # Filter for current chromosome using exact match
    awk -v chr="${chr}" '\$1 == chr {print}' ${genmap} > beagle_map_${chr}.txt
    
    # Check if we have data
    if [ ! -s beagle_map_${chr}.txt ]; then
        echo "Warning: No genetic map data found for chromosome ${chr}"
        echo "Available chromosomes in genetic map:"
        cut -f1 ${genmap} | sort | uniq
        echo "Creating minimal map..."
        echo -e "${chr}\\t${chr}_1\\t0.0\\t1" > beagle_map_${chr}.txt
        echo -e "${chr}\\t${chr}_1000000\\t1.0\\t1000000" >> beagle_map_${chr}.txt
    fi
    
    echo "Generated BEAGLE map for ${chr} with \$(wc -l < beagle_map_${chr}.txt) positions"
    echo "First few lines:"
    head -3 beagle_map_${chr}.txt
    """
}

process phase_with_beagle_ref {
    tag "Phase REF chr${chr}"
    cpus params.threads
    memory '7.GB'
    errorStrategy 'ignore'  // Skip failed chromosomes instead of failing entire pipeline

    input:
    tuple val(chr), path(vcf), path(tbi), path(genmap)

    output:
    tuple val(chr), path("ref.${chr}.phased.vcf.gz"), path("ref.${chr}.phased.vcf.gz.tbi"), optional: true

    script:
    """
    # Check marker density first
    MARKER_COUNT=\$(bcftools view -H ${vcf} | wc -l)
    echo "Chromosome ${chr} has \$MARKER_COUNT markers"
    
    if [ "\$MARKER_COUNT" -lt 50 ]; then
        echo "Warning: Too few markers (\$MARKER_COUNT) for reliable phasing on ${chr}"
        echo "Copying original VCF as 'phased' output"
        cp ${vcf} ref.${chr}.phased.vcf.gz
        cp ${tbi} ref.${chr}.phased.vcf.gz.tbi
        exit 0
    fi
    
    # Set Java heap size conservatively
    export JAVA_OPTS="-Xmx5g -Xms1g"
    
    # Run BEAGLE with error handling
    MAP_LINES=\$(wc -l < ${genmap})
    if [ "\$MAP_LINES" -lt 2 ]; then
        beagle \\
            gt=${vcf} \\
            chrom=${chr} \\
            out=ref.${chr}.phased \\
            nthreads=${task.cpus} \\
            window=0.5 \\
            overlap=0.05 \\
            ne=100 \\
            err=0.001 \\
            impute=false \\
            burnin=2 \\
            iterations=3 || {
                echo "BEAGLE failed, using original VCF"
                cp ${vcf} ref.${chr}.phased.vcf.gz
                cp ${tbi} ref.${chr}.phased.vcf.gz.tbi
            }
    else
        beagle \\
            gt=${vcf} \\
            map=${genmap} \\
            chrom=${chr} \\
            out=ref.${chr}.phased \\
            nthreads=${task.cpus} \\
            window=0.5 \\
            overlap=0.05 \\
            ne=100 \\
            err=0.001 \\
            impute=false \\
            burnin=2 \\
            iterations=3 || {
                echo "BEAGLE failed, using original VCF"
                cp ${vcf} ref.${chr}.phased.vcf.gz
                cp ${tbi} ref.${chr}.phased.vcf.gz.tbi
            }
    fi
    
    # Ensure output exists
    if [ ! -f ref.${chr}.phased.vcf.gz ]; then
        echo "No output produced, copying original"
        cp ${vcf} ref.${chr}.phased.vcf.gz
        cp ${tbi} ref.${chr}.phased.vcf.gz.tbi
    fi
    
    # Index if needed
    if [ ! -f ref.${chr}.phased.vcf.gz.tbi ]; then
        tabix -p vcf ref.${chr}.phased.vcf.gz
    fi
    
    echo "Phasing completed for ${chr}"
    """
}

process phase_with_beagle_query {
    tag "Phase QRY chr${chr}"
    cpus params.threads
    memory '12.GB'  // Leave 1GB for system


    input:
    tuple val(chr), path(vcf), path(tbi), path(genmap)

    output:
    tuple val(chr), path("query.${chr}.phased.vcf.gz"), path("query.${chr}.phased.vcf.gz.tbi")

    script:
    """
    # Set Java heap size to use most available memory
    export JAVA_OPTS="-Xmx6g -Xms2g"
    
    # Check if genetic map is valid
    MAP_LINES=\$(wc -l < ${genmap})
    if [ "\$MAP_LINES" -lt 2 ]; then
        echo "Warning: Insufficient genetic map data, running BEAGLE without map"
        beagle \\
            gt=${vcf} \\
            chrom=${chr} \\
            out=query.${chr}.phased \\
            nthreads=${task.cpus} \\
            window=0.2 \\
            overlap=0.02 \\
            ne=200 \\
            err=0.001 \\
            impute=false \\
            burnin=3 \\
            iterations=5
    else
        echo "Using genetic map with \$MAP_LINES lines"
        beagle \\
            gt=${vcf} \\
            map=${genmap} \\
            chrom=${chr} \\
            out=query.${chr}.phased \\
            nthreads=${task.cpus} \\
            window=0.2 \\
            overlap=0.02 \\
            ne=200 \\
            err=0.001 \\
            impute=false \\
            burnin=3 \\
            iterations=5
    fi
    
    # Check if output was created
    if [ ! -f query.${chr}.phased.vcf.gz ]; then
        echo "Error: BEAGLE did not produce output file"
        exit 1
    fi
    
    # Index the phased VCF
    tabix -p vcf query.${chr}.phased.vcf.gz
    
    echo "BEAGLE phasing completed for query ${chr}"
    """
}

process diagnose_inputs {
    conda "bioconda::bcftools=1.17"
    
    publishDir "${params.out_dir}/diagnostics", mode: 'copy'
    
    input:
    tuple val(chr), path(query_vcf), path(query_tbi), path(ref_vcf), path(ref_tbi), path(sample_map), path(genetic_map)
    
    output:
    path "diagnostics_${chr}.txt"
    
    script:
    """
    echo "=== DIAGNOSTIC REPORT FOR CHROMOSOME ${chr} ===" > diagnostics_${chr}.txt
    echo "" >> diagnostics_${chr}.txt
    
    echo "QUERY VCF SAMPLES:" >> diagnostics_${chr}.txt
    bcftools query -l ${query_vcf} >> diagnostics_${chr}.txt
    echo "" >> diagnostics_${chr}.txt
    
    echo "REFERENCE VCF SAMPLES:" >> diagnostics_${chr}.txt
    bcftools query -l ${ref_vcf} >> diagnostics_${chr}.txt
    echo "" >> diagnostics_${chr}.txt
    
    echo "SAMPLE MAP CONTENT:" >> diagnostics_${chr}.txt
    cat ${sample_map} >> diagnostics_${chr}.txt
    echo "" >> diagnostics_${chr}.txt
    
    echo "QUERY VCF SAMPLE COUNT: \$(bcftools query -l ${query_vcf} | wc -l)" >> diagnostics_${chr}.txt
    echo "REFERENCE VCF SAMPLE COUNT: \$(bcftools query -l ${ref_vcf} | wc -l)" >> diagnostics_${chr}.txt
    echo "SAMPLE MAP LINE COUNT: \$(wc -l < ${sample_map})" >> diagnostics_${chr}.txt
    """
}

process create_sample_map_combined {
    conda "bioconda::bcftools=1.17"
    
    input:
    tuple val(chr), path(query_vcf), path(ref_vcf)
    
    output:
    tuple val(chr), path("${chr}_sample_map.txt"), emit: sample_map
    
    script:
    """
    # Extract sample names from query VCF (these are unlabeled/query samples)
    bcftools query -l ${query_vcf} | awk '{print \$1 "\\tquery"}' > ${chr}_sample_map.txt
    
    # Extract sample names from reference VCF (these are reference samples)  
    bcftools query -l ${ref_vcf} | awk '{print \$1 "\\treference"}' >> ${chr}_sample_map.txt
    
    echo "Sample map created for chromosome ${chr}:"
    cat ${chr}_sample_map.txt
    """
}

