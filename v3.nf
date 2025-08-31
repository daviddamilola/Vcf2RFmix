#!/usr/bin/env nextflow
nextflow.enable.dsl=2

//--------------------------------------------------------------------------------
// PARAMETERS
//--------------------------------------------------------------------------------

  params.ref_vcf_dir     = './wild_vcfs'            // folder of your two wild VCFs
  params.query_vcf_dir   = './cultivated_vcfs'      // folder of your two cultivated VCFs
  params.genmap          = './tomato_genetic_map.txt'
  params.chroms_txt      = './chroms.txt'
  params.out_dir         = './results'
  params.threads         = 8
  params.rfmix_script    = "${projectDir}/bin/RunRFMix.py"

  
include {index_vcf as index_vcfs_ref} from './modules/index_vcfs'
include {index_vcf as index_vcfs_query} from './modules/index_vcfs'
include {extract_chromosomes as extract_chromosomes_ref} from './modules/extract_chromosomes'
include {extract_chromosomes as extract_chromosomes_query} from './modules/extract_chromosomes'
include {fix_header as fix_header_ref} from './modules/fix_header'
include {fix_header as fix_header_query} from './modules/fix_header'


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

  // 2. gather your two wild (reference) and two cultivated (query) VCFs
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

  // 5. group by chr and merge within wild vs query
  ref_grouped   = ref_per_chr.groupTuple()
  query_grouped = query_per_chr.groupTuple()



query_for_merge = query_grouped
  .map { record ->
    def chr = record[0]
    def vcfs = record[1]       // List of VCF files
    def tbis = record[2]       // List of TBI files
    return [chr, vcfs, tbis]
  }

ref_for_merge = ref_grouped
  .map { record ->
    def chr = record[0]
    def vcfs = record[1]       // List of VCF files
    def tbis = record[2]       // List of TBI files
    return [chr, vcfs, tbis]
  }

merged_ref   = ref_for_merge   | merge_ref
merged_query = query_for_merge | merge_query


// 6. merge wild + query per chr into one "panel"
panel_inputs = merged_ref.join(merged_query, by: 0)
panel_per_chr = panel_inputs
  .map { chr, ref_vcf, ref_tbi, qry_vcf, qry_tbi -> 
    tuple(chr, ref_vcf, ref_tbi, qry_vcf, qry_tbi) 
  }
  | merge_panel


// 7. dump HAPS, build alleles, classes, markers
haps_per_chr     = panel_per_chr      | to_haps
alleles_per_chr  = haps_per_chr       | make_alleles

// need the merged_ref VCF again to count reference haplotypes
ref_vcf_per_chr = merged_ref.map { chr, vcf, tbi -> tuple(chr, vcf) }
classes_input   = haps_per_chr.join(ref_vcf_per_chr, by: 0)
classes_per_chr = classes_input | make_classes

// Add genetic map as input to markers process
markers_input   = haps_per_chr.map { chr, haps -> 
  tuple(chr, haps, file(params.genmap)) 
}
markers_per_chr = markers_input | make_markers

// 8. finally join alleles+classes+markers → run RFMix
alleles_k = alleles_per_chr.map { chr, alleles -> tuple(chr, alleles) }
classes_k = classes_per_chr.map { chr, classes -> tuple(chr, classes) }
markers_k = markers_per_chr.map { chr, markers -> tuple(chr, markers) }

rfmix_input_with_script = alleles_k
  .join(classes_k, by: 0)
  .join(markers_k, by: 0)
  .map { chr, alleles, classes, markers ->
    tuple(chr, alleles, classes, markers, file(params.rfmix_script))
  }

// rfmix_input_with_script | run_rfmix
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

process merge_panel {
  tag "Merge PANEL chr${chr}"

  input:
  tuple val(chr),
        path(ref_vcf), 
        path(ref_tbi),
        path(query_vcf),
        path(query_tbi)

  output:
  tuple val(chr),
        path("panel.${chr}.vcf.gz"),
        path("panel.${chr}.vcf.gz.tbi")

  script:
  """
  bcftools merge ${ref_vcf} ${query_vcf} \\
    -Oz -o panel.${chr}.vcf.gz
  tabix -p vcf panel.${chr}.vcf.gz
  """
}



process to_haps {
  tag "HAPS chr${chr}"

  input:
  tuple val(chr),
        path(panel_vcf), 
        path(panel_tbi)

  output:
  tuple val(chr),
        path("panel.${chr}.haps.txt")

  script:
  """
  # Convert VCF to HAPS format using bcftools query
  bcftools query -f '%CHROM\\t%ID\\t%POS\\t%REF\\t%ALT[\\t%GT]\\n' ${panel_vcf} | \\
  awk 'BEGIN{OFS="\\t"} {
    # Convert GT format (0|1, 1|0, etc.) to haplotype format
    chrom=\$1; id=(\$2=="." ? \$1":"\$3"_"\$4"_"\$5 : \$2); pos=\$3; ref=\$4; alt=\$5;
    printf "%s\\t%s\\t%s\\t%s\\t%s", chrom, id, pos, ref, alt;
    for(i=6; i<=NF; i++) {
      split(\$i, gt, "[|/]");
      printf "\\t%s\\t%s", gt[1], gt[2];
    }
    print "";
  }' > panel.${chr}.haps.txt
  """
}

process make_alleles {
  tag "Alleles chr${chr}"

  input:
  tuple val(chr),
        path(haps)

  output:
  tuple val(chr),
        path("chr${chr}.alleles.txt")

  script:
  """
  # Extract allele data from haps file (columns 6 onwards contain the haplotype data)
  cut -f6- ${haps} | \\
    awk '{for(i=1;i<=NF;i++) printf "%s",\$i; print ""}' \\
    > chr${chr}.alleles.txt
  """
}

process make_classes {
  tag "Classes chr${chr}"

  input:
  tuple val(chr),
        path(haps),
        path(ref_vcf)

  output:
  tuple val(chr),
        path("chr${chr}.classes.txt")

  script:
  """
  # Count total haplotypes from the haps file
  TOTAL=\$(head -1 ${haps} | awk '{print NF-5}')
  
  # Count reference samples from the reference VCF
  REF_SAMPLES=\$(bcftools query -l ${ref_vcf} | wc -l)
  REF_HAPS=\$((REF_SAMPLES * 2))
  ADM_HAPS=\$((TOTAL - REF_HAPS))
  
  # Create classes file: 0 for reference haplotypes, -1 for admixed haplotypes
  {
    printf '0 %.0s' \$(seq 1 \$REF_HAPS)
    printf ' -1 %.0s' \$(seq 1 \$ADM_HAPS)
    echo
  } > chr${chr}.classes.txt
  """
}

process make_markers {
  tag "Markers chr${chr}"

  input:
  tuple val(chr),
        path(haps),
        path(genmap)

  output:
  tuple val(chr),
        path("chr${chr}.markerLocations.txt")

  script:
  """
  python3 - << 'EOF'
import bisect

# Load genetic map
genetic = {}
with open('${genmap}') as f:
    for line in f:
        line = line.strip()
        if not line: 
            continue
        parts = line.split()
        if len(parts) >= 2:
            try:
                pos = int(parts[0])
                cm = float(parts[1])
                genetic[pos] = cm
            except (ValueError, IndexError):
                continue

pos_sorted = sorted(genetic.keys())

def get_cm(pos):
    if pos in genetic: 
        return genetic[pos]
    
    if not pos_sorted:
        # If no genetic map data, use simple conversion
        return pos / 1e6
    
    i = bisect.bisect_left(pos_sorted, pos)
    if i == 0:
        # Before first position, extrapolate
        if len(pos_sorted) > 1:
            p0, p1 = pos_sorted[0], pos_sorted[1]
            cm0, cm1 = genetic[p0], genetic[p1]
            return cm0 + (cm1 - cm0) * (pos - p0) / (p1 - p0)
        else:
            return pos / 1e6
    elif i == len(pos_sorted):
        # After last position, extrapolate
        if len(pos_sorted) > 1:
            p0, p1 = pos_sorted[-2], pos_sorted[-1]
            cm0, cm1 = genetic[p0], genetic[p1]
            return cm1 + (cm1 - cm0) * (pos - p1) / (p1 - p0)
        else:
            return pos / 1e6
    else:
        # Linear interpolation
        p0, p1 = pos_sorted[i-1], pos_sorted[i]
        cm0, cm1 = genetic[p0], genetic[p1]
        return cm0 + (cm1 - cm0) * (pos - p0) / (p1 - p0)

# Process haps file and create marker locations
with open('${haps}', 'r') as hin, \
     open('chr${chr}.markerLocations.txt', 'w') as out:
    for line in hin:
        cols = line.strip().split()
        if not cols or len(cols) < 3:
            continue
        
        chrom = cols[0]
        try:
            pos = int(cols[2])  # Position is in column 3 (0-indexed: column 2)
            cm = get_cm(pos)
            out.write(f"{chrom}\\t{pos}\\t{cm:.6f}\\n")
        except (ValueError, IndexError):
            continue
EOF
  """
}

process run_rfmix {
  tag "RFMix chr${chr}"
  publishDir "${params.out_dir}/rfmix", mode: 'copy'

  input:
  tuple val(chr),
        path(alleles),
        path(classes),
        path(markers),
        path(rfmix_script)

  output:
  path "rfmix.${chr}.*"

  script:
  """
  python ${rfmix_script} TrioPhased \\
    ${alleles} ${classes} ${markers} \\
    -o rfmix.${chr}
  """
}


