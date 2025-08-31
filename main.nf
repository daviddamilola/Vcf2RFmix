#!/usr/bin/env nextflow

nextflow.enable.dsl=2

// --------------------------------------------------------
// Parameters
// --------------------------------------------------------
params.vcf_dir      =  './tempvcfs'
params.popmap       =  './popmap.txt'
params.genmap       =  './tomato_genetic_map.txt'
params.out_dir      =  './results'
params.threads      =  8
params.window_size  =  0.2
params.generations  =  8
params.beagle_mem   =  '20g'
params.reference_fasta = './SL2.50.fa' // Path to the reference FASTA file
params.truth        =  null
params.chroms_txt   =  './chroms.txt' // file containing chromosome names and lengths



workflow {
    // Collect individual VCF files
    vcf_ch = Channel
        .fromPath("${params.vcf_dir}/*.vcf.gz")
        .ifEmpty { error "No VCFs found in ${params.vcf_dir}" }

    fixed_vcfs = fix_header(vcf_ch)
    // // Merge all indexed VCFs at once
    fixed_vcfs
        .collect()
        .set { all_vcfs }
    merged_vcf_out = merge_vcfs(all_vcfs)

    indexed_vcf_ch = index_vcfs(merged_vcf_out)

    prepare_plink_files = prepare_plink_files(indexed_vcf_ch)

    def chrom_list = file(params.chroms_txt)
                      .readLines()
                      .collect { line ->
                          def (c, l) = line.split()
                          [ c, l as Integer ]
                      }

    chroms_ch = Channel
      .fromPath(params.chroms_txt)
      .flatMap { file ->
        file.readLines()
            .collect { line -> 
              def (c, l) = line.split() 
              tuple(c, l.toInteger()) 
            }
      }

   vcf_chr_ch = indexed_vcf_ch.flatMap { vcf, tbi ->
        chrom_list.collect { chr, len ->
            tuple(vcf, tbi, chr, len)
        }
    }

        // 4) extract per‑chromosome
    extracted_chromosomes = extract_chromosomes(vcf_chr_ch)

    genmap_ch = Channel.fromPath(params.genmap)

    // 5) phase each chromosome
    phased_vcfs = phase_vcfs(extracted_chromosomes, genmap_ch)
}


// --------------------------------------------------------
// Processes
// --------------------------------------------------------


// new extract_chromosomes process
// for every (vcf, tbi) it will read chroms.txt and make one VCF per chr
process extract_chromosomes {
    tag { "${vcf_file.baseName}.${chr}" }

    publishDir "${params.out_dir}", mode: 'copy'

    input:
    tuple path(vcf_file), path(tbi_file), val(chr), val(len)

    output:
    tuple \
      path("${vcf_file.baseName}.${chr}.vcf.gz"), 
      path("${vcf_file.baseName}.${chr}.vcf.gz.tbi")

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    out_prefix="${vcf_file.baseName}.${chr}"

    # extract slice
    bcftools view \
      --regions "${chr}:1-${len}" \
      --output-type z \
      --output-file "\${out_prefix}.vcf.gz" \
      ${vcf_file}

    # index
    tabix -p vcf "\${out_prefix}.vcf.gz"
    """
}

//––– Helpers –––
// Given "tomato.all.vcf.SL2.50ch08.vcf.gz"
// returns       "SL2.50ch08"
def extractChrId(String vcfName) {
    def base = vcfName.replaceAll(/\.vcf\.gz$/, '')
    def parts = base.split(/\./)
    return parts[-2] + '.' + parts[-1]
}

// Given "tomato.all.vcf.SL2.50ch08.vcf.gz"
// returns       "tomato.all.SL2.50ch08"
def constructPrefix(String vcfName) {
    def base = vcfName.replaceAll(/\.vcf\.gz$/, '')
    // remove the first ".vcf." (the one right before the chr ID)
    return base.replaceFirst(/\.vcf\./, '.')
}

process phase_vcfs {
    tag { vcf_file.baseName }

    publishDir "${params.out_dir}/phased", mode: 'copy'

    input:
      tuple path(vcf_file), path(tbi_file)
      path  genmap

    output:
       path "${constructPrefix(vcf_file.name)}.phased.vcf.gz.log"

    script:
    """
    #!/usr/bin/env bash
    set -euo pipefail

    chr=\"${extractChrId(vcf_file.name)}\"
    prefix=\"${constructPrefix(vcf_file.name)}\"

    echo \"Phasing chromosome: \$chr\" >&2

    vcf_phase.py \
      --vcf            \"${vcf_file}\" \
      --phase-algorithm beagle \
      --out-prefix     "\${prefix}.phased" \
      --genetic-map    \"${genmap}\" \
      --phase-chr      \"\$chr\"
    """
}








process index_vcfs {
    tag "Index VCF"
    publishDir "${params.out_dir}", mode: 'copy'
    input:
    path vcf_file

    output:
    tuple path(vcf_file), path("${vcf_file}.tbi")

    script:
    """
    tabix -p vcf ${vcf_file}
    """
    stub:
    """
    touch ${vcf_file}.tbi
    """
}

process fix_header {
  tag { "FixHeader ${vcf_file.name}" }

  input:
    path vcf_file

  output:
    path '*.cleaned.vcf.gz'

  script:
  """
  infile=\$(basename ${vcf_file})
  outfile=\"\${infile%.vcf.gz}.hdrfix.vcf.gz\"
  prefix=\${infile%.vcf.gz}
  # 1) Dump header, scrub INFO IDs without any regex operators, then Number=G→Number=.
  bcftools view -h ${vcf_file} | \
  while IFS= read -r line; do
    if [[ \"\$line\" == '##INFO=<ID='* ]]; then
      # strip leading '##INFO=<ID='
      rest_line=\${line#'##INFO=<ID='}
      # raw ID is up to the first comma
      raw=\${rest_line%%,*}
      # everything after the ID, including the comma
      suffix=\${rest_line#\${raw}}
      # clean the raw ID
      clean=\${raw//[^[:alnum:]_]/_}
      # reassemble
      printf '##INFO=<ID=%s%s\n' \"\$clean\" \"\$suffix\"
    else
      printf '%s\n' \"\$line\"
    fi
  done | \
  sed '/^##FORMAT=<ID=\\(PL\\|GL\\),/! s/Number=G/Number=./g' \
    > new_header.txt

  # 2) Reheader, compress & index
  bcftools reheader -h new_header.txt ${vcf_file} \
    | bcftools view -Oz -o \$outfile
    tabix -p vcf \${outfile}

   # 3) Split multiallelics
    bcftools norm -m-any \${outfile} -Oz -o \${prefix}.split.vcf.gz

    # 4) Remove duplicate INFO/FORMAT alleles
    bcftools norm -d both \${prefix}.split.vcf.gz -Oz -o \${prefix}.cleaned.vcf.gz

    # 5) Index the cleaned VCF
    tabix -p vcf \${prefix}.cleaned.vcf.gz
  """
}

process merge_vcfs {
    tag "Merge VCFs"

    input:
    val vcf_list
    output:
    path "${params.out_dir}/tomato.all.vcf.gz"
    script:
    """
    mkdir -p ${params.out_dir}
    bcftools merge ${vcf_list.join(' ')} -Oz -o ${params.out_dir}/tomato.all.vcf.gz
    """
    stub:
    """
    mkdir -p ${params.out_dir}
    echo "[STUB] Merging VCFs: ${vcf_list.join(' ')}" > ${params.out_dir}/tomato.all.vcf.gz
    """
}

process phase_vcf {
    tag "Phase with beagle"
    input:
    tuple path(vcf_file), path(tbi_file)

    output:
    path "${params.out_dir}/tomato.phased.vcf.gz"

    script:
    """
    SHAPEIT5_phase_common --input ${vcf_file} \
      --region 1 \
      --output ${params.out_dir}/tomato.phased.vcf.gz \
      --reference ${vcf_file} \
      --thread 8
    """
    stub:
    println file(vcf_file)
    """
    mkdir -p ./${params.out_dir}
    echo "[STUB] Phasing ${vcf_file} with BEAGLE using ${params.threads} threads"
    echo "[STUB] Output phased VCF" > ${params.out_dir}/tomato.phased.vcf.gz
    """
}

process prepare_plink_files {
    tag "Prepare PLINK files for ShapeIT (SL2.50ch00–12)"
    publishDir "${params.out_dir}/", mode: 'copy'
    input:
    tuple path(vcf_file), path(tbi_file)

    output:
    path "plink_output/*"

    script:
    """
    mkdir -p plink_output/binary

    PREFIX=\$(basename ${vcf_file} .vcf.gz)

    # Convert to PED/MAP format
    plink --double-id  --allow-extra-chr --vcf ${vcf_file} --out plink_output/binary/\$PREFIX

    # Split by chromosome
    for chr in \$(seq -w 0 12); do
        plink --double-id --bfile plink_output/binary/\$PREFIX \
              --allow-extra-chr \
              --chr SL2.50ch\$chr \
              --make-bed \
              --out plink_output/binary/\${PREFIX}_chr\$chr
    done
    """
}

def getTargetChromVcf(String chr) {
  println "Fetching VCF for chromosome: ${chr}"
    return Channel.fromPath("./results/tomato.all.vcf.SL2.50ch${chr}.vcf.gz")
}

def getTargetChromVcfQc(String chr) {
    return "./results/tomato.all.vcf.${chr}.vcf.gz"
}


