process normalize_vcf {
    tag { "Normalize ${vcf_file.name}" }
    publishDir "${vcf_file.parent}", mode: 'copy'

    input:
    tuple path(vcf_file), path(tbi_file)

output:
  tuple \
    path('*.cleaned.vcf.gz'), \
    path('*.cleaned.vcf.gz.tbi')


    script:
    """
    infile=\$(basename ${vcf_file})
    prefix=\${infile%.vcf.gz}

    # 1) Rewrite the header: change Number=G → Number=.
    bcftools view -h ${vcf_file} \
    | sed 's/Number=G/Number=./g' > new_header.txt

    # 2) Apply the new header, compress & index
    outfile="\${prefix}.hdrfix.vcf.gz"
    bcftools reheader -h new_header.txt ${vcf_file} \
    | bcftools view -Oz -o \${outfile}
    tabix -p vcf \${outfile}

    # 3) Split multiallelics
    bcftools norm -m-any \${outfile} -Oz -o \${prefix}.split.vcf.gz

    # 4) Remove duplicate INFO/FORMAT alleles
    bcftools norm -d both \${prefix}.split.vcf.gz -Oz -o \${prefix}.cleaned.vcf.gz

    # 5) Index the cleaned VCF
    tabix -p vcf \${prefix}.cleaned.vcf.gz
    """

    stub:
    """
    infile=\$(basename ${vcf_file})
    prefix=\${infile%.vcf.gz}
    echo "[STUB] Normalizing ${vcf_file}" > \${prefix}.cleaned.vcf.gz
    touch \${prefix}.cleaned.vcf.gz.tbi
    """
}
