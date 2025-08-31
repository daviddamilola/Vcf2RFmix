

process run_beagle {
    tag "Phase with Beagle ${vcf_file.name}"
    publishDir "./phased_vcfs", mode: 'copy'
    input:
      tuple path(vcf_file)
    output:
      tuple path("${vcf_file.baseName}.phased.vcf.gz"), path("${vcf_file.baseName}.phased.vcf.gz.tbi")

    script:
    """
    infile=\$(basename ${vcf_file})
    prefix=\${infile%.vcf.gz}
    vcf_phase.py --vcf ${vcf_file} \
    --phase-algorithm beagle \
    --out=\${prefix}.phased

    tabix -p vcf \${prefix}.phased.vcf.gz
    """

    stub:
    """
    prefix=\$(basename ${vcf_file} .vcf.gz)
    echo "[STUB] Running Beagle on ${vcf_file}" > \${prefix}.phased.vcf.gz
    touch \${prefix}.phased.vcf.gz.tbi
    """
}