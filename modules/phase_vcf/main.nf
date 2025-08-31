process phase_vcf {
    tag "Phase chr${chr}"
    
    input:
    tuple val(chr), path(vcf), path(tbi)
    
    output:
    tuple val(chr), path("${vcf.baseName}.phased.vcf.gz"), path("${vcf.baseName}.phased.vcf.gz.tbi")
    
    script:
    """
    # Using BEAGLE for phasing
    beagle gt=${vcf} out=${vcf.baseName}.phased nthreads=${14}
    
    # Index the phased VCF
    tabix -p vcf ${vcf.baseName}.phased.vcf.gz
    """
}