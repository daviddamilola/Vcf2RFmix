process filter_for_phasing {
    tag "Filter chr${chr}"
    
    input:
    tuple val(chr), path(vcf), path(tbi)
    
    output:
    tuple val(chr), path("${vcf.baseName}.filtered.vcf.gz"), path("${vcf.baseName}.filtered.vcf.gz.tbi")
    
    script:
    """
    # Filter to keep only high-quality, common variants for phasing
    bcftools view \\
        --min-af 0.1 \\
        --max-af 0.9 \\
        --min-ac 2 \\
        --types snps \\
        --exclude 'INFO/DP < 10' \\
        -Oz -o ${vcf.baseName}.filtered.vcf.gz \\
        ${vcf}
    
    tabix -p vcf ${vcf.baseName}.filtered.vcf.gz
    
    ORIGINAL=\$(bcftools view -H ${vcf} | wc -l)
    FILTERED=\$(bcftools view -H ${vcf.baseName}.filtered.vcf.gz | wc -l)
    echo "Filtered variants: \$ORIGINAL → \$FILTERED"
    """
}