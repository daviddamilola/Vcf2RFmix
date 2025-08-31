process extract_chromosomes {
  tag { "${vcf_file.baseName}.${chr}" }

  input:
    tuple path(vcf_file), path(tbi_file), val(chr), val(len)

  output:
    tuple val(chr),
          path("${vcf_file.baseName}.${chr}.vcf.gz"),
          path("${vcf_file.baseName}.${chr}.vcf.gz.tbi")

  script:
  """
  bcftools view -r ${chr}:1-${len} -Oz \
        -o ${vcf_file.baseName}.${chr}.vcf.gz \
        ${vcf_file}
  tabix -p vcf ${vcf_file.baseName}.${chr}.vcf.gz
  """
}