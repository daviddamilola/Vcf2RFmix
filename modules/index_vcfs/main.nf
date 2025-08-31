process index_vcf {
  tag { "Index ${vcf_file.name}" }

  input:
    path vcf_file

  output:
    tuple path(vcf_file), path("${vcf_file}.tbi")

  script:
  """
  tabix -p vcf ${vcf_file}
  """
}