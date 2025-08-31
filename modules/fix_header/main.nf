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