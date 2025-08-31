// #!/usr/bin/env nextflow
// nextflow.enable.dsl=2



// // --------------------------------------------------------
// // Parameters
// // --------------------------------------------------------
// params.vcf_dir        = './tempvcfs'
// params.reference_map  = './ref_map.tsv'
// params.query_map      = './query_map.tsv'
// params.popmap         = './popmap.txt'
// params.genmap         = './tomato_genetic_map.txt'
// params.out_dir        = './results2'
// params.threads        = 8
// params.beagle_mem     = '20g'
// params.window_size    = 0.2
// params.generations    = 8

// include {merge_vcfs as merge_vcfs_query} from './modules/merge_vcfs/'
// include { fix_header as fix_header_query } from './modules/fix_header/'
// include {merge_vcfs as merge_vcfs_ref} from './modules/merge_vcfs/'
// include { fix_header as fix_header_ref } from './modules/fix_header/'
// include { normalize_vcf as normalize_vcf_ref } from './modules/normalize_vcf/'
// include { normalize_vcf as normalize_vcf_query } from './modules/normalize_vcf/'
// include { run_beagle as run_beagle_ref } from './modules/run_beagle/'
// include { run_beagle as run_beagle_query } from './modules/run_beagle/'
// include {index_vcfs as index_vcfs_ref} from './modules/index_vcfs/'
// include {index_vcfs as index_vcfs_query} from './modules/index_vcfs/'
// include {index_vcfs as index_vcfs_ref2} from './modules/index_vcfs/'
// include {index_vcfs as index_vcfs_query2} from './modules/index_vcfs/'

// workflow {
//     // ----------------------------------------------------------------
//     // 1. Read sample maps and prepare VCF channels
//     // ----------------------------------------------------------------
//     ref_map_ch = Channel.fromPath(params.reference_map)
//         .splitCsv(header: false, sep: '\t')
//         .map { row -> tuple(row[2], row[0]) }
//     query_map_ch = Channel.fromPath(params.query_map)
//         .splitCsv(header: false, sep: '\t')
//         .map { row -> tuple(row[2], row[0]) }

//     ref_vcfs   = ref_map_ch.map   { vcfName, acc ->   println "DEBUG REF_MAP -> vcf = $vcfName    acc = $acc";file("${params.vcf_dir}/${vcfName}") }
//     query_vcfs = query_map_ch.map { vcfName, acc ->   println "DEBUG REF_MAP -> vcf = $vcfName    acc = $acc"; file("${params.vcf_dir}/${vcfName}") }

//     // ----------------------------------------------------------------
//     // 2. Organize by moving into subfolders
//     // ----------------------------------------------------------------
//     ref_org   = organize_ref(ref_vcfs)
//     query_org = organize_query(query_vcfs)

// //
// // 1) INDEX RAW VCFs
// //
// indexed_ref   = ref_org   | index_vcfs_ref    // emits (raw.vcf.gz, raw.vcf.gz.tbi)
// indexed_query = query_org | index_vcfs_query


// //
// // 2) NORMALIZE THE INDEXED VCFs
// //
// //    We only need the VCF path to feed into normalize_vcf.
// //    The process will spit out cleaned.vcf.gz + cleaned.vcf.gz.tbi.
// //
// // 2) NORMALIZE THE INDEXED VCFs
// //
// //    We only need the VCF path to feed into normalize_vcf.
// //    The process will spit out cleaned.vcf.gz + cleaned.vcf.gz.tbi.
// normalized_ref_per_file   = indexed_ref   | normalize_vcf_ref
// normalized_query_per_file = indexed_query | normalize_vcf_query


// }

// // --------------------------------------------------------
// // Processes
// // --------------------------------------------------------

// process organize_ref {
//     tag "Organize reference VCF: ${vcf.name}"
//      publishDir "${params.out_dir}/", mode: 'copy'
//     input:
//       path vcf
//     output:
//       path "reference_vcfs/${vcf.name}"


//     script:
//     """
//     mkdir -p reference_vcfs
//     cp ${vcf} reference_vcfs/
//     """

//     stub:
//     """
//     mkdir -p reference_vcfs
//     echo "[STUB] Copied ${vcf} to reference_vcfs/" > reference_vcfs/${vcf.name}
//     """
// }

// process organize_query {
//     tag "Organize query VCF: ${vcf.name}"
//     publishDir "${params.out_dir}/", mode: 'copy'
//     input:
//       path vcf
//     output:
//       path "query_vcfs/${vcf.name}"

//     script:
//     """
//     mkdir -p query_vcfs
//     cp ${vcf} query_vcfs/
//     """

//     stub:
//     """
//     mkdir -p query_vcfs
//     echo "[STUB] Copied ${vcf} to query_vcfs/" > query_vcfs/${vcf.name}
//     """
// }


// process convert_to_rfmix {
//     tag "Convert to RFMix format"
//     input:
//       tuple val(type), path(vcf_list), path(popmap_file), path(genmap_file)
//     output:
//       path "${params.out_dir}/tomato.rfmix.alleles.txt"
//       path "${params.out_dir}/tomato.rfmix.classes.txt"
//       path "${params.out_dir}/tomato.rfmix.markerLocations.txt"

//     script:
//     """
//     vcf2rfmix.py --vcf ${type}.all.vcf.gz \
//                  --popmap ${popmap_file} \
//                  --genmap ${genmap_file} \
//                  --output-prefix ${params.out_dir}/tomato.rfmix
//     """

//     stub:
//     """
//     mkdir -p ${params.out_dir}
//     echo "[STUB] Generating RFMix input files from ${type}.all.vcf.gz" > ${params.out_dir}/tomato.rfmix.alleles.txt
//     touch ${params.out_dir}/tomato.rfmix.classes.txt
//     touch ${params.out_dir}/tomato.rfmix.markerLocations.txt
//     """
// }

// process run_rfmix {
//     tag "Run RFMix"
//     input:
//       tuple path(alleles), path(classes), path(markers)
//     output:
//       path "${params.out_dir}/tomato_RFMix_output.0.Viterbi.txt"

//     script:
//     """
//     cd ${params.out_dir}
//     RunRFMix.py PopPhased \
//       ${alleles} ${classes} ${markers} \
//       -o tomato_RFMix_output -w ${params.window_size} -G ${params.generations} --num-threads ${params.threads}
//     """

//     stub:
//     """
//     mkdir -p ${params.out_dir}
//     echo "[STUB] Running RFMix with files: ${alleles}, ${classes}, ${markers}" > ${params.out_dir}/tomato_RFMix_output.0.Viterbi.txt
//     """
// }
