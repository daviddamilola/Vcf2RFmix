```mermaid
flowchart TB
    subgraph " "
    subgraph params
    v3["ref_vcf_dir"]
    v0["chroms_txt"]
    v5["query_vcf_dir"]
    end
    v7([fix_header])
    v8([index_vcf])
    v10([fix_header])
    v11([index_vcf])
    v13([extract_chromosomes])
    v15([extract_chromosomes])
    v21([merge_ref])
    v23([merge_query])
    v25([prepare_beagle_map])
    v27([filter_for_phasing])
    v29([filter_for_phasing])
    v31([phase_with_beagle_ref])
    v33([phase_with_beagle_query])
    v35([create_sample_map_combined])
    v37([prepare_rfmix_genetic_map])
    v40([diagnose_inputs])
    v41([run_rfmix_v2])
    v3 --> v7
    v7 --> v8
    v5 --> v10
    v10 --> v11
    v8 --> v13
    v11 --> v15
    v13 --> v21
    v15 --> v23
    v0 --> v25
    v21 --> v27
    v23 --> v29
    v25 --> v31
    v27 --> v31
    v25 --> v33
    v29 --> v33
    v33 --> v35
    v31 --> v35
    v0 --> v37
    v33 --> v40
    v35 --> v40
    v37 --> v40
    v31 --> v40
    v33 --> v41
    v35 --> v41
    v37 --> v41
    v31 --> v41
    end
```
