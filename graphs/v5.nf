#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// Parameters
params.rfmix_dir = "../results/rfmix"
params.out_dir = "results"
params.sort_by = null
params.plot_types = "barplot,heatmap,piechart"
params.figsize = "12,8"
params.colors = null
params.help = false
params.script = "./rfmix_viz.py"
params.lap_script = "./lap_rfmix_viz.py"

// Help message
def helpMessage() {
    log.info"""
    ===============================================
    RFMix Global Ancestry Visualization Pipeline
    ===============================================
    
    Usage:
    nextflow run rfmix_visualization_pipeline.nf [options]

    Required arguments:
      --rfmix_dir           Path to directory containing RFMix output files (.rfmix.Q)
                           (default: ./results/rfmix)

    Optional arguments:
      --out_dir             Output directory for results (default: results)
      --sort_by             Sort individuals by this ancestry in bar plot
      --plot_types          Comma-separated list of plot types: barplot,heatmap,piechart
                           (default: barplot,heatmap,piechart)
      --figsize             Figure size as width,height (default: 12,8)
      --colors              Custom colors as comma-separated ancestry:color pairs
                           (e.g., "Africa:#ff0000,Europe:#0000ff")
      --help                Show this help message

    Examples:
      # Basic usage
      nextflow run rfmix_visualization_pipeline.nf --rfmix_dir ./rfmix_output
      
      # Custom parameters
      nextflow run rfmix_visualization_pipeline.nf \\
        --rfmix_dir ./rfmix_output \\
        --out_dir ./ancestry_plots \\
        --sort_by Africa \\
        --plot_types "barplot,heatmap" \\
        --colors "Africa:#ff0000,Europe:#0000ff,Asia:#00ff00"
    """.stripIndent()
}


// Process to run the global ancestry visualization
process run_global_ancestry_visualization {
    conda "conda-forge::python=3.9 conda-forge::pandas conda-forge::matplotlib conda-forge::seaborn conda-forge::numpy"
    
    publishDir "${params.out_dir}/global_ancestry_plots", mode: 'copy'
    
    input:
    path script
    path lap_script
    path rfmix_dir
    
    output:
    path "ancestry_plots/*", emit: plots
    path "ancestry_plots/global_ancestry_proportions.csv", emit: data
    path "ancestry_plots/ancestry_summary_statistics.csv", emit: stats
    
    script:
    def sort_by_arg = params.sort_by ? "--sort_by ${params.sort_by}" : ""
    def plot_types_list = params.plot_types.split(',').collect { it.trim() }
    def plot_types_arg = "--plot_types ${plot_types_list.join(' ')}"
    def figsize_parts = params.figsize.split(',')
    def figsize_arg = "--figsize ${figsize_parts[0]} ${figsize_parts[1]}"
    def colors_arg = ""
    
    if (params.colors) {
        def color_pairs = params.colors.split(',').collect { pair ->
            def parts = pair.split(':')
            return "${parts[0]}:${parts[1]}"
        }
        colors_arg = "--colors ${color_pairs.join(' ')}"
    }
    
    """
    python ${script} \\
        --rfmix_dir ${rfmix_dir} \\
        --output_dir ancestry_plots \\

    python ${lap_script} \\
        --rfmix_dir ${rfmix_dir} \\
        --output_dir ancestry_plots \\
    """
}



// Main workflow
workflow {
    // Validate that rfmix_dir exists and contains files
    if (!file(params.rfmix_dir).exists()) {
        error "RFMix directory does not exist: ${params.rfmix_dir}"
    }
    
    // Create the visualization script
    script_ch = Channel
        .fromPath(params.script)
        .ifEmpty { error "Visualization script not found: ${params.script}" }

    lap_script_ch = Channel
        .fromPath(params.lap_script)
        .ifEmpty { error "LAP visualization script not found: ${params.lap_script}" }
    
    // Create channel for rfmix directory
    rfmix_dir_ch = Channel.fromPath(params.rfmix_dir, type: 'dir')
    
    // Run the global ancestry visualization
    viz_results = run_global_ancestry_visualization(script_ch, lap_script_ch, rfmix_dir_ch)

    // Print completion message
    viz_results.plots.view { "Generated plots: $it" }
    viz_results.data.view { "Data file: $it" }
    viz_results.stats.view { "Statistics file: $it" }
}