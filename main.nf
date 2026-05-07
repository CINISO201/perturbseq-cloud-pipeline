#!/usr/bin/env nextflow
// ============================================================================
// Perturb-seq Analysis Pipeline - Nextflow
// Author: Ciniso Shabangu, Ph.D.
// For: Broad Institute Methods Development Lab
// ============================================================================

nextflow.enable.dsl=2

// Pipeline parameters
params.reads = "data/*_{R1,R2}.fastq.gz"
params.genome = "data/genome.fa"
params.annotation = "data/genes.gtf"
params.grna_ref = "data/grna_reference.csv"
params.outdir = "results"
params.threads = 4

// ============================================================================
// Process 1: Quality Control (FastQC)
// ============================================================================
process FASTQC {
    tag "FastQC: ${sample_id}"
    
    input:
    tuple val(sample_id), path(reads)
    
    output:
    path "fastqc_results/${sample_id}_fastqc.html"
    
    script:
    """
    mkdir -p fastqc_results
    fastqc ${reads} -o fastqc_results/ -t ${params.threads}
    """
}

// ============================================================================
// Process 2: STARsolo Alignment
// ============================================================================
process STAR_ALIGN {
    tag "Alignment: ${sample_id}"
    
    input:
    tuple val(sample_id), path(read1), path(read2)
    path genome_index
    
    output:
    path "aligned/${sample_id}/"
    
    script:
    """
    mkdir -p aligned/${sample_id}
    
    STAR --genomeDir ${genome_index} \\
         --readFilesIn ${read1} ${read2} \\
         --readFilesCommand zcat \\
         --runThreadN ${params.threads} \\
         --outFileNamePrefix aligned/${sample_id}/ \\
         --soloType CB_UMI_Simple \\
         --soloCBstart 1 --soloCBlen 16 \\
         --soloUMIstart 17 --soloUMIlen 12 \\
         --soloFeatures Gene GeneFull \\
         --soloOutFileNames features.tsv barcodes.tsv matrix.mtx
    """
}

// ============================================================================
// Process 3: Load and Analyze with Python
// ============================================================================
process PYTHON_ANALYSIS {
    tag "Python analysis: ${sample_id}"
    
    input:
    val sample_id
    path star_output
    path grna_ref
    
    output:
    path "results/${sample_id}_knockdown.csv"
    
    script:
    """
    python scripts/run_perturbseq.py \\
        --matrix aligned/${sample_id}/matrix.mtx \\
        --barcodes aligned/${sample_id}/barcodes.tsv \\
        --features aligned/${sample_id}/features.tsv \\
        --grna_ref ${grna_ref} \\
        --output results/${sample_id}_knockdown.csv
    """
}

// ============================================================================
// Process 4: Generate Report
// ============================================================================
process GENERATE_REPORT {
    tag "Generating final report"
    
    input:
    path knockdown_results
    
    output:
    path "final_report.html"
    
    script:
    """
    python scripts/generate_report.py \\
        --results ${knockdown_results} \\
        --output final_report.html
    """
}

// ============================================================================
// Main Workflow
// ============================================================================
workflow {
    // Read input files
    Channel.fromFilePairs(params.reads)
        .map { file -> 
            def sample = file[0].tokenize('_')[0]
            [sample, file[1], file[2]]
        }
        .set { read_pairs }
    
    // Run FastQC
    fastqc_results = FASTQC(read_pairs)
    
    // Run STAR alignment
    align_results = STAR_ALIGN(read_pairs, params.genome_index)
    
    // Run Python analysis
    knockdown_results = PYTHON_ANALYSIS(align_results, params.grna_ref)
    
    // Generate final report
    GENERATE_REPORT(knockdown_results.collect())
}

// ============================================================================
// Output
// ============================================================================
workflow.onComplete {
    println "=" * 50
    println "Perturb-seq Pipeline Complete!"
    println "=" * 50
    println "Results saved to: ${params.outdir}"
    println "Reports saved to: fastqc_results/"
}
