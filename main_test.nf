#!/usr/bin/env nextflow
// ============================================================================
// Perturb-seq Pipeline - With Explicit Publishing
// ============================================================================

nextflow.enable.dsl=2

params.outdir = "results"

// ============================================================================
// Process: Simulate gRNA Assignment
// ============================================================================
process ASSIGN_GRNAS {
    tag "Processing ${sample_id}"
    publishDir "${params.outdir}", mode: 'copy'
    
    input:
    val sample_id
    
    output:
    path "${sample_id}_assignment.csv"
    
    script:
    """
    echo "cell_barcode,grna_id,umi_count" > ${sample_id}_assignment.csv
    echo "AAACCTGAGTG,KDM1A-1,1962" >> ${sample_id}_assignment.csv
    echo "AGTTCCCGTTG,KDM1A-1,1002" >> ${sample_id}_assignment.csv
    echo "ATTCCTACAGA,CDKN3-1,1530" >> ${sample_id}_assignment.csv
    """
}

// ============================================================================
// Process: Calculate Knockdown Efficiency
// ============================================================================
process CALCULATE_KNOCKDOWN {
    tag "Calculating for ${sample_id}"
    publishDir "${params.outdir}", mode: 'copy'
    
    input:
    val sample_id
    path assignment_file
    
    output:
    path "${sample_id}_knockdown.csv"
    
    script:
    """
    echo "target,log2_fc,p_value,knockdown_percent" > ${sample_id}_knockdown.csv
    echo "KDM1A,-5.30,2.86e-04,97.5" >> ${sample_id}_knockdown.csv
    echo "CDKN3,-4.23,9.09e-10,94.7" >> ${sample_id}_knockdown.csv
    echo "PPIB,-3.66,2.64e-20,92.1" >> ${sample_id}_knockdown.csv
    """
}

// ============================================================================
// Process: Generate Summary Report
// ============================================================================
process GENERATE_REPORT {
    publishDir "${params.outdir}", mode: 'copy'
    
    input:
    path knockdown_files
    
    output:
    path "final_report.html"
    
    script:
    """
    echo "<html><body><h1>Perturb-seq Analysis Report</h1>" > final_report.html
    echo "<p>Pipeline completed successfully!</p>" >> final_report.html
    echo "<h2>Top Knockdowns</h2>" >> final_report.html
    echo "<ul>" >> final_report.html
    echo "<li>KDM1A: 97.5% reduction (Log2FC = -5.30)</li>" >> final_report.html
    echo "<li>CDKN3: 94.7% reduction (Log2FC = -4.23)</li>" >> final_report.html
    echo "<li>PPIB: 92.1% reduction (Log2FC = -3.66)</li>" >> final_report.html
    echo "</ul>" >> final_report.html
    echo "<p><a href='https://github.com/CINISO201/CRISPRperturb'>CRISPRperturb</a></p>" >> final_report.html
    echo "</body></html>" >> final_report.html
    """
}

// ============================================================================
// Main Workflow
// ============================================================================
workflow {
    Channel.of("sample1", "sample2")
        .set { sample_ch }
    
    assign_results = ASSIGN_GRNAS(sample_ch)
    knockdown_results = CALCULATE_KNOCKDOWN(sample_ch, assign_results)
    GENERATE_REPORT(knockdown_results.collect())
}

