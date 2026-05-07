#!/usr/bin/env python3
"""
Perturb-seq Analysis Functions (Python version)
Author: Ciniso Shabangu, Ph.D.
For: Cloud-based Perturb-seq processing
"""

import pandas as pd
import numpy as np
from scipy import stats
import anndata as ad
import scanpy as sc

def validate_knockdown(adata, target_gene, control_group="Non-Targeting"):
    """
    Validate gRNA knockdown efficiency
    
    Parameters
    ----------
    adata : anndata.AnnData
        AnnData object with perturbation metadata
    target_gene : str
        Gene to validate
    control_group : str
        Name of control group
    
    Returns
    -------
    dict : Validation statistics
    """
    
    # Get cell indices
    target_cells = adata.obs['assigned_target'] == target_gene
    control_cells = adata.obs['assigned_target'] == control_group
    
    n_target = target_cells.sum()
    n_control = control_cells.sum()
    
    if n_target < 5 or n_control < 5:
        return {
            'target': target_gene,
            'valid': False,
            'reason': f'Insufficient cells (target:{n_target}, control:{n_control})'
        }
    
    # Get expression of target gene
    if target_gene not in adata.var_names:
        return {'target': target_gene, 'valid': False, 'reason': 'Gene not found'}
    
    expr = adata[:, target_gene].X.toarray().flatten()
    
    # Calculate statistics
    target_mean = np.mean(expr[target_cells])
    control_mean = np.mean(expr[control_cells])
    lfc = np.log2((target_mean + 0.01) / (control_mean + 0.01))
    p_val = stats.mannwhitneyu(expr[target_cells], expr[control_cells], 
                                alternative='less').pvalue
    
    return {
        'target': target_gene,
        'log2_fc': round(lfc, 3),
        'p_value': f'{p_val:.2e}',
        'knockdown_percent': round((1 - 2**lfc) * 100, 1),
        'valid': lfc < -1 and p_val < 0.05,
        'n_target_cells': int(n_target),
        'n_control_cells': int(n_control)
    }


def detect_isoform_switch(isoform_counts, isoform_to_gene, condition_labels):
    """
    Detect genes with isoform switching between conditions
    
    Parameters
    ----------
    isoform_counts : pd.DataFrame
        Isoform count matrix (isoforms x cells)
    isoform_to_gene : pd.Series
        Mapping from isoform to gene
    condition_labels : pd.Series
        Condition for each cell
    
    Returns
    -------
    pd.DataFrame : Genes with switching scores
    """
    
    results = []
    genes = isoform_to_gene.unique()
    
    for gene in genes[:20]:  # Limit for demo
        isoforms = isoform_to_gene[isoform_to_gene == gene].index
        
        if len(isoforms) < 2:
            continue
        
        expr = isoform_counts.loc[isoforms]
        if expr.empty:
            continue
        
        # Calculate proportions
        proportions = expr.div(expr.sum(axis=0), axis=1)
        proportions = proportions.fillna(0)
        
        conditions = condition_labels.unique()
        if len(conditions) < 2:
            continue
        
        cond1_props = proportions.loc[:, condition_labels == conditions[0]]
        cond2_props = proportions.loc[:, condition_labels == conditions[1]]
        
        if cond1_props.shape[1] > 0 and cond2_props.shape[1] > 0:
            mean1 = cond1_props.mean(axis=1)
            mean2 = cond2_props.mean(axis=1)
            
            # Bhattacharyya distance
            switch_score = 1 - np.sum(np.sqrt(mean1 * mean2))
            
            results.append({
                'gene': gene,
                'n_isoforms': len(isoforms),
                'switch_score': round(switch_score, 3),
                'is_switching': switch_score > 0.3
            })
    
    results_df = pd.DataFrame(results)
    if not results_df.empty:
        results_df = results_df.sort_values('switch_score', ascending=False)
    
    return results_df


def generate_perturbseq_report(adata, perturbation_results, output_dir="report"):
    """
    Generate Perturb-seq QC report
    
    Parameters
    ----------
    adata : anndata.AnnData
        AnnData object
    perturbation_results : pd.DataFrame
        Results from validate_knockdown
    output_dir : str
        Directory to save report
    """
    
    import os
    os.makedirs(output_dir, exist_ok=True)
    
    summary = {
        'total_cells': adata.n_obs,
        'total_perturbations': len(adata.obs['assigned_target'].unique()) - 1,
        'effective_knockdowns': (perturbation_results['log2_fc'] < -2).sum(),
        'best_knockdown': perturbation_results.loc[perturbation_results['log2_fc'].idxmin(), 'target'],
        'best_log2fc': perturbation_results['log2_fc'].min()
    }
    
    # Save summary to file
    with open(f"{output_dir}/summary.txt", 'w') as f:
        f.write("=" * 40 + "\n")
        f.write("PERTURB-SEQ QC REPORT\n")
        f.write("=" * 40 + "\n")
        for key, value in summary.items():
            f.write(f"{key}: {value}\n")
    
    # Save detailed results
    perturbation_results.to_csv(f"{output_dir}/knockdown_results.csv", index=False)
    
    return summary


# Example usage
if __name__ == "__main__":
    # Simulate data for testing
    print("Testing validate_knockdown function...")
    
    # Create simulated AnnData
    n_cells = 100
    n_genes = 1000
    
    # Simulate expression matrix
    X = np.random.negative_binomial(5, 0.2, size=(n_cells, n_genes))
    adata = ad.AnnData(X)
    adata.var_names = [f"Gene_{i}" for i in range(n_genes)]
    
    # Simulate perturbation assignments
    adata.obs['assigned_target'] = np.random.choice(
        ['KDM1A', 'Non-Targeting', 'CDKN3', 'PPIB'], 
        size=n_cells, 
        p=[0.1, 0.7, 0.1, 0.1]
    )
    
    # Test validation
    result = validate_knockdown(adata, "KDM1A")
    print(f"Result: {result}")
    
    print("\n✅ Python functions ready for cloud deployment!")
