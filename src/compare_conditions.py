"""Optional exploratory comparisons of annotated, precomputed human DEG tables."""
import argparse
from itertools import combinations
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def load_table(path, padj, lfc):
    d = pd.read_csv(path, dtype={'ensembl_id': str, 'gene_symbol': str})
    d = d[['ensembl_id', 'gene_symbol', 'log2fc', 'padj']].copy()
    if not d.ensembl_id.str.fullmatch(r'ENSG\d+(?:\.\d+)?').fillna(False).all():
        raise ValueError(f'Invalid annotated Ensembl IDs: {path}')
    if d.ensembl_id.duplicated().any():
        raise ValueError(f'Duplicate Ensembl IDs: {path}')
    for col in ['log2fc', 'padj']:
        d[col] = pd.to_numeric(d[col], errors='raise')
    if not np.isfinite(d[['log2fc', 'padj']]).all().all() or not d.padj.between(0, 1).all():
        raise ValueError(f'Invalid statistics: {path}')
    d['deg'] = (d.padj < padj) & (d.log2fc.abs() > lfc)
    return d.set_index('ensembl_id')


def compare_pair(a, b):
    j = a.join(b, how='inner', lsuffix='_a', rsuffix='_b')
    both = j[j.deg_a & j.deg_b].copy()
    both['same_direction'] = np.sign(both.log2fc_a) == np.sign(both.log2fc_b)
    union = int((j.deg_a | j.deg_b).sum())
    n = len(both)
    same = int(both.same_direction.sum())
    summary = dict(shared_tested=len(j), deg_a=int(j.deg_a.sum()), deg_b=int(j.deg_b.sum()),
                   common_deg=n, union_deg=union, jaccard=n/union if union else np.nan,
                   same_direction=same, opposite_direction=n-same,
                   direction_agreement=same/n if n else np.nan)
    corr = dict(shared_tested=len(j), pearson=np.nan, spearman=np.nan)
    if len(j) >= 2 and j.log2fc_a.nunique() > 1 and j.log2fc_b.nunique() > 1:
        corr.update(pearson=j.log2fc_a.corr(j.log2fc_b), spearman=j.log2fc_a.rank().corr(j.log2fc_b.rank()))
    return summary, both.reset_index(), corr


def load_terms(path, fdr):
    d = pd.read_csv(path, encoding='utf-8-sig')
    d = d[['term','adjusted_pvalue','genes']].copy()
    if d.term.isna().any() or d.term.duplicated().any():
        raise ValueError(f'Invalid or duplicate enrichment terms: {path}')
    d.adjusted_pvalue = pd.to_numeric(d.adjusted_pvalue, errors='raise')
    if not d.adjusted_pvalue.between(0,1).all():
        raise ValueError(f'Invalid enrichment FDR: {path}')
    return d[d.adjusted_pvalue < fdr].set_index('term')


def save_plot(fig, path):
    fig.tight_layout()
    for ext in ['png', 'pdf']:
        fig.savefig(path.with_suffix('.'+ext), dpi=180, bbox_inches='tight')
    plt.close(fig)


def run(root, labels, libraries, padj=.05, lfc=.58, fdr=.05):
    root = Path(root)
    if len(labels) < 2 or len(set(labels)) != len(labels):
        raise ValueError('At least two distinct conditions required')
    tables = {k: load_table(root/'standardized'/f'{k}.csv', padj, lfc) for k in labels}
    terms = {(k, lib): load_terms(root/'enrichment'/k/f'all_{lib}_significant.csv', fdr) for k in labels for lib in libraries}
    out = root/'comparison'
    out.mkdir(parents=True, exist_ok=True)
    summaries, lists, correlations, pathways, pathway_counts = [], [], [], [], []
    for a,b in combinations(labels,2):
        s, d, c = compare_pair(tables[a],tables[b])
        pair = dict(condition_a=a, condition_b=b)
        summaries.append({**pair, **s}); correlations.append({**pair, **c})
        lists.append(d.assign(**pair))
        for lib in libraries:
            t = terms[a,lib].join(terms[b,lib], how='inner', lsuffix='_a', rsuffix='_b').reset_index()
            t['shared_genes'] = [';'.join(sorted(set(str(x).split(';')) & set(str(y).split(';')) - {'nan',''})) for x,y in zip(t.genes_a,t.genes_b)]
            pathways.append(t.assign(**pair,library=lib))
            pathway_counts.append({**pair,'library':lib,'common_terms':len(t)})
    summary = pd.DataFrame(summaries)
    summary.to_csv(out/'common_deg_summary.csv',index=False)
    pd.concat(lists,ignore_index=True).to_csv(out/'common_deg_list.csv',index=False)
    summary[['condition_a','condition_b','common_deg','same_direction','opposite_direction','direction_agreement']].to_csv(out/'direction_agreement.csv',index=False)
    pd.DataFrame(correlations).to_csv(out/'correlation_summary.csv',index=False)
    pd.concat(pathways,ignore_index=True).to_csv(out/'common_pathways.csv',index=False)
    pd.DataFrame(pathway_counts).to_csv(out/'common_pathway_summary.csv',index=False)
    # Use the common tested universe for exact membership patterns.
    universe = sorted(set.intersection(*(set(t.index) for t in tables.values())))
    flags = pd.DataFrame({k:tables[k].loc[universe,'deg'] for k in labels})
    active = flags[flags.any(axis=1)]
    patterns = active.groupby(labels).size().reset_index(name='count').sort_values('count',ascending=False)
    patterns.to_csv(out/'deg_intersections.csv',index=False)
    ids = flags.index[flags.all(axis=1)]
    candidates = pd.DataFrame(index=ids)
    candidates['gene_symbol'] = tables[labels[0]].loc[ids,'gene_symbol']
    for k in labels:
        for col in ['log2fc','padj','gene_symbol']:
            candidates[f'{k}_{col}'] = tables[k].loc[ids,col]
    vals = candidates[[f'{k}_log2fc' for k in labels]]
    candidates['same_direction_all'] = (vals.gt(0).all(axis=1) | vals.lt(0).all(axis=1))
    candidates.to_csv(out/'candidate_genes.csv',index_label='ensembl_id')
    fig, ax = plt.subplots(figsize=(max(6,len(labels)*1.4),max(3,len(patterns.head(20))*.35)))
    p = patterns.head(20).iloc[::-1]
    names = [' + '.join(k for k in labels if row[k]) for _,row in p.iterrows()]
    ax.barh(names,p['count']); ax.set_xlabel('DEG count'); ax.set_title('Exact DEG intersections (top 20; shared tested universe)')
    save_plot(fig,out/'intersection_plot')
    matrix = pd.DataFrame(np.eye(len(labels)),index=labels,columns=labels)
    for c in correlations:
        a,b=c['condition_a'],c['condition_b']; matrix.loc[a,b]=matrix.loc[b,a]=c['spearman']
    fig,ax=plt.subplots(figsize=(max(5,len(labels)*1.4),max(4,len(labels))))
    im=ax.imshow(matrix,vmin=-1,vmax=1,cmap='RdBu_r'); ax.set_xticks(range(len(labels)),labels,rotation=35,ha='right'); ax.set_yticks(range(len(labels)),labels)
    for i in range(len(labels)):
        for j in range(len(labels)):
            ax.text(j,i,f'{matrix.iloc[i,j]:.3f}',ha='center',va='center',color='white' if abs(matrix.iloc[i,j])>.65 else 'black')
    fig.colorbar(im,ax=ax,label='Spearman rho'); ax.set_title('Pairwise log2FC correlation'); save_plot(fig,out/'correlation_heatmap')
    fig,ax=plt.subplots(figsize=(max(6,len(labels)*1.5),max(3,min(len(vals),30)*.4)))
    if len(vals):
        shown=vals.head(30); lim=max(float(shown.abs().max().max()),.01)
        im=ax.imshow(shown,vmin=-lim,vmax=lim,cmap='RdBu_r',aspect='auto'); ax.set_xticks(range(len(labels)),labels,rotation=35,ha='right'); ax.set_yticks(range(len(shown)),[f'{candidates.loc[i,"gene_symbol"]} ({i})' for i in shown.index],fontsize=8); fig.colorbar(im,ax=ax,label='log2FC')
    else:
        ax.text(.5,.5,'No shared DEGs across all conditions',ha='center',va='center'); ax.axis('off')
    ax.set_title('All-condition DEGs (first 30 by Ensembl ID)'); save_plot(fig,out/'candidate_gene_heatmap')
    (out/'comparison_report.json').write_text(json.dumps(dict(status='success',conditions=labels,shared_tested_all=len(universe),common_deg_all=len(ids),same_direction_all=int(candidates.same_direction_all.sum()),padj_threshold=padj,log2fc_threshold=lfc,fdr_threshold=fdr,notes='Exploratory; exact annotated Ensembl IDs, pairwise shared tested universe, all-DEG enrichment terms; no interaction or causal test.'),indent=2),encoding='utf-8')
    return summary


def main():
    from src.config_loader import load_config
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--config',required=True)
    args=parser.parse_args(); cfg=load_config(args.config)
    if cfg['dataset']['organism'] != 'Homo sapiens':
        parser.error('This module supports human Ensembl gene IDs only')
    root=Path(cfg['output']['directory']).parent
    print(run(root,list(cfg['input']['files']),list(cfg['enrichment']['gene_set_libraries']),cfg['analysis']['padj_threshold'],cfg['analysis']['log2fc_threshold'],cfg['enrichment']['fdr_threshold']).to_string(index=False))
    print(f'[SUCCESS] Comparison results: {root / "comparison"}')

if __name__=='__main__':
    main()
