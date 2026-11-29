import pandas as pd
import pytest
from src.standardize_data import read_deg_file, split_annotation_rows
from src.analyze_deg import load_deg_data, analyze_dataset
from src.visualize_deg import prepare_volcano_data

@pytest.mark.parametrize('extension,separator', [('.tsv','\t'),('.csv',','),('.csv.gz',','),('.tsv.gz','\t')])
def test_shared_aliases_and_all_rows(tmp_path, extension, separator):
    raw = pd.DataFrame({'symbol':['INS','PDX1','GCK',None], 'log_fc':[2,-2,0.1,3], 'pval':[.001,.001,.5,.001], 'fdr':[.01,.01,.8,.01]})
    path = tmp_path / ('example'+extension)
    raw.to_csv(path, sep=separator, index=False)
    annotated, audit = split_annotation_rows(read_deg_file(path))
    assert (len(annotated),len(audit)) == (3,1)
    loaded = load_deg_data(path)
    assert len(loaded) == 4
    assert {'short_id','log2FoldChange','pvalue','padj'} <= set(loaded.columns)
    summary = analyze_dataset('example', input_filename=path, output_dir=tmp_path/'deg')
    assert (summary['significant_deg'],summary['upregulated'],summary['downregulated']) == (3,2,1)
    assert summary['unannotated_significant_deg'] == 1
    plot, excluded = prepare_volcano_data(path)
    assert excluded == 0
    assert (plot['regulation']=='Upregulated').sum() == 2
    assert (plot['regulation']=='Downregulated').sum() == 1


def test_configured_missing_and_duplicate_symbols(tmp_path):
    raw = pd.DataFrame({
        'gene': ['ENSG000001','ENSG000002','ENSG000003','ENSG000004'],
        'symbol': ['INS','INS','PDX1','GCK'],
        'log2FoldChange': [-2,-1,0.2,float('nan')],
        'pvalue': [.001,.002,.6,float('nan')],
        'padj': [.01,.02,.8,float('nan')],
    })
    path = tmp_path/'example.csv.gz'
    raw.to_csv(path,index=False)
    options = dict(column_mapping={'gene':'ensembl_id','symbol':'gene_symbol'}, missing_statistics_policy='exclude_and_save', duplicate_symbol_policy='preserve_unique_ensembl')
    from src.standardize_data import standardize_deg_file
    result = standardize_deg_file(path,tmp_path/'standardized'/'sample.csv',**options)
    assert len(result)==3 and result.attrs['excluded_statistics_count']==1
    assert result['gene_symbol'].tolist()==['INS','INS','PDX1']
    assert pd.read_csv(tmp_path/'standardized'/'excluded_statistics'/'sample_excluded_statistics.csv')['gene'].tolist()==['ENSG000004']
    summary=analyze_dataset('sample',input_filename=path,output_dir=tmp_path/'deg',input_options=options)
    assert (summary['total_genes'],summary['significant_deg'],summary['upregulated'],summary['downregulated'])==(3,2,0,2)
    assert len(pd.read_csv(tmp_path/'deg'/'sample'/'downregulated.csv'))==2
    plot, _=prepare_volcano_data(path,**options)
    assert len(plot)==3 and (plot['regulation']=='Downregulated').sum()==2


def test_duplicate_ensembl_rejected():
    from src.standardize_data import prepare_configured_input
    raw=pd.DataFrame({'ensembl_id':['ENSG000001']*2,'symbol':['INS']*2,'log2fc':[1,2],'pvalue':[.01,.01],'padj':[.02,.02]})
    with pytest.raises(ValueError,match='duplicate Ensembl'):
        prepare_configured_input(raw,duplicate_symbol_policy='preserve_unique_ensembl')
