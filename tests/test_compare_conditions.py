import pandas as pd
import numpy as np
import pytest
from src.compare_conditions import load_table, compare_pair, run


def make_table(path, values):
    pd.DataFrame(values, columns=['ensembl_id','gene_symbol','log2fc','padj']).to_csv(path,index=False)
    return load_table(path,.05,.58)


def test_pair_shared_universe(tmp_path):
    a=make_table(tmp_path/'a.csv',[('ENSG1','A',1,.01),('ENSG2','B',-1,.01),('ENSG3','C',1,.01),('ENSG4','D',1,.01)])
    b=make_table(tmp_path/'b.csv',[('ENSG1','A',2,.01),('ENSG2','B',1,.01),('ENSG3','C',.58,.01),('ENSG5','E',1,.01)])
    s,d,c=compare_pair(a,b)
    assert (s['shared_tested'],s['common_deg'],s['union_deg'])==(3,2,3)
    assert s['jaccard']==pytest.approx(2/3)
    assert s['same_direction']==s['opposite_direction']==1
    assert set(d.ensembl_id)=={'ENSG1','ENSG2'}
    assert c['shared_tested']==3


def test_empty_overlap(tmp_path):
    a=make_table(tmp_path/'a.csv',[('ENSG1','A',1,.05)])
    b=make_table(tmp_path/'b.csv',[('ENSG2','B',1,.01)])
    s,d,c=compare_pair(a,b)
    assert s['common_deg']==0 and d.empty
    assert np.isnan(s['jaccard']) and np.isnan(s['direction_agreement']) and np.isnan(c['spearman'])


def test_duplicate_id_rejected(tmp_path):
    with pytest.raises(ValueError,match='Duplicate'):
        make_table(tmp_path/'a.csv',[('ENSG1','A',1,.01),('ENSG1','B',2,.02)])


def test_duplicate_symbol_distinct_ids_preserved(tmp_path):
    d=make_table(tmp_path/'a.csv',[('ENSG1','A',1,.01),('ENSG2','A',2,.02)])
    assert len(d)==2


def test_invalid_statistics(tmp_path):
    with pytest.raises(ValueError,match='Invalid statistics'):
        make_table(tmp_path/'a.csv',[('ENSG1','A',1,1.1)])


def test_constant_correlation(tmp_path):
    a=make_table(tmp_path/'a.csv',[('ENSG1','A',1,.01),('ENSG2','B',1,.01)])
    b=make_table(tmp_path/'b.csv',[('ENSG1','A',2,.01),('ENSG2','B',3,.01)])
    assert np.isnan(compare_pair(a,b)[2]['pearson'])

@pytest.mark.parametrize('shared',[True,False])
def test_run_outputs(tmp_path,shared):
    (tmp_path/'standardized').mkdir()
    for k in ['a','b']:
        make_table(tmp_path/'standardized'/f'{k}.csv',[('ENSG1','A',1,.01 if shared else .1),('ENSG2','B',-1,.1)])
        p=tmp_path/'enrichment'/k;p.mkdir(parents=True)
        pd.DataFrame([('term1',.01,'A;B')] if shared else [],columns=['term','adjusted_pvalue','genes']).to_csv(p/'all_go_bp_significant.csv',index=False)
    s=run(tmp_path,['a','b'],['go_bp'])
    out=tmp_path/'comparison'
    assert s.common_deg.iloc[0]==int(shared)
    assert len(pd.read_csv(out/'candidate_genes.csv'))==int(shared)
    assert len(pd.read_csv(out/'common_pathways.csv'))==int(shared)
    for name in ['intersection_plot','correlation_heatmap','candidate_gene_heatmap']:
        for ext in ['png','pdf']:
            assert (out/f'{name}.{ext}').stat().st_size>0
