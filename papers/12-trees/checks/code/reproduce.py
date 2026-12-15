"""Full, self-contained standard-library reproduction driver (Python 3.10+)."""
from concurrent.futures import ThreadPoolExecutor,as_completed
from pathlib import Path
from time import perf_counter
import csv,json,re,subprocess,sys
BASE=Path(__file__).resolve().parent;OUT=BASE/'output'
JOBS=[('audit_certificates','audit_certificates.py',[]),('critical_and_pruning','independent_p3_checks.py',[]),('weighted_tree_checks','additional_p3_checks.py',[]),('unicyclic_checks','unicyclic_checks.py',[]),('unicyclic_examples','unicyclic_examples.py',[]),('hypergraph_collision','hypergraph_collision.py',[]),('general_graph_checks','general_graph_checks.py',[]),('rooted_recursion','upstream/rooted_cut_recursion_check.py',['--max-n','9']),('rooted_laws','upstream/rooted_cut_law_scan.py',['--max-n','10']),('bounded_products','upstream/validate_bounded_root_product.py',['--max-n','10']),('unique_maximum','upstream/unique_max_cut_factorization_check.py',['--max-n','11']),('cut_jet_witness','upstream/cut_jet_relation_witness.py',[])]
JOBS.append(('falsification_checks', 'falsification_checks.py', []))
JOBS.append(('all_graph_separation', 'all_graph_separation.py', ['--max-n', '9']))
JOBS.append(('direct_tree_extraction', 'direct_tree_extraction_checks.py', []))
JOBS.append(('strictness_coefficients', 'export_strictness_table.py', []))
JOBS.append(('proof_details', 'proof_detail_checks.py', []))
JOBS.append(('formal_histories', 'formal_history_checks.py', []))

def job(item):
    name,script,args=item;start=perf_counter()
    result=subprocess.run([sys.executable,'-X','utf8',str(BASE/script),*args],cwd=BASE,capture_output=True,text=True,encoding='utf-8')
    (OUT/(name+'.txt')).write_text(result.stdout+result.stderr,encoding='utf-8')
    if result.returncode:raise RuntimeError(f'{name}: exit {result.returncode}; see output/{name}.txt')
    return {'name':name,'script':script,'arguments':args,'exit_code':0,'seconds':round(perf_counter()-start,3)}
def main():
    start=perf_counter();OUT.mkdir(exist_ok=True);completed=[]
    with ThreadPoolExecutor(max_workers=4) as pool:
        for future in as_completed([pool.submit(job,x) for x in JOBS]):
            item=future.result();completed.append(item);print(f"PASS {item['name']} ({item['seconds']} s)",flush=True)
    def js(name):return json.loads((OUT/(name+'.json')).read_text(encoding='utf-8'))
    rows=[]
    def row(position,claim,script,expected,actual):
        assert actual==expected,(position,expected,actual)
        rows.append([position,claim,'code/'+script,json.dumps(expected,ensure_ascii=False),json.dumps(actual,ensure_ascii=False),'YES'])
    a=js('specialization_certificate')
    row('eq:linear-obstruction','Five-graph linear obstruction','audit_certificates.py',[45,0,-2],[a['word_support_union'],a['E_residual_nonzero_terms'],a['chromatic_residual']['2']])
    p=js('independent_p3_checks')
    row('p3:thm:unitriangular','Exact critical pairing dimensions','independent_p3_checks.py',[1,1,2,5,14,42,132],p['critical_pairing_dimensions'])
    row('app:computations','Scalar pruning count and maximum depth','independent_p3_checks.py',[14,5],[len(p['pruning_checks']),max(x['cut_depth'] for x in p['pruning_checks'])])
    a=js('additional_p3_checks');w=a['weighted_polynomials']
    row('p3:thm:S-complete; app:computations','Weighted rooted inputs and classes','additional_p3_checks.py',[30639,11220],[w['totals']['rooted_cases'],w['distinct_weighted_rooted_classes']])
    row('p3:thm:weighted-rigidity; app:computations','Weight assignments and fixed-tree orbits','additional_p3_checks.py',[5304,2217],[w['totals']['weighted_free_representative_assignments'],w['totals']['fixed_tree_weight_orbits']])
    row('p3:thm:weighted-lowering; supplementary legacy leaf-tower check','Lowering inputs and legacy leaf layers','additional_p3_checks.py',[142,50],[a['lowering_and_leaf']['weighted_lowering_cases'],a['lowering_and_leaf']['leaf_tower_layers']])
    row('p3:thm:pruning-polynomial','Full tensor pruning cases','additional_p3_checks.py',12,len(a['full_tensor_pruning']['cases']))
    a=js('general_graph_checks')
    row('app:computations','Distinct E for all small graph classes','general_graph_checks.py',[1,2,4,11,34,156],[x['distinct_E'] for x in a['rows']])
    row('p1:prop:sharpness','Antiderivative sharpness pairs','general_graph_checks.py',2,a['sharpness_pairs'])
    logs={name:(OUT/(name+'.txt')).read_text(encoding='utf-8') for name,_,_ in JOBS}
    assert re.findall(r'collision-buckets=(\d+)',logs['rooted_laws'])==['0']*10
    row('app:computations','Rooted classes through order ten','upstream/rooted_cut_law_scan.py',1205,sum(map(int,re.findall(r'rooted-orbits=(\d+)',logs['rooted_laws']))))
    for name,expected,pattern in [('rooted_recursion',486,r'SUMMARY rooted-orbits-checked=(\d+)'),('bounded_products',2136,r'SUMMARY checks=(\d+)'),('unique_maximum',288,r'SUMMARY unique-max-trees-checked=(\d+)'),('cut_jet_witness',1,r'SUMMARY bad-groups=(\d+)')]:
        script=dict((n,s) for n,s,_ in JOBS)[name]
        row('app:computations' if name!='cut_jet_witness' else 'supplementary cross-check; finite-rank theorem omitted',name,script,expected,int(re.search(pattern,logs[name])[1]))
    u=js('unicyclic_checks')
    scopes={'two_marked_first_cut':136,'root_branch_product':114,'unique_maximum':11,'cycle_mark_extraction':54,'classified_forests_and_U':54,'complete_original_cycle_erasure':54,'all_intermediate_marked_deletion_layers':21}
    for key,expected in scopes.items():row('app:computations; section 7',key,'unicyclic_checks.py',expected,u['checks'][key]['instances'])
    row('app:computations','Unicyclic catalogue counts','unicyclic_checks.py',[1,2,5,13,33],[u['catalogue_counts'][str(n)] for n in range(3,8)])
    ex=js('unicyclic_examples')
    row('u:strictness; u:certificate','Equal U and forest witness','unicyclic_examples.py',[4096,115,1,0],[ex['appendix_A']['subsets_each'],ex['appendix_A']['common_nonzero_coefficients'],ex['appendix_A']['typed_witness_G'],ex['appendix_A']['typed_witness_H']])
    row('u:three-marks','Middle-layer witness','unicyclic_examples.py',[0,6],ex['example_3_5']['middle_layer_witness'])
    row('u:strictness-section','Cyclically ordered attachment sizes','unicyclic_examples.py',[[6,2,3,1],[5,4,2,1]],[ex['ordered_attachment_sizes']['G'],ex['ordered_attachment_sizes']['H']])
    h=js('hypergraph_collision')
    row('rem:hypergraph-collision','Number of hypergraph isomorphisms','hypergraph_collision.py',0,h['number_of_isomorphisms'])
    row('rem:hypergraph-collision','Common exposure word coefficients','hypergraph_collision.py',[36,36,12,36],[x['H0_coefficient'] for x in h['enumerator']])
    f=js('falsification_checks')
    assert f['all_passed']
    row('app:falsification; Theorem A','All free-tree separation classes','falsification_checks.py',987,sum(x['classes'] for x in f['A']))
    row('app:falsification; Theorem B','Rooted-tree and rooted-unicyclic classes','falsification_checks.py',[200,754],[sum(x['classes'] for x in f['B'][k]) for k in ['trees','unicyclic']])
    row('app:falsification; Theorem C','All same-order same-size comparison graphs','falsification_checks.py',[1,2,6,21,65,221],[x['all_graphs_same_n_m'] for x in f['C']])
    row('app:falsification; Theorem C','Eligible unicyclic graph classes','falsification_checks.py',[1,1,4,10,26,67],[x['eligible'] for x in f['C']])
    row('app:falsification; Theorem C','Remaining unicyclic classes','falsification_checks.py',[0,1,1,3,7,22],[x['outside_hypothesis'] for x in f['C']])
    row('app:falsification; Theorem C','Eligible and boundary collisions','falsification_checks.py',[0,0],[sum(x['eligible_collisions'] for x in f['C']),sum(len(x['boundary_collisions']) for x in f['C'])])
    row('app:falsification; Theorem D','Graph/Lie/shuffle/cograph/derivative counts','falsification_checks.py',[1252,996,256,287,1212],[sum(x[k] for x in f['D']) for k in ['graphs','connected_Lie_certificates','disconnected_shuffle_factorizations','cographs_distinguished','graphs_at_least_four_edges']])
    row('app:falsification; Theorem D','First three-edge sharpness order','falsification_checks.py',4,min(x['n'] for x in f['three_edge_sharpness_pairs']))
    row('app:falsification; Proposition E','Independent U equality and E inequality','falsification_checks.py',[True,True,115,4096],[f['E'][k] for k in ['U_equal','E_distinct','common_U_terms','edge_subsets_each']])
    row('app:falsification; Proposition E','Direct exposure residues at first point','falsification_checks.py',[614634878,324332922],[f['E']['E_G_evaluations'][0],f['E']['E_H_evaluations'][0]])
    ag=js('all_graph_separation_9')
    assert ag['all_passed'] and ag['complete_through']==9
    row('app:all-graphs; problem:all-graphs','Distinct exposure evaluations for every graph through order nine','all_graph_separation.py',[1,2,4,11,34,156,1044,12346,274668],[x['distinct_evaluation_vectors'] for x in ag['rows']])
    row('eq:small-exposure-examples','Full P3 word coefficients','all_graph_separation.py',[{'word':[0,0,2],'coefficient':2},{'word':[0,1,1],'coefficient':4}],ag['examples']['P3'])
    row('eq:small-exposure-examples','P4 and star coefficients of [0,0,0,3]','all_graph_separation.py',[0,6],ag['examples']['P4_star_coefficients'])
    direct=js('direct_tree_extraction_checks')
    assert direct['all_passed']
    row('p3:thm:bridge; p3:sec:assembly','Direct word-to-connected-set extraction','direct_tree_extraction_checks.py',30,len(direct['word_to_connected_set_cases']))
    row('u:krasikov; u:boundary-rigidity','Branch-interchange pairs, isomorphic cases, singleton cases','direct_tree_extraction_checks.py',[276,96,48],[direct['branch_interchanges_compared'],direct['isomorphic_interchanges'],direct['isomorphic_interchanges_with_singleton']])
    coeff=js('strictness_coefficients')
    row('u:certificate; Supplementary Material S1','Complete common U coefficient table','export_strictness_table.py',[115,4096,75],[coeff['nonzero_coefficients'],coeff['coefficient_sum'],coeff['partitions']])
    detail=js('proof_detail_checks')
    assert detail['all_passed']
    row('p3:lem:signature-decoding; p3:thm:Lukasiewicz-basis','Preorder decoding and ordered pairing entries','proof_detail_checks.py',[197,19415],[detail['signature_decodings'],detail['ordered_pairing_entries']])
    row('p3:ex:pruning-path','Two star orders and complete P5 connected-set polynomial','proof_detail_checks.py',[2,15,9],[detail['star_orders'],detail['path_connected_sets'],detail['path_polynomial_terms']])
    row('u:infinitesimal-exponential','Infinitesimal and exponential identities on binary word pairs','proof_detail_checks.py',769,detail['infinitesimal_and_exponential_pairs'])
    formal=js('formal_history_checks')
    assert formal['all_passed']
    row('p3:lem:history-expansion','Full quotient tensors before erasure: cases and signed terms','formal_history_checks.py',[74,6168],[formal['signed_history_count'],formal['ghost_terms']])
    row('u:singleton-interchange','Singleton gluing, swap identities, and isomorphic cases','formal_history_checks.py',[377,598,208],[formal['singleton_gluing_identities'],formal['singleton_swap_identities'],formal['isomorphic_singleton_swaps']])
    row('p3:lem:cobracket-well-defined','Complete reduced shuffle expansion','formal_history_checks.py',196,formal['reduced_shuffle_pairs'])
    row('sec:introduction','Coverage ranks recover every adjacency','formal_history_checks.py',[1099,10650],formal['coverage_counts'])
    with (BASE/'claims_map.csv').open('w',newline='',encoding='utf-8-sig') as f:
        wr=csv.writer(f);wr.writerow(['Manuscript location','Claim','Script','Expected','Observed','Match']);wr.writerows(rows)
    report={'all_passed':True,'python':sys.version,'seconds':round(perf_counter()-start,3),'jobs':sorted(completed,key=lambda x:x['name']),'mapped_assertions':len(rows),'scope':'All numerical computations retained in the integrated manuscript; finite checks do not replace general proofs.'}
    (OUT/'reproduction_report.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    summary=f"PASS all {len(JOBS)} jobs; {len(rows)} mapped assertions; {report['seconds']} seconds.\n"
    (OUT/'run_all.txt').write_text(summary,encoding='utf-8');print(summary)
if __name__=='__main__':main()
