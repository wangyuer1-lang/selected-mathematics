"""Export the entire common U coefficient list; standard library only.

Run without arguments to write code/output. An optional --latex PATH writes
an additional copy of the compact typeset supplementary table from exactly the same data.
"""
from pathlib import Path
from collections import Counter
import argparse, csv, json, hashlib
import strictness_certificate as cert

def render(rows):
    parts=sorted({nu for nu,j in rows},key=lambda p:(len(p),p))
    def entry(nu):
        if nu is None:return ' & & '
        partition=r'\,'.join(str(v)+(r'^{'+str(c)+'}' if c>1 else '') for v,c in sorted(Counter(nu).items()))
        return '$'+partition+'$ & '+str(rows.get((nu,0), '--'))+' & '+str(rows.get((nu,1),'--'))
    half=(len(parts)+1)//2
    lines=[r'{\small',r'\renewcommand{\arraystretch}{0.92}',r'\setlength{\tabcolsep}{9pt}',
           r'\begin{longtable}{lrr@{\qquad}lrr}',
           r'\caption{Complete common coefficients $a_{\nu,j}$ for the strictness pair.}\label{tab:strictness-coefficients}\\',
           r'\toprule $\nu$ & $a_{\nu,0}$ & $a_{\nu,1}$ & $\nu$ & $a_{\nu,0}$ & $a_{\nu,1}$\\\midrule',
           r'\endfirsthead',
           r'\multicolumn{6}{c}{Table \thetable\ (continued)}\\',
           r'\toprule $\nu$ & $a_{\nu,0}$ & $a_{\nu,1}$ & $\nu$ & $a_{\nu,0}$ & $a_{\nu,1}$\\\midrule',
           r'\endhead',r'\bottomrule\endfoot']
    for i in range(half):
        lines.append(entry(parts[i])+' & '+entry(parts[i+half] if i+half<len(parts) else None)+r'\\')
    lines.extend([r'\end{longtable}','}'])
    return '\n'.join(lines)+'\n'

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--latex',type=Path);args=parser.parse_args()
    assert cert.ug==cert.uh and len(cert.ug)==115 and sum(cert.ug.values())==4096
    rows=sorted(cert.ug.items())
    out=Path(__file__).resolve().parent/'output';out.mkdir(exist_ok=True)
    with (out/'strictness_coefficients.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f);w.writerow(['partition','nullity','coefficient_G','coefficient_H'])
        for (nu,j),c in rows:w.writerow([' '.join(map(str,nu)),j,c,cert.uh[nu,j]])
    table=render(cert.ug)
    report={'all_passed':True,'nonzero_coefficients':len(rows),'coefficient_sum':sum(cert.ug.values()),
            'partitions':len({nu for nu,j in cert.ug}),
            'rows':[{'partition':nu,'nullity':j,'coefficient':c} for (nu,j),c in rows],
            'latex_sha256':hashlib.sha256(table.encode()).hexdigest()}
    (out/'strictness_coefficients.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    (out/'strictness_coefficients.tex').write_bytes(table.encode('utf-8'))
    if args.latex:args.latex.write_bytes(table.encode('utf-8'))
    print('PASS all 115 common coefficients, sum 4096; partitions:',report['partitions'])
if __name__=='__main__':main()
