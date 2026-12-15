"""Full replay by default. Use roots, moments, plain or quick separately."""
import sys
import argparse
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mode', nargs='?', default='all',
                    choices=['all','roots','moments','plain','quick'])
    args = ap.parse_args()
    src = Path(__file__).resolve().parent
    with TemporaryDirectory() as work:
        root = Path(work)
        # The scripts use the original relative names. Build a private working copy.
        shutil.copytree(src/'programs',root/'checks')
        shutil.copytree(src/'results',root/'results')
        def run(*cmd):
            print("--", *cmd[1:], flush=True)
            subprocess.run(cmd, cwd=root, check=True)
        py = [sys.executable, '-B']
        if args.mode in ('quick','moments','plain','all'):
            flags = {'plain':['--plain'], 'quick':['--quick']}.get(args.mode, [])
            run(*py,'checks/moser.py',*flags)
        if args.mode in ('roots','all'):
            run(*py,'checks/cutoffs.py','--audit')
            run(*py,'checks/isolated.py')
            run('java','-Xmx160m','-XX:ActiveProcessorCount=1','checks/MoserLayers.java','--audit')

if __name__ == '__main__':
    main()
