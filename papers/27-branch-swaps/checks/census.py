"""Optional, expensive key comparison using a source-file-capable JDK."""
import argparse
from pathlib import Path
import shutil
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('first', type=int)
    parser.add_argument('last', type=int)
    args = parser.parse_args()
    if not 4 <= args.first <= args.last <= 31:
        parser.error("expected 4 <= first <= last <= 31")
    java = shutil.which('java')
    if not java:
        parser.error('JDK 17 or newer is required')
    d = Path(__file__).resolve().parent
    expected = (d/'large-marks.txt').read_text('ascii').splitlines()
    with tempfile.TemporaryDirectory() as temp:
        # Keep the source filename ASCII even on hosts with a legacy filename encoding.
        shutil.copyfile(d/'LargeMarks.java', Path(temp)/'LargeMarks.java')
        proc = subprocess.run(
            [java, '-XX:ActiveProcessorCount=1', '-Xmx610m', 'LargeMarks.java',
             str(args.first), str(args.last)], cwd=temp, check=True,
            stdout=subprocess.PIPE, encoding='ascii')
    if proc.stdout.splitlines() != expected[args.first-4:args.last-3]:
        raise ValueError("the census output differs from large-marks.txt")
    print(proc.stdout, end='')


if __name__ == '__main__':
    main()
