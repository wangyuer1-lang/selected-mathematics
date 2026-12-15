"""Run the checks from the paper with Python 3.10+ and no third-party packages."""
import sys
sys.dont_write_bytecode = True

import check_designs
import check_minors
import check_constructions
import check_partitions
import triple_range


if __name__ == '__main__':
    for mod in (check_designs,check_minors,check_constructions,check_partitions,triple_range):
        print('---',mod.__name__,'---')
        mod.main()
    print('All checks passed.')
