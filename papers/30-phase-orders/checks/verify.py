"""Recompute all certificates using only Python 3.10+ standard library."""
import sys

sys.dont_write_bytecode = True

import check_supports
import check_paths
import check_extrema
import example128
import check_family
import check_binary
import check_size
import diagonal


if __name__ == '__main__':
    for module in (check_supports, check_paths, check_extrema, example128,
                   check_family, check_binary, check_size, diagonal):
        print('---', module.__name__, '---')
        module.main()
    print('All checks passed.')
