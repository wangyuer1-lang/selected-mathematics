"""Recompute all certificates using only Python 3.10+ standard library."""
import sys

sys.dont_write_bytecode = True

import inequalities
import lattice_indices
import phase_rank
import orbits
import rational


if __name__ == '__main__':
    for module in (inequalities, lattice_indices, phase_rank, orbits, rational):
        print('---', module.__name__, '---')
        module.main()
    print('All checks passed.')
