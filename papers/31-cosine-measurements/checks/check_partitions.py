"""Cross-check the search against literal partitions on small inputs."""
from itertools import combinations
from random import Random
from observations import failure, difference
from check_minors import primitive


def direct_distance(M,n):
    # A partition of coordinates may be ordered so coordinate zero
    # is in the first block. A row may be assigned left, right, or erased.
    m = len(M)
    allrows = (1<<m)-1
    best = m
    for A in range(1,(1<<n)-1,2):
        if not best:
            break
        bad = []
        for part in (A,((1<<n)-1)^A):
            cols = [i for i in range(n) if part>>i&1]
            rows = [tuple(r[i] for i in cols) for r in M]
            bad.append([not primitive(tuple(r for j,r in enumerate(rows) if S>>j&1),
                                      len(cols)) for S in range(1<<m)])
        for left,bad_left in enumerate(bad[0]):
            if not bad_left:
                continue
            rest = allrows ^ left
            right = rest
            while True:
                erased = (rest^right).bit_count()
                if erased<best and bad[1][right]:
                    best = erased
                if not right or not best:
                    break
                right = (right-1)&rest
            if not best:
                break
    return best


def main():
    rng = Random(20261214)
    cases = 0
    positives = 0
    for n in range(2,6):
        for alphabet in [(0,1),(-1,0,1),(-3,-2,-1,0,1,2,3)]:
            for step in range(24):
                m = step%8
                rows = [tuple(rng.choice(alphabet) for _ in range(n)) for _ in range(m)]
                h = direct_distance(rows,n)
                if h:
                    positives += 1
                    if failure(rows,n,h) is not None:
                        raise AssertionError((rows,n,h,'false negative'))
                w = failure(rows,n,h+1)
                if w is None or len(difference(rows,w))!=h:
                    raise AssertionError((rows,n,h,'wrong distance'))
                cases += 1
    for n in (2,3,4):
        rows = [tuple(int(i in edge) for i in range(n)) for edge in combinations(range(n),2)]
        for reps in range(1,8//len(rows)+1):
            M = rows*reps
            if direct_distance(M,n)!=reps or failure(M,n,reps) is not None:
                raise AssertionError((n,reps))
            cases += 1
            positives += 1
    print('Literal row/coordinate partitions:',cases,'lists, positive distance:',positives)


if __name__ == '__main__':
    main()
