"""Check the spatial identity for the integer family by convolution.

No Fourier values, lattices or sign-branch solver are used. A state (r,x,y)
counts assignments with parity r and the two partial signal values x,y.
"""
from collections import Counter
from math import factorial


def distribution(m, sigma, direction):
    states = Counter({(0,2*m+7,2*m+7): 1})
    for j in range(1,m+2):
        if j == 1:
            seq = (2,2*sigma,-2,-2*sigma)
        elif j == m+1:
            seq = (4,-2,-4,2)
        else:
            seq = (2,0,-2,0)
        offset = direction if j in (1,3,m+1) else 0
        new = Counter()
        for (r,x,y),count in states.items():
            for a in range(4):
                parity = (r+a)%2 if j <= m else r
                new[parity, x+seq[a], y+seq[(a+offset)%4]] += count
        states = new
    return Counter({(x,y):v for (r,x,y),v in states.items() if not r})


def spatial(m,sigma):
    counts = distribution(m,sigma,1)+distribution(m,sigma,-1)
    if sum(counts.values()) != 4**(m+1) or min(min(pair) for pair in counts) < 3:
        raise AssertionError(('support size or positivity',m,sigma))
    # M[k] is the unnormalized sum with k-2 zero offsets and two shifted.
    return [sum(n*x**(k-2)*y**2 for (x,y),n in counts.items())
            for k in range(2,2*m+5)]


def main():
    tested = 0
    for m in range(3,21):
        left = spatial(m,1)
        right = spatial(m,-1)
        if left[:-1] != right[:-1]:
            raise AssertionError(('early separation',m))
        diff = right[-1]-left[-1]
        if diff != 4**(m+1)*128*factorial(2*m+2):
            raise AssertionError(('difference',m,diff))
        tested += len(left)
    print('Convolution checks for the integer family: m=3,...,20')
    print('Pairs of spatial moments checked',tested)
    print('All first differences at k=2m+4 equal 128*(2m+2)! after normalization.')


if __name__ == '__main__':
    main()
