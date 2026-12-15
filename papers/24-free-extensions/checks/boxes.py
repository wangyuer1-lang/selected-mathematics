"""Check the sharp variation example by minimization over every coefficient."""
def minimum_length(p, c, t):
    # Coefficients of 1+t*(1,...,c)-a*(1,...,c) are forced on the axes.
    return min(int(a != 0) + sum((1+(t-a)*j) % p != 0 for j in range(1, c+1))
               for a in range(p))


def main():
    for p in (2, 3, 5, 7, 11, 13, 17, 19):
        seen = 0
        for c in range(1, p):
            if c == 1:
                admissible = [a for a in range(p) if int(bool(a)) == 1]
            else:
                admissible = [t for t in range(p) if minimum_length(p, c, t) == c]
                assert set(admissible) == set(range(p)) - {
                    (-pow(i, -1, p)) % p for i in range(1, c+1)}
            assert c + len(admissible) - 1 == p - 1
            seen += len(admissible)
        assert seen == p*(p-1)//2
        print("p =", p, "ranks tested", p-1, "free choices", seen)


if __name__ == "__main__":
    main()
