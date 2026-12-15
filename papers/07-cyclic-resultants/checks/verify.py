"""Run the real threshold tests and the arithmetic certificates. Python 3.10+."""
import sharp
import pointcounts
import eight


if __name__ == '__main__':
    a = sharp.run()
    print("Real threshold", a["threshold"])
    print("Orientation tests", len(a["orientation"]))
    for sample in a["recovery"]:
        print("Recovered q={q}, g={g}, {updates} updates, {largest_count_digits} digits".format(**sample))
    b = pointcounts.run()
    print("Concrete pairs", len(b["examples"]), "polynomial identities", len(b["polynomial_identities"]))
    print("Small ranks", [r["first_indices_sufficient_by_rank"] for r in b["sufficient_windows"][:8]])
    c = eight.run()
    print("Dimension eight", c["obstruction"])
    print("Pointwise boundary", c["pointwise"])
