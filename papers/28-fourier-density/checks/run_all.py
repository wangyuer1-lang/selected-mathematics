"""Run from the verification directory with python -B run_all.py."""
from support import check_high
from critical import check_low
from phases import check_cyclic, check_integer

if __name__ == "__main__":
    check_high()
    check_low()
    check_cyclic()
    check_integer()
    print("PASS")
