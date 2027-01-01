"""Aligned sum and carry. All six launches and all spare ports are charged."""

from itertools import product

from gravity_computer import encode, half_adder


def main():
    print("a b | sum carry | supplied   history   terminals")
    for a, b in product((0, 1), repeat=2):
        run = half_adder(encode(a), encode(b))
        bill = run.audit()
        print(f"{a} {b} |  {run.read('sum')}    {run.read('carry')}   |"
              f" {bill.supplied:8.6f}  {bill.history:8.6f}  {bill.outputs:9.6f}")


if __name__ == "__main__":
    main()
